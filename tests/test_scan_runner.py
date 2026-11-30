"""Execution completion is distinct from an audit verdict, including negative findings."""
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import uuid

import pytest

from assemblytrace.project import OUTPUTS, run_project
from assemblytrace.summary import SUMMARY_NAME, SUMMARY_SCHEMA, validate_summary
from validation.census_summary import summarize_deposits
from validation.scan_runner import execute_scan, main


def _project(path, bad=False):
    path.mkdir(parents=True)
    (path / 'a.fa').write_text('>ctg\nACGTACGTACGT\n', encoding='utf-8')
    (path / 'region.bed').write_text('ctg\t0\t4\tregion\n', encoding='utf-8')
    if bad:
        (path / 'bad.fa').write_text('not FASTA\n', encoding='utf-8')
    return path


@pytest.mark.parametrize('bad,process_exit,audit_status', [(False, 0, 'pass'), (True, 2, 'fail')])
def test_runner_accepts_actual_complete_audit_even_when_verdict_fails(tmp_path, capsys, bad, process_exit, audit_status):
    project = _project(tmp_path / 'project', bad)
    out = tmp_path / 'run'
    original = {p: p.read_bytes() for p in project.iterdir()}
    args = [str(project), '--out', str(out), '--timeout-seconds', '30', '--threads', '1']
    if bad:
        args.append('--profile')
    assert main(args) == 0
    record = json.loads((out / 'run-status.json').read_text())
    assert record['execution_status'] == 'completed'
    assert record['process_exit_code'] == process_exit
    assert record['audit_status'] == audit_status
    assert record['scan_run_id']
    assert record['source']['python_sources_sha256'] == record['environment']['source']['python_sources_sha256']
    assert record['environment']['executable']
    assert record['validation_errors'] == []
    assert all(p.read_bytes() == data for p, data in original.items())
    assert (out / 'audit' / SUMMARY_NAME).is_file()
    if bad:
        assert (out / 'scan-profile.pstats').stat().st_size > 0
    assert json.loads(capsys.readouterr().out)['wrapper_exit_code'] == 0


def _fake_finished_child(audit, project, verdict='pass', omit=None, exit_code=None):
    """Independent child producing the documented minimal completion contract."""
    required = [name for name in OUTPUTS if name != SUMMARY_NAME]
    summary = {'schema': SUMMARY_SCHEMA, 'complete': True, 'scan_schema': 'assemblytrace.project.v1',
               'run_id': str(uuid.uuid4()), 'project': str(project.resolve()),
               'source': {'version': 'test', 'python_sources_sha256': 'a' * 64, 'commit': None, 'dirty': None},
               'graph': {'versions': []}, 'attributions': [], 'control': {'integrity': []},
               'verdict': {'status': verdict, 'findings': []},
               'outputs': [{'path': name, 'bytes': 3} for name in required]}
    final = {'status': verdict, 'versions': 0, 'artefacts': 0, 'out_dir': str(audit)}
    if exit_code is None:
        exit_code = 2 if verdict == 'fail' else 0
    code = f'''import json, pathlib, sys
out = pathlib.Path({str(audit)!r})
out.mkdir()
for name in {required!r}:
    if name != {omit!r}:
        (out / name).write_bytes(b'{{}}\\n')
(out / {SUMMARY_NAME!r}).write_text(json.dumps({summary!r}))
print(json.dumps({final!r}))
sys.exit({exit_code})
'''
    return [sys.executable, '-c', code]


@pytest.mark.parametrize('verdict', ['pass', 'review', 'fail'])
def test_independent_fake_child_completion_contract(tmp_path, verdict):
    out, project = tmp_path / 'run', tmp_path / 'project'
    result = execute_scan(_fake_finished_child(out / 'audit', project, verdict), out, project, timeout_seconds=10)
    assert result['execution_status'] == 'completed'
    assert result['wrapper_exit_code'] == 0
    assert result['audit_status'] == verdict


@pytest.mark.parametrize('omitted', ['scan.json', 'events.tsv', 'assemblytrace.lock.json'])
def test_zero_child_exit_with_incomplete_outputs_is_not_success(tmp_path, omitted):
    out, project = tmp_path / 'run', tmp_path / 'project'
    result = execute_scan(_fake_finished_child(out / 'audit', project, omit=omitted), out, project, timeout_seconds=10)
    assert result['execution_status'] == 'incomplete'
    assert result['wrapper_exit_code'] == 1
    assert result['audit_status'] is None
    assert any(omitted in message for message in result['validation_errors'])


def test_traceback_is_failed_execution(tmp_path):
    result = execute_scan([sys.executable, '-c', 'raise RuntimeError("test failure")'],
                          tmp_path / 'run', tmp_path / 'project', timeout_seconds=10)
    assert result['execution_status'] == 'failed'
    assert result['process_exit_code'] == 1
    assert result['wrapper_exit_code'] == 1
    assert 'Traceback' in (tmp_path / 'run' / 'scan.stderr.log').read_text()


def test_timeout_stops_own_child_and_keeps_unrelated_process(tmp_path):
    unrelated = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)'])
    try:
        result = execute_scan([sys.executable, '-c', 'import time; time.sleep(60)'],
                              tmp_path / 'run', tmp_path / 'project', timeout_seconds=.2)
        assert result['execution_status'] == 'timeout'
        assert result['wrapper_exit_code'] == 124
        assert result['process_exit_code'] is not None
        assert result['elapsed_seconds'] < 10
        assert unrelated.poll() is None
    finally:
        unrelated.terminate()
        unrelated.wait(timeout=10)


@pytest.mark.skipif(os.name == 'nt', reason='POSIX process-group descendant contract')
def test_timeout_kills_descendants_that_ignore_sigterm(tmp_path):
    out = tmp_path / 'run'
    child_code = 'import signal,time; signal.signal(signal.SIGTERM,signal.SIG_IGN); time.sleep(60)'
    code = f'''import subprocess,sys,time,pathlib
p=subprocess.Popen([sys.executable,'-c',{child_code!r}])
pathlib.Path({str(out / 'descendant.pid')!r}).write_text(str(p.pid))
time.sleep(60)
'''
    result = execute_scan([sys.executable, '-c', code], out, tmp_path / 'project', timeout_seconds=1)
    assert result['execution_status'] == 'timeout'
    pid = int((out / 'descendant.pid').read_text())
    # A killed orphan can briefly remain as a zombie until the host init reaps it.
    deadline = time.monotonic() + 2
    while time.monotonic() < deadline:
        try:
            os.kill(pid, 0)
        except ProcessLookupError:
            break
        stat = Path(f'/proc/{pid}/stat')
        state = stat.read_text().split()[2] if stat.exists() else subprocess.run(
            ['ps', '-o', 'stat=', '-p', str(pid)], capture_output=True, text=True, check=True).stdout.strip()
        if state.startswith('Z'):
            break
        time.sleep(.01)
    else:
        pytest.fail('descendant survived scan timeout cleanup')


def test_existing_run_directory_is_never_reused(tmp_path):
    out = tmp_path / 'run'
    out.mkdir()
    marker = out / 'original'
    marker.write_text('preserve')
    with pytest.raises(FileExistsError):
        execute_scan([sys.executable, '-c', 'pass'], out, tmp_path / 'project', timeout_seconds=1)
    assert marker.read_text() == 'preserve'
    assert list(out.iterdir()) == [marker]


def test_runner_logs_cannot_become_scanned_project_inputs(tmp_path):
    project = _project(tmp_path / 'project')
    with pytest.raises(ValueError, match='outside the scanned project'):
        execute_scan([sys.executable, '-c', 'pass'], project / 'run', project, timeout_seconds=1)
    assert not (project / 'run').exists()


@pytest.mark.skipif(os.name == 'nt', reason='POSIX scheduler termination signal')
def test_scheduler_sigterm_is_recorded_and_stops_child(tmp_path):
    out = tmp_path / 'run'
    command = [sys.executable, '-c', 'import time; time.sleep(60)']
    code = ('from validation.scan_runner import execute_scan; '
            f'r=execute_scan({command!r}, {str(out)!r}, {str(tmp_path / "project")!r}, timeout_seconds=30); '
            'raise SystemExit(r["wrapper_exit_code"])')
    process = subprocess.Popen([sys.executable, '-c', code])
    try:
        deadline = time.monotonic() + 10
        while time.monotonic() < deadline:
            status = out / 'run-status.json'
            if status.exists() and json.loads(status.read_text()).get('process_id'):
                break
            time.sleep(.02)
        else:
            pytest.fail('wrapper did not start its child')
        process.terminate()
        assert process.wait(timeout=10) == 130
        record = json.loads(status.read_text())
        assert record['execution_status'] == 'interrupted'
        assert record['process_exit_code'] is not None
    finally:
        if process.poll() is None:
            process.kill()
            process.wait(timeout=10)


def test_compact_record_is_last_and_omits_bulky_arrays(tmp_path, monkeypatch):
    import assemblytrace.project as module
    project = _project(tmp_path / 'project')
    out = tmp_path / 'audit'
    calls = []
    original = module.atomic_write_text
    def track(path, content):
        calls.append(Path(path).name)
        return original(path, content)
    monkeypatch.setattr(module, 'atomic_write_text', track)
    result = run_project(project, out, quiet=True)
    compact = json.loads((out / SUMMARY_NAME).read_text())
    assert calls[-1] == SUMMARY_NAME
    assert compact['run_id'] == result['run_id']
    assert 'pairs' not in compact['graph'] and 'scan' not in compact
    assert 'events' not in compact and 'detail' not in compact['attributions'][0]
    assert validate_summary(compact, out, project=project, required_outputs=[n for n in OUTPUTS if n != SUMMARY_NAME]) == []


def test_failed_export_retains_explicit_incomplete_record(tmp_path, monkeypatch):
    import assemblytrace.project as module
    project = _project(tmp_path / 'project')
    def fail(*args, **kwargs):
        raise OSError('injected HTML export failure')
    monkeypatch.setattr(module, 'render', fail)
    with pytest.raises(OSError, match='injected'):
        run_project(project, tmp_path / 'audit', quiet=True)
    compact = json.loads((tmp_path / 'audit' / SUMMARY_NAME).read_text())
    assert compact['complete'] is False
    assert validate_summary(compact, tmp_path / 'audit') == ['compact summary does not mark completion']


def test_census_compact_and_legacy_agree_and_missing_candidates_are_retained(tmp_path, monkeypatch):
    first, second = _project(tmp_path / 'first'), _project(tmp_path / 'second')
    run_project(first, first / 'audit', quiet=True)
    run_project(second, second / 'audit', quiet=True)
    (second / 'audit' / SUMMARY_NAME).unlink()
    missing = tmp_path / 'missing'
    summary = summarize_deposits([first, second, missing])
    assert summary['candidates'] == 3
    assert summary['totals']['included'] == 2 and summary['totals']['no_scan'] == 1
    a, b, c = summary['deposits']
    for key in ('bound_files', 'status_counts', 'flagged', 'verdict'):
        assert a[key] == b[key]
    assert a['execution_status'] == 'compact_outputs_present'
    assert b['execution_status'] == 'legacy_outputs_present'
    assert not c['included']
    monkeypatch.setattr(json, 'load', lambda *a, **k: pytest.fail('full scan JSON must not be parsed for compact result'))
    assert summarize_deposits([first])['totals']['included'] == 1


def test_census_invalid_compact_cannot_fall_back_to_stale_full_result(tmp_path):
    project = _project(tmp_path / 'project')
    run_project(project, project / 'audit', quiet=True)
    compact = project / 'audit' / SUMMARY_NAME
    compact.write_text('{"schema":"wrong"}')
    summary = summarize_deposits([project])
    assert summary['totals'] == {'incomplete': 1}
    assert summary['deposits'][0]['reason'] == 'incomplete scan'


def test_census_reports_timeout_explicitly(tmp_path):
    out = tmp_path / 'run'
    execute_scan([sys.executable, '-c', 'import time; time.sleep(60)'], out, tmp_path / 'project', timeout_seconds=.1)
    summary = summarize_deposits([out])
    assert summary['totals'] == {'execution_timeout': 1}
    assert summary['deposits'][0]['execution_status'] == 'timeout'
