"""Replay immutable benchmark inputs and retain the complete truth denominator."""
import copy
import json
import os
from pathlib import Path
import sys

import pytest

from validation import replay_attribution as replay
from validation import synthetic_attribution as synthetic


def _unit(path, *, bad=False):
    project = path / 'project'
    (project / 'assembly').mkdir(parents=True)
    (project / 'files').mkdir()
    (project / 'assembly' / 'a.fa').write_text('>ctg\nACGTACGTACGTACGTACGTACGT\n', encoding='utf-8')
    (project / 'files' / 'listed.bed').write_text('ctg\t0\t4\n', encoding='utf-8')
    (project / 'files' / 'withheld.bed').write_text('absent\t0\t4\n', encoding='utf-8')
    (path / 'truth.tsv').write_text('files/listed.bed\tassembly/a.fa\nfiles/withheld.bed\twithheld\n', encoding='utf-8')
    cache = project / '.assemblytrace' / 'cache'
    cache.mkdir(parents=True)
    (cache / 'original-cache-sentinel').write_text('preserve the original cache too', encoding='utf-8')
    if bad:
        (project / 'bad.fa').write_bytes(b'not fasta\n')
    for item in path.rglob('*'):
        if item.is_file():
            os.utime(item, ns=(1234567890000000000, 1234567890000000000))
    return path


def _seed(path, seed=7, cases=None):
    for case in synthetic.CASES if cases is None else cases:
        _unit(path / f'{case}_s{seed}')
    return path


def _all_bytes(path):
    return {p.relative_to(path).as_posix(): (p.read_bytes(), p.stat().st_mtime_ns)
            for p in path.rglob('*') if p.is_file()}


def _run(input_root, out, **kwargs):
    return replay.replay(input_root, out, source_root=replay.ROOT, python=sys.executable,
                         threads=1, timeout_seconds=30, **kwargs)


def test_actual_real_replay_preserves_sources_and_accepts_completed_fail_audit(tmp_path):
    source = _unit(tmp_path / 'original', bad=True)
    before = _all_bytes(source)
    out = tmp_path / 'replay'
    result = _run(source, out, dataset='real', label='R1_test')
    assert result['complete'] is True and result['exit_code'] == 0
    assert result['expected_cases'] == result['completed_cases'] == 1
    assert result['expected_truth_rows'] == result['scored_rows'] == 2
    assert result['original_inputs_unchanged'] is True
    assert result['runs'][0]['audit_status'] == 'fail'
    assert result['runs'][0]['process_exit_code'] == 2
    assert _all_bytes(source) == before
    assert not (out / 'staged/project/project/.assemblytrace/cache/original-cache-sentinel').exists()
    output = out / 'real_R1_test.json'
    scored = json.loads(output.read_text())
    assert scored['files'] == len(scored['detail']) == sum(scored['results'].values()) == 2
    assert {r['file'] for r in scored['detail']} == {'files/listed.bed', 'files/withheld.bed'}
    assert result['output']['sha256'] == replay.file_identity(output)['sha256']
    assert 'validation/replay_attribution.py' in result['source_files']
    assert result['source']['python_sources_sha256']


def test_actual_full_synthetic_replay_scores_each_case_once_without_generation(tmp_path, monkeypatch):
    source = _seed(tmp_path / 'original')
    before = _all_bytes(source)
    monkeypatch.setattr(synthetic, 'build', lambda *a, **k: pytest.fail('Replay must not regenerate a benchmark'))
    monkeypatch.setattr(synthetic, 'score', lambda *a, **k: pytest.fail('Replay must not execute a second scan while scoring'))
    out = tmp_path / 'replay'
    result = _run(source, out, dataset='synthetic', seed=7)
    assert result['complete'] is True and result['exit_code'] == 0
    assert result['full_synthetic_cohort'] is True
    assert result['expected_cases'] == result['completed_cases'] == len(synthetic.CASES)
    assert result['expected_truth_rows'] == result['scored_rows'] == 2 * len(synthetic.CASES)
    assert _all_bytes(source) == before
    rows = json.loads((out / 'synthetic_attribution_seed7.json').read_text())
    assert len(rows) == 20
    assert {row['case'] for row in rows} == set(synthetic.CASES)
    assert len(list((out / 'runs').rglob('run-status.json'))) == len(synthetic.CASES)
    assert all(row['execution_status'] == 'completed' for row in result['runs'])


def test_explicit_subset_is_labelled_and_default_requires_every_case(tmp_path):
    source = _seed(tmp_path / 'original', cases=['standard'])
    with pytest.raises(ValueError, match='Missing required case'):
        _run(source, tmp_path / 'missing', dataset='synthetic', seed=7)
    assert not (tmp_path / 'missing').exists()
    result = _run(source, tmp_path / 'subset', dataset='synthetic', seed=7, cases=['standard'])
    assert result['complete'] is True
    assert result['full_synthetic_cohort'] is False
    assert result['parameters']['cases'] == ['standard']
    assert result['expected_cases'] == 1 and result['expected_truth_rows'] == 2


def test_actual_timeout_preserves_failure_and_never_publishes_partial_seed(tmp_path, monkeypatch):
    source = _seed(tmp_path / 'original')
    execute = replay.scan_runner.execute_scan
    attempts = []

    def timeout(command, run_dir, project, **kwargs):
        attempts.append(run_dir)
        return execute([sys.executable, '-c', 'import time; time.sleep(10)'], run_dir, project,
                       timeout_seconds=.05, env=kwargs['env'], child_environment=kwargs['child_environment'])

    monkeypatch.setattr(replay.scan_runner, 'execute_scan', timeout)
    out = tmp_path / 'failed'
    result = _run(source, out, dataset='synthetic', seed=7)
    assert result['complete'] is False and result['exit_code'] == 124
    assert result['expected_cases'] == 10 and result['expected_truth_rows'] == 20
    assert result['completed_cases'] == result['scored_rows'] == 0
    assert result['runs'][0]['execution_status'] == 'timeout'
    assert all(row['execution_status'] == 'not_started' for row in result['runs'][1:])
    assert len(attempts) == 1
    assert not (out / 'synthetic_attribution_seed7.json').exists()
    assert json.loads((out / 'runs/standard/run-status.json').read_text())['execution_status'] == 'timeout'


def test_source_change_during_execution_invalidates_replay(tmp_path, monkeypatch):
    source = _unit(tmp_path / 'original')
    execute = replay.scan_runner.execute_scan

    def change_original(*args, **kwargs):
        result = execute(*args, **kwargs)
        (source / 'project/files/listed.bed').write_text('ctg\t1\t4\n', encoding='utf-8')
        return result

    monkeypatch.setattr(replay.scan_runner, 'execute_scan', change_original)
    out = tmp_path / 'failed'
    result = _run(source, out, dataset='real', label='R1')
    assert result['complete'] is False and result['exit_code'] == 1
    assert result['original_inputs_unchanged'] is False
    assert not (out / 'real_R1.json').exists()
    assert any('Original benchmark inputs changed' in error for error in result['errors'])


@pytest.mark.parametrize('failure', ['duplicate_truth', 'missing_artefact', 'missing_reference', 'noncanonical_path'])
def test_invalid_truth_fails_before_execution_without_outputs(tmp_path, monkeypatch, failure):
    source = _unit(tmp_path / 'original')
    truth = source / 'truth.tsv'
    if failure == 'duplicate_truth':
        truth.write_text(truth.read_text() + 'files/listed.bed\twithheld\n')
    elif failure == 'missing_artefact':
        truth.write_text('files/missing.bed\twithheld\n')
    elif failure == 'missing_reference':
        truth.write_text('files/listed.bed\tassembly/missing.fa\n')
    else:
        truth.write_text('files/../files/listed.bed\tassembly/a.fa\n')
    monkeypatch.setattr(replay.scan_runner, 'environment', lambda *a: pytest.fail('Invalid input must not execute'))
    with pytest.raises(ValueError):
        _run(source, tmp_path / 'invalid', dataset='real', label='R1')
    assert not (tmp_path / 'invalid').exists()


@pytest.mark.parametrize('cases', [['standard', 'standard'], ['unknown'], []])
def test_duplicate_unknown_or_empty_case_cohorts_are_rejected(tmp_path, cases):
    source = _seed(tmp_path / 'original', cases=['standard'])
    with pytest.raises(ValueError, match='distinct known'):
        _run(source, tmp_path / 'invalid', dataset='synthetic', seed=7, cases=cases)


def test_existing_and_overlapping_output_paths_are_preserved(tmp_path):
    source = _unit(tmp_path / 'original')
    out = tmp_path / 'existing'
    out.mkdir()
    sentinel = out / 'sentinel'
    sentinel.write_text('unchanged')
    with pytest.raises(ValueError, match='new directory'):
        _run(source, out, dataset='real', label='R1')
    assert sentinel.read_text() == 'unchanged'
    with pytest.raises(ValueError, match='must not overlap'):
        _run(source, source / 'unsafe', dataset='real', label='R1')
    assert not (source / 'unsafe').exists()


def test_cli_rejects_missing_units_with_nonzero_status(tmp_path, capsys):
    result = replay.main(['--dataset', 'real', '--input', str(tmp_path / 'missing'),
                          '--out', str(tmp_path / 'out'), '--source-root', str(replay.ROOT), '--label', 'R1'])
    assert result == 1
    assert 'does not exist' in capsys.readouterr().err


def _score_fixture():
    versions = [{'id': 'v1', 'content_class': 'A', 'files': ['assembly/a.fa']},
                {'id': 'v2', 'content_class': 'A', 'files': ['assembly/copy.fa']},
                {'id': 'v3', 'content_class': 'B', 'files': ['assembly/b.fa']}]
    return {'graph': {'versions': versions}, 'attributions': []}


@pytest.mark.parametrize('truth,status,best,expected,covered', [
    ('assembly/a.fa', 'strong', 'v1', 'correct_confident', True),
    ('assembly/a.fa', 'weak', 'v2', 'correct_weak', True),
    ('assembly/a.fa', 'undecided', ['v1', 'v2'], 'correct_tied_identical', True),
    ('assembly/a.fa', 'undecided', ['v1', 'v3'], 'undecided_covering_truth', True),
    ('assembly/a.fa', 'strong', 'v3', 'wrong_confident', False),
    ('assembly/a.fa', 'weak', 'v3', 'wrong_weak', False),
    ('assembly/a.fa', 'no_evidence', None, 'no_evidence', False),
    ('assembly/a.fa', 'not_version_bound', None, 'not_version_bound', False),
    ('withheld', 'matches_no_version', None, 'withheld_detected', None),
    ('withheld', 'strong', 'v1', 'withheld_assigned_confident', None),
    ('withheld', 'weak', 'v1', 'withheld_assigned_weak', None),
    ('withheld', 'undecided', ['v1', 'v3'], 'withheld_undecided', None),
    ('mixed', 'conflicting_evidence', None, 'mixed_flagged', None),
    ('mixed', 'strong', 'v1', 'mixed_strong', None),
])
def test_pure_synthetic_scoring_retains_protocol_outcomes(truth, status, best, expected, covered):
    scan = _score_fixture()
    scan['attributions'] = [{'relpath': 'files/x.gff', 'attribution': {'status': status, 'best': best}}]
    before = copy.deepcopy(scan)
    result = synthetic.score_result(scan, {'files/x.gff': truth})
    assert result == [{'file': 'files/x.gff', 'kind': 'gff', 'truth': truth, 'status': status,
                       'best': best if isinstance(best, list) else [best] if best else [],
                       'result': expected, 'covered': covered, 'basis': None, 'capped_from': None}]
    assert scan == before


@pytest.mark.parametrize('failure', ['duplicate_id', 'duplicate_file', 'duplicate_attribution', 'unknown_best', 'unknown_truth'])
def test_pure_synthetic_scoring_rejects_ambiguous_joins(failure):
    scan = _score_fixture()
    scan['attributions'] = [{'relpath': 'files/x.gff', 'attribution': {'status': 'strong', 'best': 'v1'}}]
    truth = {'files/x.gff': 'assembly/a.fa'}
    if failure == 'duplicate_id':
        scan['graph']['versions'][1]['id'] = 'v1'
    elif failure == 'duplicate_file':
        scan['graph']['versions'][1]['files'] = ['assembly/a.fa']
    elif failure == 'duplicate_attribution':
        scan['attributions'] *= 2
    elif failure == 'unknown_best':
        scan['attributions'][0]['attribution']['best'] = 'missing'
    else:
        truth['files/x.gff'] = 'assembly/unknown.fa'
    with pytest.raises(ValueError):
        synthetic.score_result(scan, truth)


def test_missing_synthetic_attribution_keeps_the_truth_row():
    rows = synthetic.score_result(_score_fixture(), {'files/x.gff': 'assembly/a.fa'})
    assert len(rows) == 1
    assert rows[0]['result'] == rows[0]['status'] == 'not_scanned'


def test_missing_content_classes_do_not_make_distinct_versions_identical():
    scan = _score_fixture()
    for version in scan['graph']['versions']:
        version['content_class'] = None
    scan['attributions'] = [{'relpath': 'files/x.gff', 'attribution': {'status': 'strong', 'best': 'v3'}}]
    rows = synthetic.score_result(scan, {'files/x.gff': 'assembly/a.fa'})
    assert rows[0]['result'] == 'wrong_confident' and rows[0]['covered'] is False
