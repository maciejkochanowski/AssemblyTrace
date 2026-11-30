"""A failed repeated export must never reuse an earlier completion record."""
import json
import os
import random
from pathlib import Path

import pytest

import assemblytrace.project as project_module
from assemblytrace.summary import OUTPUTS, SUMMARY_NAME, validate_summary
from validation.census_summary import read_result


def _project(root, *, two_versions=False):
    root.mkdir()
    if two_versions:
        rng = random.Random(11)
        sequence = ''.join(rng.choices('ACGT', k=2000))
    else:
        sequence = 'ACGTACGTACGT'
    fasta = root / 'a.fa'
    fasta.write_text('>ctg\n' + sequence + '\n', encoding='utf-8')
    os.utime(fasta, (1000, 1000))
    if two_versions:
        changed = sequence[:400] + ('C' if sequence[400] != 'C' else 'A') + sequence[401:]
        second = root / 'b.fa'
        second.write_text('>ctg\n' + changed + '\n', encoding='utf-8')
        os.utime(second, (2000, 2000))
    return root


def _snapshot(root):
    return {p.relative_to(root): p.read_bytes() for p in root.rglob('*') if p.is_file()}


def _assert_incomplete(base, old_run_id):
    out = base / 'audit'
    marker = json.loads((out / SUMMARY_NAME).read_text(encoding='utf-8'))
    assert marker['complete'] is False
    assert marker['run_id'] != old_run_id
    assert validate_summary(marker, out, required_outputs=[n for n in OUTPUTS if n != SUMMARY_NAME]) == [
        'compact summary does not mark completion']
    result, provenance, reason = read_result(base)
    assert result is None
    assert reason == 'incomplete scan'
    assert 'does not mark completion' in provenance['error']
    return marker


def test_same_size_failed_overwrite_is_not_accepted_as_old_complete_scan(tmp_path, monkeypatch):
    project = _project(tmp_path / 'project')
    out = tmp_path / 'audit'
    first = project_module.run_project(project, out, quiet=True)
    before_size = (out / 'scan.json').stat().st_size
    fasta = project / 'a.fa'
    fasta.write_text('>ctg\nACGTTCGTACGT\n', encoding='utf-8')
    os.utime(fasta, (1000, 1000))

    def fail_render(*args, **kwargs):
        raise OSError('injected HTML export failure')

    monkeypatch.setattr(project_module, 'render', fail_render)
    with pytest.raises(OSError, match='injected HTML'):
        project_module.run_project(project, out, quiet=True)
    full = json.loads((out / 'scan.json').read_text(encoding='utf-8'))
    assert (out / 'scan.json').stat().st_size == before_size
    marker = _assert_incomplete(tmp_path, first['run_id'])
    assert marker['run_id'] == full['run_id']
    assert all((out / name).is_file() for name in OUTPUTS)


def test_successful_repeated_scan_replaces_marker_with_current_run(tmp_path):
    project = _project(tmp_path / 'project')
    out = tmp_path / 'audit'
    first = project_module.run_project(project, out, quiet=True)
    (project / 'a.fa').write_text('>ctg\nACGTTCGTACGT\n', encoding='utf-8')
    second = project_module.run_project(project, out, quiet=True)
    compact, provenance, reason = read_result(tmp_path)
    assert reason is None
    assert compact['complete'] is True
    assert first['run_id'] != second['run_id'] == compact['run_id'] == provenance['run_id']
    assert compact['graph']['versions'][0]['digest'] != first['graph']['versions'][0]['digest']


def test_failure_before_full_json_write_prevents_legacy_fallback(tmp_path, monkeypatch):
    project = _project(tmp_path / 'project')
    out = tmp_path / 'audit'
    first = project_module.run_project(project, out, quiet=True)
    old_files = _snapshot(out)

    def fail_control(*args, **kwargs):
        raise OSError('injected control failure before full JSON')

    monkeypatch.setattr(project_module, 'project_control', fail_control)
    with pytest.raises(OSError, match='injected control'):
        project_module.run_project(project, out, quiet=True)
    _assert_incomplete(tmp_path, first['run_id'])
    # All nine old legacy files remain valid and nonempty. Their presence must
    # not allow a fallback when the current export attempt is incomplete.
    assert {p: b for p, b in _snapshot(out).items() if p.name != SUMMARY_NAME} == {
        p: b for p, b in old_files.items() if p.name != SUMMARY_NAME}


def test_incomplete_marker_precedes_first_curation_export(tmp_path, monkeypatch):
    project = _project(tmp_path / 'project', two_versions=True)
    out = tmp_path / 'audit'
    first = project_module.run_project(project, out, quiet=True)
    assert first['curation']

    def fail_curation(*args, **kwargs):
        _assert_incomplete(tmp_path, first['run_id'])
        raise OSError('injected curation failure')

    monkeypatch.setattr(project_module, 'write_curation', fail_curation)
    with pytest.raises(OSError, match='injected curation'):
        project_module.run_project(project, out, quiet=True)
    _assert_incomplete(tmp_path, first['run_id'])


def test_marker_publication_failure_preserves_all_previous_outputs(tmp_path, monkeypatch):
    project = _project(tmp_path / 'project', two_versions=True)
    out = tmp_path / 'audit'
    first = project_module.run_project(project, out, quiet=True)
    original_files = _snapshot(out)
    calls = []

    def fail_marker(path, content):
        calls.append(Path(path).name)
        assert Path(path).name == SUMMARY_NAME
        assert json.loads(content)['complete'] is False
        raise OSError('injected marker publication failure')

    monkeypatch.setattr(project_module, 'atomic_write_text', fail_marker)
    with pytest.raises(OSError, match='injected marker'):
        project_module.run_project(project, out, quiet=True)
    assert calls == [SUMMARY_NAME]
    assert _snapshot(out) == original_files
    result, _, reason = read_result(tmp_path)
    assert reason is None and result['run_id'] == first['run_id']


@pytest.mark.parametrize('dynamic', [False, True])
def test_safety_rejection_preserves_existing_marker_outputs_and_inputs(tmp_path, dynamic):
    project = _project(tmp_path / 'project', two_versions=dynamic)
    out = tmp_path / 'audit'
    project_module.run_project(project, out, quiet=True)
    if dynamic:
        old_curation = out / 'curation'
        collision_name = next(old_curation.glob('*.vcf')).name
        old_curation.rename(out / 'curation.previous')
        tracks = project / 'tracks'
        tracks.mkdir()
        (tracks / collision_name).write_text('##fileformat=VCFv4.2\n# preserve input\n', encoding='utf-8')
        target, link, is_directory = tracks, out / 'curation', True
    else:
        target, link, is_directory = project / 'a.fa', out / 'report.html', False
        link.unlink()
    try:
        link.symlink_to(target, target_is_directory=is_directory)
    except (OSError, NotImplementedError) as exc:
        pytest.skip(f'Symlinks unavailable: {exc}')
    old_outputs = _snapshot(out)
    old_inputs = {p: p.read_bytes() for p in project.rglob('*') if p.is_file() and '.assemblytrace' not in p.parts}
    with pytest.raises(ValueError, match='aliases an input'):
        project_module.run_project(project, out, quiet=True)
    assert _snapshot(out) == old_outputs
    assert {p: p.read_bytes() for p in old_inputs} == old_inputs
