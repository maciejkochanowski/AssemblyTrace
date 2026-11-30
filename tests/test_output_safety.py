"""Input-preservation and atomic-publication regressions."""
import hashlib
import os
from pathlib import Path
import sys

import pytest

from assemblytrace.provenance import capture_manifest, capture_run


def assembly(tmp_path):
    path = tmp_path / 'assembly.fa'
    path.write_text('>a\nACGT\n', encoding='utf-8')
    return path


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def link(source, destination, kind):
    try:
        if kind == 'symlink':
            destination.symlink_to(source)
        else:
            os.link(source, destination)
    except (OSError, NotImplementedError) as exc:
        pytest.skip(f'{kind} unavailable on this platform: {exc}')
    return destination


def test_snapshot_rejects_assembly_as_output(tmp_path):
    fa = assembly(tmp_path)
    before = digest(fa)
    with pytest.raises(ValueError, match='[Oo]utput|alias|overlap'):
        capture_manifest(fa, [], fa)
    assert digest(fa) == before


def test_capture_run_rejects_assembly_as_output_before_execution(tmp_path):
    fa = assembly(tmp_path)
    marker = tmp_path / 'executed'
    before = digest(fa)
    with pytest.raises(ValueError, match='[Oo]utput|alias|overlap'):
        capture_run(fa, [sys.executable, '-c', f'from pathlib import Path; Path({str(marker)!r}).touch()'], [], fa)
    assert not marker.exists()
    assert digest(fa) == before


@pytest.mark.parametrize('kind', ['symlink', 'hardlink'])
def test_snapshot_rejects_linked_input_output(tmp_path, kind):
    fa = assembly(tmp_path)
    out = link(fa, tmp_path / 'manifest.json', kind)
    before = digest(fa)
    with pytest.raises(ValueError, match='[Oo]utput|alias|overlap'):
        capture_manifest(fa, [], out)
    assert digest(fa) == before


def test_snapshot_rejects_artifact_as_output(tmp_path):
    fa = assembly(tmp_path)
    artifact = tmp_path / 'qc.txt'
    artifact.write_text('original report')
    with pytest.raises(ValueError):
        capture_manifest(fa, [artifact], artifact)
    assert artifact.read_text() == 'original report'


def test_relative_output_alias_rejected(tmp_path, monkeypatch):
    from assemblytrace.io_safety import validate_output_paths
    fa = assembly(tmp_path)
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError):
        validate_output_paths([fa], [Path('nested') / '..' / fa.name])


@pytest.mark.parametrize('kind', ['symlink', 'hardlink'])
def test_mutual_output_alias_rejected(tmp_path, kind):
    from assemblytrace.io_safety import validate_output_paths
    first = tmp_path / 'one'
    first.write_text('old')
    second = link(first, tmp_path / 'two', kind)
    with pytest.raises(ValueError):
        validate_output_paths([], [first, second])


def test_atomic_write_failure_preserves_old_output_and_cleans_temp(tmp_path, monkeypatch):
    from assemblytrace import io_safety
    output = tmp_path / 'manifest.json'
    output.write_text('old manifest')
    def refuse_replace(source, destination):
        raise OSError('replacement failed')
    monkeypatch.setattr(io_safety.os, 'replace', refuse_replace)
    with pytest.raises(OSError, match='replacement failed'):
        io_safety.atomic_write_text(output, 'new manifest')
    assert output.read_text() == 'old manifest'
    assert sorted(p.name for p in tmp_path.iterdir()) == ['manifest.json']


def test_atomic_write_replaces_symlink_without_modifying_target(tmp_path):
    from assemblytrace.io_safety import atomic_write_text
    target = tmp_path / 'old.txt'
    target.write_text('keep')
    output = link(target, tmp_path / 'output.txt', 'symlink')
    atomic_write_text(output, 'new')
    assert target.read_text() == 'keep'
    assert output.read_text() == 'new'
    assert not output.is_symlink()


@pytest.mark.parametrize('kind', ['symlink', 'hardlink'])
def test_capture_run_rechecks_output_link_created_by_command(tmp_path, kind):
    fa = assembly(tmp_path)
    output = tmp_path / 'manifest.json'
    capability_probe = link(fa, tmp_path / 'link_probe', kind)
    capability_probe.unlink()
    script = (f'from pathlib import Path; Path({str(output)!r}).symlink_to({str(fa)!r})'
              if kind == 'symlink' else f'import os; os.link({str(fa)!r}, {str(output)!r})')
    before = digest(fa)
    with pytest.raises(ValueError, match='[Oo]utput|alias|overlap'):
        capture_run(fa, [sys.executable, '-c', script], [], output)
    assert digest(fa) == before


def test_capture_run_detects_retargeted_assembly_symlink(tmp_path):
    fa = assembly(tmp_path)
    other = tmp_path / 'other.fa'
    other.write_text('>other\nTTTT\n')
    nominated = link(fa, tmp_path / 'input.fa', 'symlink')
    output = tmp_path / 'manifest.json'
    script = f'from pathlib import Path; p=Path({str(nominated)!r}); p.unlink(); p.symlink_to({str(other)!r})'
    with pytest.raises(RuntimeError, match='Assembly changed'):
        capture_run(nominated, [sys.executable, '-c', script], [], output)
    assert not output.exists()
    assert fa.read_text() == '>a\nACGT\n'


def test_capture_run_publishes_complete_manifest_once(tmp_path, monkeypatch):
    import json
    from assemblytrace import provenance
    fa = assembly(tmp_path)
    output = tmp_path / 'manifest.json'
    published = []
    real_write = provenance.atomic_write_text
    def record_write(path, text):
        published.append(json.loads(text))
        real_write(path, text)
    monkeypatch.setattr(provenance, 'atomic_write_text', record_write)
    result = capture_run(fa, [sys.executable, '-c', 'pass'], [], output)
    assert len(published) == 1
    assert published[0] == result
    assert published[0]['input_binding'] == 'not_verified'
