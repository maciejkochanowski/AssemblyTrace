"""CLI rejects destructive aliases and malformed JSON through controlled errors."""
import hashlib
import json
import os
from pathlib import Path

import pytest

from assemblytrace.cli import cli_entry
from assemblytrace.provenance import capture_manifest


def write(root, name, content):
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding='utf-8')
    return path


@pytest.mark.parametrize('record', ['assembly', 'artifact'])
@pytest.mark.parametrize('alias', ['direct', 'relative', 'symlink', 'hardlink'])
def test_resolve_rejects_manifest_recorded_input_as_output(tmp_path, capsys, monkeypatch, record, alias):
    assembly = write(tmp_path, 'assembly.fa', '>ref\nAACCGT\n')
    artifact = write(tmp_path, 'qc.txt', 'original independent QC result\n')
    manifest = tmp_path / 'manifest.json'
    capture_manifest(assembly, [artifact], manifest)
    target = assembly if record == 'assembly' else artifact
    original = target.read_bytes()
    output = target
    if alias == 'relative':
        monkeypatch.chdir(tmp_path)
        output = Path('.') / target.name
    elif alias in ('symlink', 'hardlink'):
        output = tmp_path / 'alias'
        try:
            output.symlink_to(target) if alias == 'symlink' else os.link(target, output)
        except (OSError, NotImplementedError) as exc:
            pytest.skip(f'{alias} unavailable on this platform: {exc}')
    assert cli_entry(['resolve', str(manifest), '--output', str(output)]) == 2
    captured = capsys.readouterr()
    assert target.read_bytes() == original
    assert output.read_bytes() == original
    assert 'Traceback' not in captured.err
    assert 'aliases an input' in captured.err
    assert captured.out == ''


@pytest.mark.parametrize('command', [
    lambda a, b, g, v: ['identity', str(a), str(b)],
    lambda a, b, g, v: [str(a), str(b)],
    lambda a, b, g, v: ['annotation', '--assembly', str(a), '--gff', str(g)],
    lambda a, b, g, v: ['changes', str(a), str(b), '--gff', str(g)],
    lambda a, b, g, v: ['normalize-indels', str(v), '--reference', str(a)],
])
def test_commands_protect_each_explicit_input(tmp_path, capsys, command):
    a = write(tmp_path, 'a.fa', '>ref\nAACCGT\n')
    b = write(tmp_path, 'b.fa', '>ref\nAATCGT\n')
    g = write(tmp_path, 'a.gff3', 'ref\t.\tgene\t1\t6\t.\t+\t.\tID=g\n')
    v = write(tmp_path, 'v.json', '[]')
    args = command(a, b, g, v)
    for candidate in (a, b, g, v):
        if str(candidate) not in args:
            continue
        original = candidate.read_bytes()
        assert cli_entry(args + ['--output', str(candidate)]) == 2
        assert candidate.read_bytes() == original
        captured = capsys.readouterr()
        assert captured.out == ''
        assert 'Traceback' not in captured.err
        assert 'aliases an input' in captured.err


@pytest.mark.parametrize('command', ['paf-changes', 'annotation'])
def test_preflight_protects_auxiliary_inputs(tmp_path, capsys, command):
    files = {name: write(tmp_path, name, content) for name, content in {
        'before.fa': '>ref\nAACCGT\n', 'after.fa': '>query\nAATCGT\n',
        'features.gff3': 'ref\t.\tgene\t1\t6\t.\t+\t.\tID=g\n',
        'proteins.faa': '>gene\nMK\n', 'cds.fa': '>gene\nATGAAA\n',
        'variants.json': '[]', 'reads.sam': '@SQ\tSN:ref\tLN:6\n',
        'reads2.sam': '@SQ\tSN:ref\tLN:6\n',
        'comparison.paf': 'query\t6\t0\t6\t+\tref\t6\t0\t6\t5\t6\t60\tcs:Z::2*ct:3\n',
    }.items()}
    if command == 'paf-changes':
        args = [command, str(files['comparison.paf']), '--before', str(files['before.fa']),
                '--after', str(files['after.fa']), '--gff', str(files['features.gff3'])]
    else:
        args = [command, '--assembly', str(files['before.fa']), '--gff', str(files['features.gff3']),
                '--faa', str(files['proteins.faa']), '--cds', str(files['cds.fa'])]
    for path in files.values():
        if str(path) not in args:
            continue
        original = path.read_bytes()
        assert cli_entry(args + ['--output', str(path)]) == 2
        assert path.read_bytes() == original
        captured = capsys.readouterr()
        assert captured.out == ''
        assert 'aliases an input' in captured.err


def test_cli_atomic_json_publication_failure_preserves_old_output(tmp_path, capsys, monkeypatch):
    import assemblytrace.io_safety as io_safety
    a = write(tmp_path, 'a.fa', '>ref\nAACCGT\n')
    b = write(tmp_path, 'b.fa', '>ref\nAATCGT\n')
    output = write(tmp_path, 'result.json', '{"previous_run": true}\n')
    original = output.read_bytes()
    def reject_replace(source, destination):
        raise OSError('injected replace failure')
    monkeypatch.setattr(io_safety.os, 'replace', reject_replace)
    assert cli_entry(['identity', str(a), str(b), '--output', str(output)]) == 2
    assert output.read_bytes() == original
    captured = capsys.readouterr()
    assert captured.out == ''
    assert 'injected replace failure' in captured.err
    assert 'previous or incomplete result' in captured.err
    assert not list(tmp_path.glob('.result.json.*.tmp'))








@pytest.mark.parametrize('data', [
    None, 7, {}, {'variants': {}}, {'variants': None}, [None], [[]],
    [{'type': 'SNV', 'contig': 'ref', 'ref_pos': 1, 'ref': 'A'}],
    [{'type': 'SNV', 'contig': [], 'ref_pos': 1, 'ref': 'A', 'alt': 'T'}],
    [{'type': 'SNV', 'contig': 'ref', 'ref_pos': True, 'ref': 'A', 'alt': 'T'}],
    [{'type': 'SNV', 'contig': 'ref', 'ref_pos': '1', 'ref': 'A', 'alt': 'T'}],
    [{'type': 'SNV', 'contig': 'ref', 'ref_pos': 0, 'ref': 'A', 'alt': 'T'}],
    [{'type': 'DEL', 'contig': 'ref', 'ref_pos': 0, 'ref': 'A', 'alt': ''}],
    [{'type': 'INS', 'contig': 'ref', 'ref_pos': -1, 'ref': '', 'alt': 'T'}],
    [{'type': 1, 'contig': 'ref', 'ref_pos': 1, 'ref': 'A', 'alt': 'T'}],
    [{'type': 'SNV', 'contig': 'ref', 'ref_pos': 1, 'ref': None, 'alt': 'T'}],
])
@pytest.mark.parametrize('command', ['normalize-indels'])
def test_invalid_variant_json_is_controlled_and_retains_previous_output(tmp_path, capsys, data, command):
    variants = write(tmp_path, 'variants.json', json.dumps(data))
    reference = write(tmp_path, 'reference.fa', '>ref\nAACCGT\n')
    output = write(tmp_path, 'old-result.json', '{"previous_run": true}\n')
    original = output.read_bytes()
    assert cli_entry([command, str(variants), '--reference', str(reference), '--output', str(output)]) == 2
    assert output.read_bytes() == original
    captured = capsys.readouterr()
    assert captured.out == ''
    assert 'Traceback' not in captured.err
    assert 'previous or incomplete result' in captured.err.lower()


def test_insertion_before_first_base_and_unsupported_type_are_reportable(tmp_path, capsys):
    variants = write(tmp_path, 'variants.json', json.dumps({'variants': [
        {'type': 'INS', 'contig': 'ref', 'ref_pos': 0, 'ref': '', 'alt': 'T'},
        {'type': 'COMPLEX', 'contig': 'ref', 'ref_pos': 1, 'ref': 'AA', 'alt': 'TT'},
    ]}))
    reference = write(tmp_path, 'reference.fa', '>ref\nAACCGT\n')
    assert cli_entry(['normalize-indels', str(variants), '--reference', str(reference)]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result['variants'][0]['ref_pos'] == 0
    assert result['variants'][1]['normalization'] == 'not_applicable'


def test_failed_input_identifies_retained_output_as_previous_run(tmp_path, capsys):
    output = write(tmp_path, 'result.json', '{"old": true}\n')
    digest = hashlib.sha256(output.read_bytes()).hexdigest()
    assert cli_entry(['identity', str(tmp_path/'missing.fa'), str(tmp_path/'missing2.fa'), '--output', str(output)]) == 2
    assert hashlib.sha256(output.read_bytes()).hexdigest() == digest
    captured = capsys.readouterr()
    assert 'previous or incomplete result' in captured.err.lower()
    assert str(output) in captured.err


def test_release_protects_discovered_input(tmp_path, capsys):
    project = tmp_path / 'project'
    assembly = write(project, 'assembly.fa', '>ref\nAACCGT\n')
    output = project / 'reports'
    artifact = write(output, 'audit.json', '{"old_qc": true}\n')
    manifest = project / 'manifest.json'
    capture_manifest(assembly, [artifact], manifest)
    original = artifact.read_bytes()
    assert cli_entry(['release-check', '--project-dir', str(project), '--manifest', str(manifest), '--out-dir', str(output)]) == 2
    assert artifact.read_bytes() == original
    assert not (output / 'report.html').exists()
    assert 'Traceback' not in capsys.readouterr().err
