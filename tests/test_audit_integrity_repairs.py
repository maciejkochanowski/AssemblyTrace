"""Behavioral regressions for the 2026-11-11 integrity and export audit."""
import gzip
import json
import os
import random

import pytest

from assemblytrace.cli import cli_entry
from assemblytrace.project import OUTPUTS, run_project
from assemblytrace.prov import verify_lock


def _sequence(seed=373, length=1000):
    rng = random.Random(seed)
    return ''.join(rng.choice('ACGT') for _ in range(length))


def _fasta(path, sequence):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f'>ctg\n{sequence}\n', encoding='utf-8')


def _link(target, path, *, directory=False):
    try:
        path.symlink_to(target, target_is_directory=directory)
    except (OSError, NotImplementedError) as exc:
        pytest.skip(f'Symbolic links unavailable: {exc}')


def test_verify_invalid_pinned_fasta_fails_with_complete_diagnostics(tmp_path, capsys):
    project, out = tmp_path / 'project', tmp_path / 'audit'
    fasta = project / 'assembly.fa'
    _fasta(fasta, 'ACGTACGT')
    run_project(project, out, quiet=True)
    _fasta(fasta, 'ACGTXCGT')
    assert cli_entry(['verify', str(project), '--lock', str(out / 'assemblytrace.lock.json')]) == 2
    captured = capsys.readouterr()
    report = json.loads(captured.out)
    assert report['status'] == 'fail'
    assert report['checked'] == 1 and report['ok'] == 0
    assert report['unverifiable'][0]['path'] == 'assembly.fa'
    assert report['coverage'] == {'required': 1, 'verified': 0, 'fraction': 0.0}
    assert 'Traceback' not in captured.err


def test_verify_hashless_entry_is_partial_and_never_cli_success(tmp_path, capsys):
    project = tmp_path / 'project'
    project.mkdir()
    reads = project / 'reads.fastq'
    reads.write_text('@read\nACGT\n+\nIIII\n', encoding='utf-8')
    lock = {'schema': 'assemblytrace.lock.v1', 'versions': [], 'artefacts': [
        {'path': reads.name, 'kind': 'fastq', 'size': reads.stat().st_size, 'sha256': None}]}
    lock_path = tmp_path / 'lock.json'
    lock_path.write_text(json.dumps(lock), encoding='utf-8')
    assert cli_entry(['verify', str(project), '--lock', str(lock_path)]) == 2
    report = json.loads(capsys.readouterr().out)
    assert report['status'] == 'partial'
    assert report['unverifiable'] == [{'path': reads.name, 'reason': 'no_digest_pinned'}]
    assert report['coverage']['fraction'] == 0


def test_verify_valid_and_invalid_entries_are_all_accounted_for(tmp_path):
    project, out = tmp_path / 'project', tmp_path / 'audit'
    _fasta(project / 'assembly.fa', 'ACGTACGT')
    notes = project / 'workflow.sh'
    notes.write_text('#!/bin/sh\n# recorded workflow\n', encoding='utf-8')
    run_project(project, out, quiet=True)
    lock = json.loads((out / 'assemblytrace.lock.json').read_text())
    report = verify_lock(project, lock)
    assert report['status'] == 'pass'
    assert report['checked'] == report['ok'] == 2
    assert report['coverage']['fraction'] == 1
    _fasta(project / 'assembly.fa', 'ACGTXCGT')
    report = verify_lock(project, lock)
    assert report['status'] == 'fail'
    assert report['checked'] == 2 and report['ok'] == 1
    assert report['coverage']['fraction'] == .5


@pytest.mark.parametrize('collision', ['changes.vcf', 'a.bed', 'b.bed'])
def test_curation_directory_alias_rejected_before_any_export(tmp_path, capsys, collision):
    project, out = tmp_path / 'project', tmp_path / 'audit'
    seq = _sequence()
    _fasta(project / 'a.fa', seq)
    _fasta(project / 'b.fa', seq[:400] + ('C' if seq[400] != 'C' else 'A') + seq[401:])
    os.utime(project / 'a.fa', (1000, 1000))
    os.utime(project / 'b.fa', (2000, 2000))
    tracks = project / 'tracks'
    tracks.mkdir()
    target = tracks / ('v1_to_v2.' + collision)
    target.write_text('##fileformat=VCFv4.2\n# preserve this input\n' if collision.endswith('vcf')
                      else 'ctg\t1\t2\toriginal\n', encoding='utf-8')
    original = {p: p.read_bytes() for p in project.rglob('*') if p.is_file()}
    out.mkdir()
    _link(tracks, out / 'curation', directory=True)
    assert cli_entry(['scan', str(project), '--out-dir', str(out), '--latest', 'b.fa', '--quiet']) == 2
    captured = capsys.readouterr()
    assert 'aliases an input' in captured.err
    assert 'Traceback' not in captured.err
    assert {p: p.read_bytes() for p in original} == original
    assert set(tracks.iterdir()) == {target}
    assert not any((out / n).exists() for n in OUTPUTS)


@pytest.mark.parametrize('name', ['bad.fa', 'bad.fna', 'bad.faa', 'bad.ffn.gz', 'bad.fas.gz'])
@pytest.mark.parametrize('payload', [b'', b'not a FASTA\n'])
def test_malformed_declared_fasta_is_an_integrity_error(tmp_path, name, payload):
    project, out = tmp_path / 'project', tmp_path / 'audit'
    _fasta(project / 'ok.fa', _sequence())
    (project / name).write_bytes(gzip.compress(payload) if name.endswith('.gz') else payload)
    result = run_project(project, out, quiet=True)
    assert result['verdict']['status'] == 'fail'
    issues = [x for x in result['control']['integrity'] if x['file'] == name]
    assert any(x['severity'] == 'error' for x in issues)


def test_empty_marker_is_informational_and_fasta_leading_blank_lines_are_valid(tmp_path):
    project, out = tmp_path / 'project', tmp_path / 'audit'
    _fasta(project / 'ok.fa', _sequence())
    fasta = project / 'ok.fa'
    fasta.write_text('\n\n' + fasta.read_text(), encoding='utf-8')
    (project / 'finished.marker').touch()
    result = run_project(project, out, quiet=True)
    assert result['verdict']['status'] == 'pass'
    assert result['graph']['versions']
    issues = [x for x in result['control']['integrity'] if x['file'] == 'finished.marker']
    assert issues == [{'file': 'finished.marker', 'code': 'EMPTY_FILE', 'severity': 'info'}]


def test_prov_records_reverse_order_parent_and_directional_event_counts(tmp_path):
    project, out = tmp_path / 'project', tmp_path / 'audit'
    sequence = _sequence()
    _fasta(project / 'draft.fa', sequence)
    _fasta(project / 'polished.fa', sequence[:400] + 'A' + sequence[400:])
    os.utime(project / 'draft.fa', (5000, 5000))
    os.utime(project / 'polished.fa', (1000, 1000))
    (project / 'run.sh').write_text('medaka_consensus -i reads.fq -d draft.fa -o polished.fa\n', encoding='utf-8')
    result = run_project(project, out, quiet=True)
    edges = {(v['parent'], v['id']) for v in result['graph']['versions'] if v.get('parent')}
    assert edges == {('v2', 'v1')}
    prov = json.loads((out / 'prov.json').read_text())
    crate = json.loads((out / 'assemblytrace-ro-crate-metadata.json').read_text())
    exported = {(d['prov:usedEntity'].split('/')[-1], d['prov:generatedEntity'].split('/')[-1])
                for d in prov['wasDerivedFrom'].values() if d.get('prov:type') == 'prov:Revision'}
    assert exported == edges
    activity = prov['activity']['at:transition/v2_to_v1']
    assert activity['at:events_by_type_INS'] == 1
    assert activity['at:events_by_type_DEL'] == 0
    crate_edges = {(v['assemblytrace:derivedFrom']['@id'][1:], v['@id'][1:])
                   for v in crate['@graph'] if 'assemblytrace:derivedFrom' in v}
    assert crate_edges == edges
