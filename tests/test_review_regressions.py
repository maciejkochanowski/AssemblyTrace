"""Regressions from the code and standards reviews (scan robustness, classification, outputs, drift)."""
import gzip
import json
import os
import random
import stat
from pathlib import Path

import pytest

from assemblytrace.cli import main
from assemblytrace.formats import fasta_subtype
from assemblytrace.project import run_project
from assemblytrace.prov import verify_lock

RNG = random.Random(8)


def _rand(n):
    return ''.join(RNG.choice('ACGT') for _ in range(n))


def _fa(path, seqs):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(''.join(f'>{n}\n{s}\n' for n, s in seqs.items()))


def test_fasta_classes(tmp_path):
    reads = tmp_path / 'hifi.fasta'
    reads.write_text(''.join(f'>m84011_220902_175841_s1/{i}/ccs\n{_rand(200)}\n' for i in range(30)))
    assert fasta_subtype(reads) == 'reads_fasta'
    ffn = tmp_path / 'PROKKA_01012026.ffn'
    ffn.write_text('>x\nATGAAATAA\n')
    assert fasta_subtype(ffn) == 'cds_fasta'
    msa = tmp_path / 'aln.fasta'
    msa.write_text('>a\nAC-GT\n>b\nACGGT\n')
    assert fasta_subtype(msa) == 'msa'
    tr = tmp_path / 'Trinity.fasta'
    tr.write_text(''.join(f'>TRINITY_DN{i}_c0_g1_i1 len=300\n{_rand(300)}\n' for i in range(30)))
    assert fasta_subtype(tr) == 'transcripts'


def test_broken_files_do_not_abort_and_audits_are_not_inputs(tmp_path):
    root = tmp_path / 'p'
    _fa(root / 'asm' / 'a.fa', {'c': _rand(3000)})
    (root / 'asm' / 'b.fa.gz').write_bytes(gzip.compress(b'>c\n' + _rand(3000).encode())[:-20])   # truncated
    (root / 'logs').mkdir()
    (root / 'logs' / 'slurm-1.err').write_text('')                                              # empty log: normal
    r = run_project(root, root / 'audit', quiet=True)
    integ = {(i['file'], i['code']): i['severity'] for i in r['control']['integrity']}
    assert integ[('logs/slurm-1.err', 'EMPTY_FILE')] == 'info'
    assert any(f == 'asm/b.fa.gz' and sev == 'error' for (f, c), sev in integ.items())
    r2 = run_project(root, root / 'audit', quiet=True)          # rescan into the same folder
    assert not any(a['relpath'].startswith('audit/') for a in r2['scan']['artefacts'])
    r3 = run_project(root, root / 'audit2', quiet=True)         # an earlier audit is not an input
    assert not any(a['relpath'].startswith('audit/') for a in r3['scan']['artefacts'])


@pytest.mark.skipif(os.name == 'nt' or os.geteuid() == 0, reason='permissions are not enforced for root')
def test_read_only_project_is_scanned_uncached(tmp_path):
    root = tmp_path / 'p'
    _fa(root / 'a.fa', {'c': _rand(2000)})
    root.chmod(stat.S_IRUSR | stat.S_IXUSR)
    try:
        r = run_project(root, tmp_path / 'o', quiet=True)
        assert r['graph']['versions']
    finally:
        root.chmod(stat.S_IRWXU)


def test_outputs_never_overwrite_inputs_and_verify_sees_new_versions(tmp_path, capsys):
    root = tmp_path / 'p'
    _fa(root / 'asm' / 'v1.fa', {'c': _rand(3000)})
    from assemblytrace.cli import cli_entry
    assert cli_entry(['seqcol', str(root / 'asm' / 'v1.fa'), '--output', str(root / 'asm' / 'v1.fa')]) == 2
    assert (root / 'asm' / 'v1.fa').read_text().startswith('>c')
    run_project(root, tmp_path / 'o', quiet=True)
    lock = json.loads((tmp_path / 'o' / 'assemblytrace.lock.json').read_text())
    assert verify_lock(root, lock)['status'] == 'pass'
    _fa(root / 'asm' / 'v2_polished.fa', {'c': _rand(3000)})
    v = verify_lock(root, lock)
    assert v['status'] == 'fail' and v['new_versions'][0]['path'] == 'asm/v2_polished.fa'
    lockp = tmp_path / 'o' / 'assemblytrace.lock.json'
    assert cli_entry(['verify', str(root), '--lock', str(lockp), '--output', str(lockp)]) == 2
    assert json.loads(lockp.read_text())['schema']


def test_minknow_chunks_are_not_mates(tmp_path):
    from assemblytrace.claims import read_links
    arts = []
    for i in (1, 2):
        arts.append({'relpath': f'raw/FAW123_pass_barcode01_7f3a_{i}.fastq.gz', 'kind': 'fastq',
                     'reads': {'count': 100 * i, 'pair_key': ['FAW123_pass_barcode01_7f3a.fastq.gz', str(i)],
                               'name_sketch': [], 'first_name': f'read{i}'}})
    assert read_links(arts)['pairs'] == []


