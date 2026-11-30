"""Control of every stage: raw reads, indexes, declared versus observed provenance, chains, stages."""
import base64
import gzip
import hashlib
import json
import random
from pathlib import Path

import pytest

from assemblytrace.project import run_project

RNG = random.Random(17)
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}


def _rand(n):
    return ''.join(RNG.choice('ACGT') for _ in range(n))


def _orf(n):
    body = []
    while len(body) < n:
        c = _rand(3)
        if c not in ('TAA', 'TAG', 'TGA'):
            body.append(c)
    return 'ATG' + ''.join(body) + 'TAA'


def _fa(path, g):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(''.join(f'>{n}\n{s}\n' for n, s in g.items()), newline='\n')   # LF on every platform, as the .fai rows assume


def _fastq(path, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, 'wt') as fh:
        for name, seq in records:
            fh.write(f'@{name}\n{seq}\n+\n{"I" * len(seq)}\n')


@pytest.fixture(scope='module')
def control(tmp_path_factory):
    root = tmp_path_factory.mktemp('stages') / 'project'
    genes = [_orf(240) for _ in range(5)]
    spacers = [_rand(900) for _ in range(6)]
    v1 = {'ctg1': ''.join(s + g for s, g in zip(spacers, genes)) + spacers[-1], 'ctg2': _rand(6000)}
    starts, pos = [], 0
    for s, g in zip(spacers, genes):
        pos += len(s); starts.append((pos + 1, pos + len(g))); pos += len(g)
    v2 = dict(v1)
    s = list(v1['ctg1'])
    s[starts[1][0] + 30] = ''                                           # polishing removes a base inside gene 1
    s[200] = COMP[s[200]]
    v2['ctg1'] = ''.join(s)
    t = list(v1['ctg2']); t[3000] = COMP[t[3000]]; v2['ctg2'] = ''.join(t)
    _fa(root / 'assembly' / 'v1.fasta', v1)
    _fa(root / 'assembly' / 'v2.fasta', v2)
    def fai(g):                                                          # samtools faidx rows of _fa's layout
        rows, off = [], 0
        for n, x in g.items():
            off += len(n) + 2
            rows.append(f'{n}\t{len(x)}\t{off}\t{len(x)}\t{len(x) + 1}\n'); off += len(x) + 1
        return ''.join(rows)
    (root / 'assembly' / 'v1.fasta.fai').write_text(fai(v1))
    (root / 'assembly' / 'v2.fasta.fai').write_text(fai(v1))                # stale: made before polishing
    # raw reads: a consistent pair and an inconsistent pair
    reads = []
    for i in range(3000):
        c = RNG.choice(['ctg1', 'ctg2']); st = RNG.randrange(0, len(v2[c]) - 150)
        reads.append((f'SRR1.{i}', v2[c][st:st + 150], c, st))
    _fastq(root / 'raw' / 'sample_R1.fastq.gz', [(n, x) for n, x, _, _ in reads])
    _fastq(root / 'raw' / 'sample_R2.fastq.gz', [(n, ''.join(COMP[b] for b in reversed(x))) for n, x, _, _ in reads])
    _fastq(root / 'raw' / 'other_R1.fastq.gz', [(f'SRR2.{i}', _rand(100)) for i in range(500)])
    _fastq(root / 'raw' / 'other_R2.fastq.gz', [(f'SRR2.{i}', _rand(100)) for i in range(480)])
    (root / 'raw' / 'sample_R1_fastqc.html').write_text(
        '<table><tr><td>Filename</td><td>sample_R1.fastq.gz</td></tr><tr><td>Total Sequences</td><td>3000</td></tr></table>')
    (root / 'raw' / 'other_R1_fastqc.html').write_text(
        '<table><tr><td>Filename</td><td>other_R1.fastq.gz</td></tr><tr><td>Total Sequences</td><td>777</td></tr></table>')
    # alignment to v1 with the command that made it
    lines = ['@HD\tVN:1.6\tSO:unsorted'] + [f'@SQ\tSN:{n}\tLN:{len(x)}' for n, x in v1.items()]
    lines.append('@PG\tID:bwa\tPN:bwa\tCL:bwa mem assembly/v1.fasta raw/sample_R1.fastq.gz raw/sample_R2.fastq.gz')
    for n, x, c, st in reads:
        lines.append(f'{n}\t0\t{c}\t{st + 1}\t60\t150M\t*\t0\t0\t{x}\t*')
    (root / 'align').mkdir()
    (root / 'align' / 'sample_to_v1.sam').write_text('\n'.join(lines) + '\n')
    # variant calls whose REF alleles come from v2 although the record says v1 and the alignment is on v1
    vcf = ['##fileformat=VCFv4.2',
           '##bcftools_mpileupCommand=mpileup -f assembly/v1.fasta align/sample_to_v1.sam',
           ] + [f'##contig=<ID={n},length={len(x)}>' for n, x in v2.items()] + ['#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO']
    for c in v2:
        for p in sorted(RNG.sample(range(1, len(v2[c])), 30)):
            vcf.append(f'{c}\t{p}\t.\t{v2[c][p - 1]}\t{"A" if v2[c][p - 1] != "A" else "C"}\t50\tPASS\t.')
    (root / 'variants').mkdir()
    (root / 'variants' / 'calls.vcf').write_text('\n'.join(vcf) + '\n')
    (root / 'variants' / 'empty.vcf').write_text('')
    # annotation on v2, declared by a script and by a Snakemake record
    v2starts = [(a, b) if a < starts[1][0] + 30 else (a - 1, b - 1) for a, b in starts]
    v2starts[1] = (starts[1][0], starts[1][1] - 1)
    gff = ['##gff-version 3'] + [f'##sequence-region {n} 1 {len(x)}' for n, x in v2.items()]
    for i, (a, b) in enumerate(v2starts):
        gff.append(f'ctg1\t.\tCDS\t{a}\t{b}\t.\t+\t0\tID=cds{i};protein_id=p{i}')
    (root / 'annotation').mkdir()
    (root / 'annotation' / 'genes_v2.gff3').write_text('\n'.join(gff) + '\n')
    (root / 'workflow').mkdir()
    (root / 'workflow' / 'run.sh').write_text(
        '#!/bin/bash\nset -e\n'
        'liftoff -g ref.gff -o annotation/genes_v2.gff3 assembly/v2.fasta ref.fa\n'
        'cp assembly/v2.fasta release/final.fasta\n')
    (root / 'release').mkdir()
    _fa(root / 'release' / 'final.fasta', {**v2, 'ctg2': v2['ctg2'][:-10]})   # edited after copying
    meta = root / '.snakemake' / 'metadata'
    meta.mkdir(parents=True)
    key = base64.urlsafe_b64encode(b'annotation/genes_v2.gff3').decode()
    (meta / key).write_text(json.dumps({'input': ['assembly/v2.fasta'], 'shellcmd': 'liftoff ...', 'rule': 'lift'}))
    # a coverage table naming contigs with their v2 lengths
    (root / 'qc').mkdir()
    (root / 'qc' / 'idxstats.txt').write_text(''.join(f'{n}\t{len(x)}\t100\t0\n' for n, x in v2.items()) + '*\t0\t0\t0\n')
    # an alignment between the versions (query v1, target v2)
    (root / 'align' / 'v1_to_v2.paf').write_text(''.join(
        f'{n}\t{len(v1[n])}\t0\t{len(v1[n])}\t+\t{n}\t{len(v2[n])}\t0\t{len(v2[n])}\t{len(v2[n]) - 2}\t{len(v2[n])}\t60\n' for n in v1))
    # a checksum list with one wrong entry
    good = hashlib.md5((root / 'assembly' / 'v1.fasta').read_bytes()).hexdigest()
    (root / 'MD5SUMS.txt').write_text(f'{good}  assembly/v1.fasta\n{"0" * 32}  assembly/v2.fasta\n')
    out = root.parent / 'audit'
    r = run_project(root, out, quiet=True)
    return root, out, r


def test_stages_are_recognised(control):
    root, out, r = control
    kinds = {a['relpath']: a['kind'] for a in r['scan']['artefacts']}
    assert kinds['raw/sample_R1.fastq.gz'] == 'fastq'
    assert kinds['raw/sample_R1_fastqc.html'] == 'fastqc'
    assert kinds['assembly/v1.fasta.fai'] == 'fai'
    assert kinds['workflow/run.sh'] == 'workflow_script'
    assert kinds['qc/idxstats.txt'] == 'contig_table'
    assert any(k == 'snakemake_record' for k in kinds.values())
    stages = {a['relpath']: a['stage'] for a in r['scan']['artefacts']}
    assert stages['raw/sample_R1.fastq.gz'] == 'raw_reads' and stages['assembly/v1.fasta.fai'] == 'index'
    tsv = (out / 'inventory.tsv').read_text()
    assert 'raw/sample_R2.fastq.gz' in tsv and 'workflow/run.sh' in tsv


def test_integrity_and_checksums(control):
    root, out, r = control
    codes = {(i['file'], i['code']) for i in r['control']['integrity']}
    assert ('variants/empty.vcf', 'EMPTY_FILE') in codes
    assert ('assembly/v2.fasta', 'CHECKSUM_MISMATCH') in codes


def test_stale_reference_index(control):
    root, out, r = control
    idx = {x['index']: x for x in r['control']['reference_indexes']}
    assert idx['assembly/v1.fasta.fai']['status'] == 'current'
    assert idx['assembly/v2.fasta.fai']['status'] == 'stale'
    assert r['verdict']['status'] == 'fail'


def test_raw_reads_pairs_qc_and_alignment_sources(control):
    root, out, r = control
    rd = r['control']['reads']
    pairs = {p['pair']: p['status'] for p in rd['pairs']}
    assert pairs['raw/sample.fastq.gz'] == 'consistent'
    assert pairs['raw/other.fastq.gz'] == 'inconsistent'
    qc = {q['report']: q['status'] for q in rd['qc_reports']}
    assert qc['raw/sample_R1_fastqc.html'] == 'matches'
    assert qc['raw/other_R1_fastqc.html'] != 'matches'
    src = {s['alignment']: s for s in rd['alignment_sources']}
    sam = src['align/sample_to_v1.sam']
    assert sam['status'] == 'reads_in_project'
    assert {x['reads'] for x in sam['sources']} >= {'raw/sample_R1.fastq.gz'}


def test_declared_versus_observed(control):
    root, out, r = control
    claims = {c['artefact']: c for c in r['control']['claims']}
    assert claims['annotation/genes_v2.gff3']['verdict'] == 'confirmed'
    v = {x['id'] for x in r['graph']['versions'] if 'assembly/v1.fasta' in x['files']}
    assert claims['variants/calls.vcf']['declared'] == sorted(v)
    assert claims['variants/calls.vcf']['verdict'] == 'contradicted'
    assert claims['align/sample_to_v1.sam']['verdict'] == 'confirmed'
    copies = {c['copy']: c['status'] for c in r['control']['copies']}
    assert copies['release/final.fasta'] == 'differs'


def test_chain_break_between_variants_and_alignment(control):
    root, out, r = control
    breaks = r['control']['joint']['breaks']
    assert any(set(b['files']) == {'variants/calls.vcf', 'align/sample_to_v1.sam'} for b in breaks)
    assert all(b['probability_different'] > 0.5 for b in breaks)
    assert all(b['level'] == ('break' if b['probability_different'] > 0.95 else 'possible_break') for b in breaks)


def test_two_sided_alignment_and_tables(control):
    root, out, r = control
    att = {a['relpath']: a['attribution'] for a in r['attributions']}
    vid = {f: v['id'] for v in r['graph']['versions'] for f in v['files']}
    assert att['align/v1_to_v2.paf#target']['best'] == vid['assembly/v2.fasta']
    assert att['align/v1_to_v2.paf#query']['best'] == vid['assembly/v1.fasta']
    assert att['qc/idxstats.txt']['best'] == vid['assembly/v2.fasta']


def test_stage_matrix_marks_stale_stages(control):
    root, out, r = control
    st = r['control']['stages']
    vid = {f: v['id'] for v in r['graph']['versions'] for f in v['files']}
    assert 'annotation' in st['matrix'][vid['assembly/v2.fasta']]
    html = (out / 'report.html').read_text()
    assert 'Integrity' in html and 'Declared' in html


def _pac(path, seqs):
    """A BWA .pac/.ann pair for the given contigs (2 bits per base, as bwa writes it)."""
    names = list(seqs)
    total = ''.join(seqs[n] for n in names)
    buf = bytearray((len(total) + 3) // 4)
    for i, b in enumerate(total):
        buf[i >> 2] |= 'ACGT'.index(b) << ((~i & 3) << 1)
    path.with_suffix(path.suffix + '.pac').write_bytes(bytes(buf))
    lines, off = [f'{len(total)} {len(names)} 11'], 0
    for i, n in enumerate(names):
        lines += [f'{i} {n} (null)', f'{off} {len(seqs[n])} 0']
        off += len(seqs[n])
    path.with_suffix(path.suffix + '.ann').write_text('\n'.join(lines) + '\n')


def test_index_content_is_checked_beyond_names_and_lengths(tmp_path):
    root = tmp_path / 'p'
    v1 = {'c1': _rand(5000), 'c2': _rand(3000)}
    s = list(v1['c1']); s[1000] = COMP[s[1000]]; s[2000] = COMP[s[2000]]
    v2 = {'c1': ''.join(s), 'c2': v1['c2']}                 # substitutions only: same names and lengths
    _fa(root / 'asm' / 'v1.fa', v1)
    _fa(root / 'asm' / 'v2.fa', v2)
    _pac(root / 'asm' / 'v2.fa', v1)                        # BWA index built before polishing
    _pac(root / 'asm' / 'v1.fa', v1)
    (root / 'asm' / 'v2.fa.fai').write_text(''.join(f'{n}\t{len(x)}\t{3 + 6 * i}\t{len(x)}\t{len(x) + 1}\n' for i, (n, x) in enumerate(v2.items())))
    r = run_project(root, tmp_path / 'o', quiet=True)
    rows = {x['index']: x for x in r['control']['reference_indexes']}
    assert rows['asm/v2.fa.ann']['status'] == 'stale' and rows['asm/v2.fa.ann']['checked'] == 'sequence_at_differing_sites'
    assert rows['asm/v1.fa.ann']['status'] == 'current'
    assert rows['asm/v2.fa.fai']['status'] == 'stale' and rows['asm/v2.fa.fai']['checked'] == 'layout'


def _mmi_part(seqs, b=2):
    import struct
    out = b'MMI\x02' + struct.pack('<5I', 10, 15, b, len(seqs), 0)
    for n, s in seqs.items():
        out += bytes([len(n)]) + n.encode() + struct.pack('<I', len(s))
    for i in range(1 << b):                                  # buckets: n positions, then a hash of size pairs
        out += struct.pack('<I', i) + b'\0' * 8 * i + struct.pack('<I', 1) + b'\0' * 16
    total = ''.join(seqs.values())
    words = [0] * ((len(total) + 7) // 8)
    for i, ch in enumerate(total):
        words[i >> 3] |= 'ACGTN'.index(ch) << ((i & 7) << 2)
    return out + struct.pack(f'<{len(words)}I', *words)


def test_minimap2_index_bases_are_read_from_every_part(tmp_path):
    from assemblytrace.inventory import _mmi_bases
    p1 = {'c1': _rand(1000), 'c2': _rand(37)}
    p2 = {'c3': _rand(501)}
    one, two = tmp_path / 'one.mmi', tmp_path / 'two.mmi'
    one.write_bytes(_mmi_part({**p1, **p2}))
    two.write_bytes(_mmi_part(p1) + _mmi_part(p2))
    sites = [('c1', 1), ('c1', 1000), ('c2', 37), ('c3', 1), ('c3', 250), ('c3', 501)]
    want = {(c, p): {**p1, **p2}[c][p - 1] for c, p in sites}
    assert _mmi_bases(one, sites) == want
    assert _mmi_bases(two, sites) == want
