"""Rotated, reversed and inverted contigs; contig pairing by content; protein, VCF and confidence rules."""
import random
from pathlib import Path

import pytest

from assemblytrace.cli import _pair_from_files
from assemblytrace.core import load
from assemblytrace.lift import lift_file, lift_pair
from assemblytrace.segments import frame_sequence
from assemblytrace.sparsediff import diff_sequences, rc

CODONS = [a + b + c for a in 'ACGT' for b in 'ACGT' for c in 'ACGT' if a + b + c not in ('TAA', 'TAG', 'TGA')]


def _seq(r, n):
    return ''.join(r.choice('ACGT') for _ in range(n))


def _fa(path, seqs):
    path.write_text(''.join(f'>{n}\n{s}\n' for n, s in seqs.items()))


def _apply(a, events):
    s = list(a)
    for e in sorted(events, key=lambda e: e['ref_pos'] + (0.5 if not e['ref'] else 0), reverse=True):
        if e['ref']:
            i = e['ref_pos'] - 1
            assert ''.join(s[i:i + len(e['ref'])]) == e['ref']
            s[i:i + len(e['ref'])] = list(e['alt'])
        else:
            s[e['ref_pos']:e['ref_pos']] = list(e['alt'])
    return ''.join(s)


def _edit(r, a, n):
    s = list(a)
    for p in sorted(r.sample(range(1000, len(a) - 1000), n), reverse=True):
        k = r.random()
        if k < 0.6:
            s[p] = 'A' if s[p] != 'A' else 'C'
        elif k < 0.8:
            s.insert(p, 'G')
        else:
            del s[p]
    return ''.join(s)


def _lift_one(tmp_path, a, b, feats):
    _fa(tmp_path / 'a.fa', {'chr': a}); _fa(tmp_path / 'b.fa', {'chr': b})
    pair, _, _ = _pair_from_files(tmp_path / 'a.fa', tmp_path / 'b.fa', with_kmers=False)
    (tmp_path / 's.gff3').write_text('##gff-version 3\n' + ''.join(
        f'chr\tt\tregion\t{s}\t{e}\t.\t{st}\t.\tID=f{i}\n' for i, (s, e, st) in enumerate(feats)))
    lift_pair('gff', tmp_path / 's.gff3', tmp_path / 'd.gff3', pair, load(tmp_path / 'b.fa'))
    out = {}
    for line in (tmp_path / 'd.gff3').read_text().splitlines():
        if line.startswith('#'):
            continue
        f = line.split('\t')
        out[f[8].split(';')[0][3:]] = (int(f[3]), int(f[4]), f[6], f[8])
    return pair, out


@pytest.mark.parametrize('reverse,rotate', [(False, 0.4), (True, 0.0), (True, 0.7)])
def test_rotated_or_reversed_contig_is_oriented_and_lifted_onto_the_same_bases(tmp_path, reverse, rotate):
    r = random.Random(3)
    a = _seq(r, 120_000)
    b = _edit(r, a, 30)
    if reverse:
        b = rc(b)
    off = int(len(b) * rotate)
    b = b[off:] + b[:off]
    feats = [(s, s + r.randint(100, 3000), '+') for s in sorted(r.sample(range(1, 110_000), 40))]
    pair, out = _lift_one(tmp_path, a, b, feats)
    blocks = pair['frames']['chr']['blocks']
    assert {bl[3] for bl in blocks} == {'-' if reverse else '+'}
    assert not pair['unresolved'] and len(pair['events']) <= 30
    assert _apply(frame_sequence(blocks, {'chr': a}), pair['events']) == b
    placed = 0
    for i, (s, e, _) in enumerate(feats):
        if f'f{i}' not in out:
            continue
        s2, e2, st, attrs = out[f'f{i}']
        if 'at_lift=exact' in attrs:
            want = a[s - 1:e]
            assert b[s2 - 1:e2] == (rc(want) if reverse else want)
            assert st == ('-' if reverse else '+')
            placed += 1
    assert placed >= 20


def test_inversion_is_one_exact_event_and_features_inside_are_mirrored(tmp_path):
    r = random.Random(4)
    a = _seq(r, 80_000)
    s0 = 30_000
    b = a[:s0] + rc(a[s0:s0 + 15_000]) + a[s0 + 15_000:]
    feats = [(s0 + 2000, s0 + 3000, '+'), (s0 + 100, s0 + 14_000, '-'), (s0 - 50, s0 + 50, '+'), (60_000, 61_000, '+')]
    pair, out = _lift_one(tmp_path, a, b, feats)
    assert not pair['unresolved'] and len(pair['events']) == 1 and pair['events'][0].get('inversion')
    assert _apply(a, pair['events']) == b
    for i in (0, 1):
        s, e, st = feats[i]
        s2, e2, st2, attrs = out[f'f{i}']
        assert 'at_lift=inverted' in attrs and st2 != st
        assert b[s2 - 1:e2] == rc(a[s - 1:e])
    assert 'f2' not in out                      # across a breakpoint: no single place
    assert out['f3'][:2] == (60_000, 61_000)


def test_remainder_without_anchor_before_the_shared_suffix_is_a_replacement():
    r = random.Random(5)
    a = _seq(r, 60_000); x = _seq(r, 30_000); y = _seq(r, 31_000)
    d = diff_sequences(a + x + a[:20_000], a + y + a[:20_000])
    assert d['unresolved'] is None and d['events'][-1].get('stretch')


def test_contigs_paired_by_name_are_repaired_by_content(tmp_path):
    r = random.Random(6)
    c1, c2 = _seq(r, 40_000), _seq(r, 40_000)
    _fa(tmp_path / 'a.fa', {'contig_1': c1, 'contig_2': c2})
    _fa(tmp_path / 'b.fa', {'contig_1': _edit(r, c2, 5), 'contig_2': _edit(r, c1, 5)})
    pair, _, _ = _pair_from_files(tmp_path / 'a.fa', tmp_path / 'b.fa', with_kmers=False)
    assert pair['crosswalk'] == {'contig_1': 'contig_2', 'contig_2': 'contig_1'}
    assert not pair['unresolved'] and len(pair['events']) <= 10


def _genes_genome(r, n_genes, gtg_every=3):
    seq, genes = _seq(r, 300), []
    for g in range(n_genes):
        start = 'GTG' if g % gtg_every == 0 else 'ATG'
        cds = start + ''.join(r.choice(CODONS) for _ in range(120)) + 'TAA'
        genes.append((len(seq) + 1, len(seq) + len(cds)))
        seq += cds + _seq(r, 150)
    return seq, genes


def _translate11(nt):
    from assemblytrace.annotation import _translate
    p = _translate(nt)
    return 'M' + p[1:]


def test_proteins_with_generic_identifiers_are_read_against_the_gff_that_reproduces_them(tmp_path):
    """Prokka-style ids repeat across runs; an indel shifts the second version's genes; GTG starts read as M."""
    from assemblytrace.project import run_project
    r = random.Random(7)
    v1, genes = _genes_genome(r, 80)
    p = genes[3][0] - 50                                   # one base inserted before gene 4: later genes shift
    q = genes[5][0] + 29                                   # and codon 10 of gene 6 changes
    v2 = v1[:p] + 'A' + v1[p:q] + {'A': 'C', 'C': 'G', 'G': 'C', 'T': 'G'}[v1[q]] + v1[q + 1:]
    (tmp_path / 'assembly').mkdir(); (tmp_path / 'files').mkdir()
    _fa(tmp_path / 'assembly' / 'v1.fasta', {'chr': v1}); _fa(tmp_path / 'assembly' / 'v2.fasta', {'chr': v2})
    for tag, seq, shift in (('a', v1, 0), ('b', v2, 1)):
        gff, faa = ['##gff-version 3'], []
        for i, (s, e) in enumerate(genes):
            d = shift if s > p else 0
            gff.append(f'chr\tProkka\tCDS\t{s + d}\t{e + d}\t.\t+\t0\tID=LOCUS_{i:05d}')
            faa.append(f'>LOCUS_{i:05d} hypothetical protein\n{_translate11(seq[s + d - 1:e + d])}')
        (tmp_path / 'files' / f'{tag}.gff').write_text('\n'.join(gff) + '\n')
        (tmp_path / 'files' / f'{tag}.faa').write_text('\n'.join(faa) + '\n')
    res = run_project(tmp_path, tmp_path / 'audit', quiet=True)
    vid = {f: v['id'] for v in res['graph']['versions'] for f in v['files']}
    att = {x['relpath']: x for x in res['attributions']}
    assert att['files/a.faa']['attribution']['best'] == vid['assembly/v1.fasta']
    assert att['files/b.faa']['attribution']['best'] == vid['assembly/v2.fasta']
    assert att['files/b.faa']['detail']['protein']['gff'] == 'files/b.gff'
    assert att['files/b.faa']['attribution']['status'] in ('decisive', 'very_strong', 'strong')


def test_proteins_identical_in_both_versions_do_not_choose_between_them(tmp_path):
    """Only an intergenic change: every protein is the same in both versions, whatever GFF numbers them."""
    from assemblytrace.project import run_project
    r = random.Random(11)
    v1, genes = _genes_genome(r, 20)
    p = genes[3][0] - 50
    v2 = v1[:p] + 'A' + v1[p:]
    (tmp_path / 'assembly').mkdir(); (tmp_path / 'files').mkdir()
    _fa(tmp_path / 'assembly' / 'v1.fasta', {'chr': v1}); _fa(tmp_path / 'assembly' / 'v2.fasta', {'chr': v2})
    gff, faa = ['##gff-version 3'], []
    for i, (s, e) in enumerate(genes):
        gff.append(f'chr\tProkka\tCDS\t{s}\t{e}\t.\t+\t0\tID=LOCUS_{i:05d}')
        faa.append(f'>LOCUS_{i:05d}\n{_translate11(v1[s - 1:e])}')
    (tmp_path / 'files' / 'a.gff').write_text('\n'.join(gff) + '\n')
    (tmp_path / 'files' / 'p.faa').write_text('\n'.join(faa) + '\n')
    res = run_project(tmp_path, tmp_path / 'audit', quiet=True)
    a = next(x for x in res['attributions'] if x['relpath'] == 'files/p.faa')['attribution']
    assert a['status'] in ('no_evidence', 'undecided')


def test_statistics_alone_are_never_confident(tmp_path):
    from assemblytrace.project import run_project
    r = random.Random(8)
    a = _seq(r, 50_000); b = _edit(r, a, 20)
    (tmp_path / 'assembly').mkdir(); (tmp_path / 'qc').mkdir()
    _fa(tmp_path / 'assembly' / 'a.fasta', {'chr': a}); _fa(tmp_path / 'assembly' / 'b.fasta', {'chr': b})
    (tmp_path / 'qc' / 'report.tsv').write_text(f'Assembly\tx\n# contigs (>= 0 bp)\t1\nTotal length (>= 0 bp)\t{len(b)}\n'
                                                f'# contigs\t1\nN50\t{len(b)}\n')
    res = run_project(tmp_path, tmp_path / 'audit', quiet=True)
    q = next(x for x in res['attributions'] if x['relpath'] == 'qc/report.tsv')['attribution']
    if len(a) != len(b):
        assert q['status'] == 'substantial' and q['basis'] == 'layout_only' and q['capped_from']


def test_vcf_records_at_changed_sites_are_read_wherever_they_are_in_the_file(tmp_path):
    from assemblytrace.project import run_project
    r = random.Random(9)
    a = _seq(r, 200_000)
    b = a[:150_000] + ('A' if a[150_000] != 'A' else 'C') + a[150_001:]
    (tmp_path / 'assembly').mkdir(); (tmp_path / 'files').mkdir()
    _fa(tmp_path / 'assembly' / 'a.fasta', {'chr': a}); _fa(tmp_path / 'assembly' / 'b.fasta', {'chr': b})
    rows = [f'chr\t{p}\t.\t{b[p - 1]}\t{"G" if b[p - 1] != "G" else "T"}\t50\tPASS\t.' for p in range(1, 120_001, 2)]
    rows.append(f'chr\t150001\t.\t{b[150_000]}\tT\t50\tPASS\t.')
    (tmp_path / 'files' / 'calls.vcf').write_text('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                                                   + '\n'.join(rows) + '\n')
    res = run_project(tmp_path, tmp_path / 'audit', quiet=True)
    vid = {f: v['id'] for v in res['graph']['versions'] for f in v['files']}
    x = next(x for x in res['attributions'] if x['relpath'] == 'files/calls.vcf')
    assert x['detail']['vcf']['records_at_change_sites'] == 1
    assert x['attribution']['best'] == vid['assembly/b.fasta']


def test_lifted_cds_with_a_frameshift_is_marked_broken(tmp_path):
    r = random.Random(10)
    a, genes = _genes_genome(r, 6)
    s, e = genes[2]
    b = a[:s + 30] + 'T' + a[s + 30:]
    _fa(tmp_path / 'a.fa', {'chr': a}); _fa(tmp_path / 'b.fa', {'chr': b})
    pair, _, _ = _pair_from_files(tmp_path / 'a.fa', tmp_path / 'b.fa', with_kmers=False)
    (tmp_path / 's.gff3').write_text('##gff-version 3\n' + ''.join(
        f'chr\tt\tCDS\t{x}\t{y}\t.\t+\t0\tID=c{i}\n' for i, (x, y) in enumerate(genes)))
    lift_file('gff', tmp_path / 's.gff3', tmp_path / 'd.gff3', pair['events'], dict(pair['crosswalk']), load(tmp_path / 'b.fa'))
    text = Path(tmp_path / 'd.gff3').read_text()
    line = next(l for l in text.splitlines() if 'ID=c2' in l)
    assert 'at_lift=changed_inside' in line and 'at_orf=broken' in line
    assert 'at_orf' not in next(l for l in text.splitlines() if 'ID=c0' in l)


def test_events_cost_no_more_than_the_true_edits_in_repeat_rich_genomes():
    """Synthetic genomes with tandem arrays and dispersed repeats (validation/synthetic_suite.py): without the
    re-alignment of costly clusters the walk described homopolymer edits inside arrays as moved units."""
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'validation'))
    import synthetic_suite as S
    for case, seed in (('low_gc_homopolymers', 2), ('low_gc_homopolymers', 7), ('high_gc', 2)):
        c = S.build_case(case, seed, 4.0)
        a, b = c['A']['chr'], c['B']['chr']
        d = diff_sequences(a, b)
        assert _apply(a, d['events']) == b
        assert sum(max(len(e['ref']), len(e['alt'])) for e in d['events']) <= c['truth']['chr']['true_cost']
