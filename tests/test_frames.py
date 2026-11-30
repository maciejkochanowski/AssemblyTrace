"""Frames: merged, split and moved contigs are diffed and lifted through blocks of unique anchors."""
import random
import sys
from pathlib import Path

from assemblytrace.cli import _pair_from_files
from assemblytrace.core import load
from assemblytrace.curation import write_curation
from assemblytrace.lift import Lifter, lift_pair, transition
from assemblytrace.segments import Frames, blocks_from_transform, frame_seq, frame_sequence
from assemblytrace.sparsediff import orient, rc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'validation'))
import synthetic_suite  # noqa: E402


def _seq(r, n):
    return ''.join(r.choice('ACGT') for _ in range(n))


def _fa(path, seqs):
    path.write_text(''.join(f'>{n}\n{s}\n' for n, s in seqs.items()))


def _apply(frame, events):
    s = list(frame)
    for e in sorted(events, key=lambda e: e['ref_pos'] + (0.5 if not e['ref'] else 0), reverse=True):
        i = e['ref_pos'] - 1
        if e['ref']:
            assert ''.join(s[i:i + len(e['ref'])]) == e['ref']
            s[i:i + len(e['ref'])] = list(e['alt'])
        else:
            s[e['ref_pos']:e['ref_pos']] = list(e['alt'])
    return ''.join(s)


def _rebuilds(pair, A, B):
    seqs = {fid: frame_seq(fr, A) for fid, fr in pair['frames'].items()}
    target = {fid: fr['contig_b'] for fid, fr in pair['frames'].items()}
    for fid, seq in seqs.items():
        assert _apply(seq, [e for e in pair['events'] if e['contig'] == fid]) == B[target[fid]]


def test_blocks_of_a_transform_give_the_oriented_contig():
    r = random.Random(1)
    a = _seq(r, 1000)
    for t in ({'strand': '+', 'offset': 377, 'length': 1000}, {'strand': '-', 'offset': 0, 'length': 1000},
              {'strand': '-', 'offset': 612, 'length': 1000}):
        bl = blocks_from_transform('c', t)
        assert frame_sequence(bl, {'c': a}) == orient(a, t)
        f = Frames({'c': {'contig_b': 'c', 'blocks': bl}})
        for p in (1, 2, 377, 378, 612, 999, 1000):
            fid, x, y, flip = f.into('c', p, p)
            assert frame_sequence(bl, {'c': a})[x - 1] == (a[p - 1] if not flip else rc(a[p - 1]))
            assert f.outof(fid, x, y)[1] == p


def test_merged_contigs_one_reversed_are_one_frame_lifted_both_ways(tmp_path):
    r = random.Random(2)
    c1, c2 = _seq(r, 30_000), _seq(r, 20_000)
    scaffold = c1[:15_000] + 'A' + c1[15_000:] + 'N' * 100 + rc(c2)
    A, B = {'c1': c1, 'c2': c2}, {'scaffold_1': scaffold}
    _fa(tmp_path / 'a.fa', A); _fa(tmp_path / 'b.fa', B)
    pair, _, _ = _pair_from_files(tmp_path / 'a.fa', tmp_path / 'b.fa', with_kmers=False)
    assert not pair['unmatched_a'] and not pair['unmatched_b'] and not pair['unresolved']
    (fid, fr), = pair['frames'].items()
    assert fr['contig_b'] == 'scaffold_1' and [b[0] for b in fr['blocks']] == ['c1', 'c2']
    assert fr['blocks'][1][3] == '-'
    _rebuilds(pair, A, B)
    assert len(pair['events']) == 2                     # the inserted base and the gap
    feats = [('c1', 100, 900, '+'), ('c1', 20_000, 21_000, '-'), ('c2', 500, 1500, '+'), ('c1', 29_950, 30_000, '+')]
    (tmp_path / 's.gff3').write_text('##gff-version 3\n##sequence-region c1 1 30000\n##sequence-region c2 1 20000\n' + ''.join(
        f'{c}\tt\tregion\t{s}\t{e}\t.\t{st}\t.\tID=f{i}\n' for i, (c, s, e, st) in enumerate(feats)))
    stats, unmapped = lift_pair('gff', tmp_path / 's.gff3', tmp_path / 'd.gff3', pair, load(tmp_path / 'b.fa'))
    assert not unmapped
    text = (tmp_path / 'd.gff3').read_text()
    assert text.count('##sequence-region scaffold_1') == 1
    for line in text.splitlines():
        if line.startswith('#'):
            continue
        f = line.split('\t')
        c, s, e, st = feats[int(f[8].split(';')[0][4:])]
        src = A[c][s - 1:e]
        assert f[0] == 'scaffold_1'
        assert scaffold[int(f[3]) - 1:int(f[4])] == (src if f[6] == st else rc(src))
        assert f[6] == (st if c == 'c1' else {'+': '-', '-': '+'}[st])
    # back from the scaffold to the contigs
    events, names, pre, post = transition(pair, pair['b'], pair['a'])
    back = Lifter(events, names, pair['unmatched_b'], pre=pre, post=post)
    s2 = scaffold.find(rc(c2[499:1500])) + 1
    sp = back.span('scaffold_1', s2, s2 + 1000)
    assert sp['contig'] == 'c2' and (sp['start'], sp['end']) == (500, 1500) and sp['flip']
    assert back.span('scaffold_1', 29_990, 30_200) is None          # across the join


def test_split_contig_halves_go_to_their_contigs_and_a_gene_across_the_break_is_unmapped(tmp_path):
    r = random.Random(3)
    a = _seq(r, 60_000)
    A, B = {'chr': a}, {'chr_1': a[:25_000], 'chr_2': rc(a[25_000:])}
    _fa(tmp_path / 'a.fa', A); _fa(tmp_path / 'b.fa', B)
    pair, _, _ = _pair_from_files(tmp_path / 'a.fa', tmp_path / 'b.fa', with_kmers=False)
    assert {fr['contig_b'] for fr in pair['frames'].values()} == {'chr_1', 'chr_2'}
    assert not pair['events'] and not pair['unmatched_a']
    _rebuilds(pair, A, B)
    (tmp_path / 's.gff3').write_text('##gff-version 3\n' +
                                     'chr\tt\tCDS\t1000\t1300\t.\t+\t0\tID=a\n'
                                     'chr\tt\tCDS\t40000\t40300\t.\t+\t0\tID=b\n'
                                     'chr\tt\tCDS\t24900\t25100\t.\t+\t0\tID=c\n'
                                     'chr\tt\tCDS\t24000\t24500\t.\t+\t0\tID=d;Parent=g\n'
                                     'chr\tt\tCDS\t25500\t26000\t.\t+\t0\tID=e;Parent=g\n')
    stats, unmapped = lift_pair('gff', tmp_path / 's.gff3', tmp_path / 'd.gff3', pair, load(tmp_path / 'b.fa'))
    got = {l.split('\t')[8].split(';')[0][3:]: l.split('\t') for l in (tmp_path / 'd.gff3').read_text().splitlines()
           if not l.startswith('#')}
    assert got['a'][0] == 'chr_1' and got['a'][3:5] == ['1000', '1300']
    assert got['b'][0] == 'chr_2' and got['b'][6] == '-'
    assert B['chr_2'][int(got['b'][3]) - 1:int(got['b'][4])] == rc(a[39_999:40_300])
    assert 'c' not in got                               # across the break
    assert 'd' not in got and 'e' not in got            # one CDS whose segments the break separates


def test_draft_to_closed_repeat_never_decides_a_block(tmp_path):
    case = synthetic_suite.build_case('draft_to_closed', 5, 0.5)
    _fa(tmp_path / 'a.fa', case['A']); _fa(tmp_path / 'b.fa', case['B'])
    pair, _, _ = _pair_from_files(tmp_path / 'a.fa', tmp_path / 'b.fa', with_kmers=False)
    assert pair['unmatched_a'] == ['NODE_rep'] and not pair['unresolved']
    (fid, fr), = pair['frames'].items()
    assert {b[0] for b in fr['blocks']} == set(case['A']) - {'NODE_rep'}
    for b in fr['blocks']:
        assert b[3] == case['truth'][b[0]]['strand'] and (b[1], b[2]) == (1, len(case['A'][b[0]]))
    _rebuilds(pair, case['A'], case['B'])


def test_curation_tracks_of_a_merge_are_on_each_versions_contigs(tmp_path):
    r = random.Random(4)
    c1, c2 = _seq(r, 20_000), _seq(r, 20_000)
    A, B = {'c1': c1, 'c2': c2}, {'s': c1[:5000] + 'T' + c1[5001:] + 'N' * 50 + c2}
    _fa(tmp_path / 'a.fa', A); _fa(tmp_path / 'b.fa', B)
    pair, _, _ = _pair_from_files(tmp_path / 'a.fa', tmp_path / 'b.fa', with_kmers=False)
    events, _, pre, post = transition(pair, pair['a'], pair['b'])
    paths = write_curation(tmp_path / 'cur', 'x.', events, A, a_path=tmp_path / 'a.fa', pre=pre, post=post)
    vcf, abed, bbed = [p.read_text() for p in paths]
    assert '##AssemblyTrace_frame=<ID=' in vcf and 'Blocks="c1:1-20000:+,c2:1-20000:+"' in vcf
    rows = [l.split('\t') for l in abed.splitlines()[1:]]
    assert {r_[0] for r_ in rows} <= {'c1', 'c2'}
    if c1[5000] != 'T':
        assert ['c1', '5000', '5001'] == rows[0][:3]


def test_project_with_a_draft_and_its_closed_genome(tmp_path):
    """Scan of a project holding a fragmented draft and the closed genome built from it: the pair is one frame,
    files are attributed to the version they were made from and the curation tracks are written."""
    from assemblytrace.project import run_project
    case = synthetic_suite.build_case('draft_to_closed', 7, 0.5)
    root = tmp_path / 'proj'; (root / 'assembly').mkdir(parents=True); (root / 'files').mkdir()
    _fa(root / 'assembly' / 'draft.fasta', case['A'])
    _fa(root / 'assembly' / 'closed.fasta', case['B'])
    import os
    os.utime(root / 'assembly' / 'draft.fasta', (1_700_000_000, 1_700_000_000))
    rows = ['##gff-version 3']
    for c, t in case['truth'].items():
        for i, (s, e, st) in enumerate(t['genes']):
            rows.append(f'{c}\tProdigal_v2.6.3\tCDS\t{s}\t{e}\t.\t{st}\t0\tID={c}_{i + 1}')
    (root / 'files' / 'draft_genes.gff').write_text('\n'.join(rows) + '\n')
    closed = case['B']['chromosome']
    sites = []
    for c, t in case['truth'].items():
        for s, e, alt in t['edits']:
            if e - s == 1 and len(alt) == 1 and t['amap'][s] >= 0:
                sites.append(t['amap'][s] + 1)
    sites = sorted(set(sites))
    vcf = ['##fileformat=VCFv4.2', f'##contig=<ID=chromosome,length={len(closed)}>',
           '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO']
    vcf += [f'chromosome\t{p}\t.\t{closed[p - 1]}\t{"A" if closed[p - 1] != "A" else "C"}\t50\tPASS\t.' for p in sites]
    (root / 'files' / 'closed_calls.vcf').write_text('\n'.join(vcf) + '\n')
    r = run_project(root, tmp_path / 'out', quiet=True)
    vid = {f: v['id'] for v in r['graph']['versions'] for f in v['files']}
    pair = r['graph']['pairs'][0]
    assert len(pair['frames']) == 1 and pair['unmatched_a'] == ['NODE_rep'] and not pair['unresolved']
    att = {a['relpath']: a['attribution'] for a in r['attributions']}
    best = lambda x: x['best'] if isinstance(x['best'], list) else [x['best']]
    assert best(att['files/draft_genes.gff']) == [vid['assembly/draft.fasta']]
    assert best(att['files/closed_calls.vcf']) == [vid['assembly/closed.fasta']]
    assert list((tmp_path / 'out' / 'curation').glob('*changes.vcf'))


def test_piece_inverted_inside_a_longer_block_gets_its_own_block(tmp_path):
    case = synthetic_suite.build_case('inverted_piece_in_merge', 1, 1.0)
    _fa(tmp_path / 'a.fa', case['A']); _fa(tmp_path / 'b.fa', case['B'])
    pair, _, _ = _pair_from_files(tmp_path / 'a.fa', tmp_path / 'b.fa', with_kmers=False)
    (fid, fr), = pair['frames'].items()
    c1 = [b for b in fr['blocks'] if b[0] == 'c1']
    assert [b[3] for b in c1] == ['-', '+', '-']
    assert abs(c1[1][1] - 50_000) < 500 and abs(c1[1][2] - c1[1][1] - 7000) < 100
    _rebuilds(pair, case['A'], case['B'])
    assert len(pair['events']) <= 4


def test_contig_ends_a_draft_repeats_map_both_ways(tmp_path):
    """SPAdes-like draft: each contig repeats the last 127 bases of the one before. Genes in those ends are
    held by two contigs of the draft and once by the closed genome; every one is lifted in both directions."""
    r = random.Random(8)
    a = _seq(r, 200_000)
    cuts = [0] + sorted(r.sample(range(10_000, 190_000), 8)) + [len(a)]
    draft = {}
    for i in range(len(cuts) - 1):
        seg = a[max(0, cuts[i] - 127):cuts[i + 1]]
        draft[f'NODE_{i + 1}'] = seg if i % 3 else rc(seg)
    _fa(tmp_path / 'closed.fa', {'chromosome': a}); _fa(tmp_path / 'draft.fa', draft)
    genes = [(n, 30, 830) for n in draft] + [(n, len(s) - 820, len(s) - 20) for n, s in draft.items()]
    (tmp_path / 'd.gff3').write_text('##gff-version 3\n' + ''.join(
        f'{n}\tt\tregion\t{s}\t{e}\t.\t+\t.\tID=g{i}\n' for i, (n, s, e) in enumerate(genes)))
    pair, _, _ = _pair_from_files(tmp_path / 'draft.fa', tmp_path / 'closed.fa', with_kmers=False)
    (fr,) = pair['frames'].values()
    assert fr['shared'][1:] == [127] * (len(draft) - 1)
    _rebuilds(pair, draft, {'chromosome': a})
    stats, unmapped = lift_pair('gff', tmp_path / 'd.gff3', tmp_path / 'o.gff3', pair, load(tmp_path / 'closed.fa'))
    assert not unmapped and stats.get('exact') == len(genes)
    back = [('chromosome', c - 100, c + 700) for c in cuts[1:-1]] + [('chromosome', c - 700, c - 60) for c in cuts[1:-1]]
    (tmp_path / 'c.gff3').write_text('##gff-version 3\n' + ''.join(
        f'{n}\tt\tregion\t{s}\t{e}\t.\t+\t.\tID=h{i}\n' for i, (n, s, e) in enumerate(back)))
    pair2, _, _ = _pair_from_files(tmp_path / 'closed.fa', tmp_path / 'draft.fa', with_kmers=False)
    stats, unmapped = lift_pair('gff', tmp_path / 'c.gff3', tmp_path / 'p.gff3', pair2, load(tmp_path / 'draft.fa'))
    assert not unmapped
    for line in (tmp_path / 'p.gff3').read_text().splitlines():
        if not line.startswith('#'):
            f = line.split('\t'); i = int(f[8].split(';')[0][4:]); _, s, e = back[i]
            seq = draft[f[0]][int(f[3]) - 1:int(f[4])]
            assert (seq if f[6] == '+' else rc(seq)) == a[s - 1:e]
