#!/usr/bin/env python3
"""Synthetic hard cases for diff and lift, with an independent truth.

Each case builds version A from a synthetic genome (planted genes, dispersed
repeat families, tandem arrays, homopolymers, chosen GC) and version B by
applying known edits and, optionally, a rotation or reverse complement of a
contig, renaming, reordering, splitting or merging contigs. The truth is the
edit list and a base-level map from A to B kept while B is built.

Checks, all independent of the tool's own code:
  rebuild   the tool's events applied to A (by this script) give B exactly,
            per contig, and every event's REF equals A at its position
  cost      edit cost of the tool's events against the cost of the true edits
            (a parsimony check: equal or lower is as good as the truth)
  lift      planted features lifted by the tool: an untouched feature must land
            on B bases whose sequence equals its source (reverse complemented
            for a reversed contig); 'misplaced' counts those that do not; the
            coordinates are also compared with the truth map

usage: synthetic_suite.py --out DIR [--cases c1,c2] [--scale 1] [--seed 1]
"""
from __future__ import annotations

import argparse
import json
import random
import sys
import time
from pathlib import Path

COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
STOPS = ('TAA', 'TAG', 'TGA')
CODONS = [a + b + c for a in 'ACGT' for b in 'ACGT' for c in 'ACGT' if a + b + c not in STOPS]


def rc(s):
    return s.translate(COMP)[::-1]


# ------------------------------------------------------------------ genome model

def rand_seq(r, n, gc):
    w = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return ''.join(r.choices('ACGT', weights=w, k=n))


def genome(r, length, gc=0.5, *, repeats=True):
    """Gene-dense sequence: genes on both strands (ATG/GTG/TTG starts), intergenic spacers,
    a dispersed repeat family, a tandem array and long homopolymers. Returns (seq, genes)."""
    parts, genes, pos = [], [], 0
    element = rand_seq(r, 3000, gc)
    unit = rand_seq(r, 171, gc)
    placed_rep = placed_tandem = 0
    while pos < length:
        k = r.random()
        if repeats and k < 0.01 and placed_rep < 8:          # dispersed copies, 0-1% divergent
            e = list(element)
            for _ in range(r.randint(0, 30)):
                e[r.randrange(len(e))] = r.choice('ACGT')
            s = ''.join(e)
            placed_rep += 1
        elif repeats and k < 0.013 and placed_tandem < 2:
            s = unit * r.randint(20, 60)
            placed_tandem += 1
        elif k < 0.06:
            s = r.choice('AT') * r.randint(8, 14) if r.random() < 1 - gc else r.choice('GC') * r.randint(8, 12)
        else:
            n = r.randint(100, 900)
            start = r.choices(['ATG', 'GTG', 'TTG'], weights=[80, 13, 7])[0]
            body = start + ''.join(r.choices(CODONS, k=n)) + r.choice(STOPS)
            strand = '+' if r.random() < 0.5 else '-'
            s = body if strand == '+' else rc(body)
            genes.append((pos + 1, pos + len(s), strand))
        spacer = rand_seq(r, r.randint(20, 250), gc)
        parts.append(s); pos += len(s)
        parts.append(spacer); pos += len(spacer)
    return ''.join(parts), genes


# ------------------------------------------------------------------ edits with a truth map

def apply_edits(a, edits):
    """edits: (start0, end0, alt) non-overlapping, sorted; returns b and map A index -> B index or -1."""
    out, amap, shift, last = [], [-1] * len(a), 0, 0
    for s, e, alt in edits:
        out.append(a[last:s])
        for i in range(last, s):
            amap[i] = i + shift
        out.append(alt)
        shift += len(alt) - (e - s)
        last = e
    out.append(a[last:])
    for i in range(last, len(a)):
        amap[i] = i + shift
    return ''.join(out), amap


def random_edits(r, a, n, *, kinds=('snv', 'hp', 'ins', 'del'), cluster=0, min_gap=50, lo=1000):
    """n edits away from each other; 'hp' changes a homopolymer run length by 1-2."""
    edits, used = [], []
    hi = len(a) - 1000
    tries = 0
    while len(edits) < n and tries < n * 50:
        tries += 1
        p = r.randrange(lo, hi)
        if any(abs(p - u) < min_gap for u in used):
            continue
        k = r.choice(kinds)
        if k == 'snv':
            e = (p, p + 1, r.choice([c for c in 'ACGT' if c != a[p]]))
        elif k == 'hp':
            j = p
            while j < len(a) - 1 and a[j + 1] == a[j]:
                j += 1
            if j - p < 2:
                continue
            if r.random() < 0.5:
                e = (j + 1, j + 1, a[j] * r.randint(1, 2))
            else:
                e = (p, p + r.randint(1, 2), '')
        elif k == 'ins':
            e = (p, p, rand_seq(r, r.randint(1, 30), 0.5))
        else:
            e = (p, p + r.randint(1, 30), '')
        edits.append(e); used.append(p)
        for _ in range(cluster):
            q = p + r.randint(3, 15)
            if q < hi:
                edits.append((q, q + 1, r.choice([c for c in 'ACGT' if c != a[q]]))); used.append(q)
    edits.sort()
    clean, end = [], -1
    for s, e, alt in edits:
        if s > end + 1:
            clean.append((s, e, alt)); end = max(e, s)
    return clean


def cost(ref, alt):
    return max(len(ref), len(alt), 1) if ref != alt else 0


# ------------------------------------------------------------------ cases

def contig_case(r, gc, length, edits_fn, transform=None):
    a, genes = genome(r, length, gc)
    edits = edits_fn(a)
    b, amap = apply_edits(a, edits)
    if transform:
        L = len(b)
        if 'rotate' in transform:
            off = int(L * transform['rotate'])
            b = b[off:] + b[:off]
            amap = [(x - off) % L if x >= 0 else -1 for x in amap]
        if transform.get('reverse'):
            b = rc(b)
            amap = [L - 1 - x if x >= 0 else -1 for x in amap]
    return a, b, genes, edits, amap


def build_case(name, seed, scale):
    """Contigs of A and B, name map, per-contig truth. Returns dict."""
    r = random.Random(f'{name}:{seed}')
    L = int(300_000 * scale)
    pol = lambda n, **kw: (lambda a: random_edits(r, a, n, **kw))
    A, B, truth = {}, {}, {}

    def add(na, nb, a, b, genes, edits, amap, strand='+'):
        A[na] = a; B[nb] = b
        truth[na] = {'b': nb, 'genes': genes, 'edits': edits, 'amap': amap, 'strand': strand,
                     'true_cost': sum(cost(a[s:e], alt) for s, e, alt in edits)}

    if name == 'polish_sparse':
        add('chr', 'chr', *contig_case(r, 0.5, L, pol(int(100 * scale))))
    elif name == 'polish_dense_clustered':
        add('chr', 'chr', *contig_case(r, 0.5, L, pol(int(400 * scale), cluster=3, min_gap=40)))
    elif name == 'low_gc_homopolymers':
        add('chr', 'chr', *contig_case(r, 0.30, L, pol(int(200 * scale), kinds=('hp', 'hp', 'snv'))))
    elif name == 'high_gc':
        add('chr', 'chr', *contig_case(r, 0.70, L, pol(int(200 * scale))))
    elif name == 'tandem_unit_change':
        a, genes = genome(r, L, 0.5)
        unit = rand_seq(r, 171, 0.5)
        k = len(a) // 2
        a = a[:k] + unit * 80 + a[k:]
        arr = k + 171 * 40
        edits = [(arr, arr, unit * 7), (k + 171 * 60 + 5, k + 171 * 60 + 6, 'A' if a[k + 171 * 60 + 5] != 'A' else 'C')]
        b, amap = apply_edits(a, edits)
        add('chr', 'chr', a, b, [g for g in genes if g[1] < k] + [(g[0] + 171 * 80, g[1] + 171 * 80, g[2]) for g in genes if g[0] > k],
            edits, amap)
    elif name == 'dispersed_repeat_copies':
        a, genes = genome(r, L, 0.5)
        el = rand_seq(r, 5000, 0.5)
        pos = sorted(r.sample(range(5000, len(a) - 10000), 10))
        for i, p in enumerate(reversed(pos)):
            a = a[:p] + el + a[p:]
        starts = [p + 5000 * i for i, p in enumerate(pos)]
        edits = sorted([(starts[3] + 2500, starts[3] + 2501, 'A' if a[starts[3] + 2500] != 'A' else 'C'),
                        (starts[7] + 100, starts[7] + 104, ''), (starts[7] + 4000, starts[7] + 4000, 'GATTACA')])
        b, amap = apply_edits(a, edits)
        add('chr', 'chr', a, b, [], edits, amap)
    elif name == 'large_insertion_deletion':
        a, genes = genome(r, max(int(L * 1.5), 700_000), 0.5)
        ins = rand_seq(r, 200_000, 0.5)
        edits = [(len(a) // 4, len(a) // 4, ins), (len(a) // 2, len(a) // 2 + 150_000, '')]
        b, amap = apply_edits(a, edits)
        add('chr', 'chr', a, b, genes, edits, amap)
    elif name == 'inversion':
        a, genes = genome(r, L, 0.5)
        s = len(a) // 3
        edits = [(s, s + 20_000, rc(a[s:s + 20_000]))]
        b, amap = apply_edits(a, edits)
        add('chr', 'chr', a, b, genes, edits, amap)
    elif name == 'divergent_region':
        a, genes = genome(r, L, 0.5)
        s = len(a) // 3
        seg = list(a[s:s + 60_000])
        for _ in range(4800):
            q = r.randrange(len(seg)); seg[q] = r.choice('ACGT')
        edits = [(s, s + 60_000, ''.join(seg))]
        b, amap = apply_edits(a, edits)
        add('chr', 'chr', a, b, genes, edits, amap)
    elif name == 'rotation':
        add('chr', 'chr', *contig_case(r, 0.5, L, lambda a: [], {'rotate': 0.37}))
    elif name == 'rotation_with_edits':
        add('chr', 'chr', *contig_case(r, 0.5, L, pol(int(100 * scale)), {'rotate': 0.61}))
    elif name == 'reverse_complement':
        add('chr', 'chr', *contig_case(r, 0.5, L, lambda a: [], {'reverse': True}), strand='-')
    elif name == 'reverse_rotation_edits':
        add('chr', 'chr', *contig_case(r, 0.5, L, pol(int(100 * scale)), {'reverse': True, 'rotate': 0.2}), strand='-')
    elif name == 'renamed_contigs':
        for i in range(3):
            add(f'contig_{i + 1}', f'scaffold_{i + 1}', *contig_case(r, 0.5, L // 3, pol(int(20 * scale))))
    elif name == 'swapped_names':
        a1 = contig_case(r, 0.5, L // 2, pol(int(20 * scale)))
        a2 = contig_case(r, 0.5, L // 2, pol(int(20 * scale)))
        add('contig_1', 'contig_2', *a1); add('contig_2', 'contig_1', *a2)
    elif name == 'equal_length_plasmids':
        L2 = L // 6
        p1 = contig_case(r, 0.5, L2, pol(5))
        a2, g2 = genome(r, L2, 0.5)
        a2 = (a2 + rand_seq(r, len(p1[0]), 0.5))[:len(p1[0])]           # same length as plasmid 1, other sequence
        e2 = random_edits(r, a2, 5, kinds=('snv',)); b2, m2 = apply_edits(a2, e2)
        add('chr', 'chr', *contig_case(r, 0.5, L, pol(20)))
        add('pA', 'pB', *p1); add('pB', 'pA', a2, b2, [], e2, m2)
    elif name == 'reordered_contigs':
        cs = [contig_case(r, 0.5, L // 4, pol(10)) for _ in range(4)]
        for i in (3, 1, 0, 2):
            add(f'c{i}', f'c{i}', *cs[i])
    elif name == 'identical_copies_one_edited':
        a, g = genome(r, L // 5, 0.5)
        e = random_edits(r, a, 4, kinds=('snv',)); b, m = apply_edits(a, e)
        add('chr', 'chr', *contig_case(r, 0.5, L, pol(10)))
        add('p1', 'p1', a, a, g, [], list(range(len(a))))
        add('p2', 'p2', a, b, g, e, m)
    elif name == 'edits_at_ends':
        a, genes = genome(r, L, 0.5)
        edits = [(0, 1, 'A' if a[0] != 'A' else 'C'), (5, 5, 'GG'), (len(a) - 3, len(a), ''), (len(a), len(a), 'TTTT')]
        b, amap = apply_edits(a, edits)
        add('chr', 'chr', a, b, genes, edits, amap)
    elif name == 'gap_filled':
        a, genes = genome(r, L, 0.5)
        s = len(a) // 2
        filler = a[s:s + 2000]
        a = a[:s] + 'N' * 500 + a[s + 2000:]
        edits = [(s, s + 500, filler)]
        b, amap = apply_edits(a, edits)
        add('chr', 'chr', a, b, [g for g in genes if g[1] < s] + [(g[0] - 1500, g[1] - 1500, g[2]) for g in genes if g[0] > s + 2000],
            edits, amap)
    elif name == 'fragmented_draft':
        for i in range(int(200 * scale)):
            add(f'ctg{i:04d}', f'ctg{i:04d}', *contig_case(r, 0.5, r.randint(2000, 20000), pol(r.randint(0, 3), lo=200, min_gap=30)))
    elif name == 'merged_contigs':                      # scaffolding: two contigs joined across a gap of Ns
        a1, g1 = genome(r, L // 2, 0.5); a2, g2 = genome(r, L // 2, 0.5)
        merged = a1 + 'N' * 100 + a2
        A['c1'] = a1; A['c2'] = a2; B['scaffold_1'] = merged
        truth['c1'] = {'b': 'scaffold_1', 'genes': g1, 'edits': [], 'amap': list(range(len(a1))), 'strand': '+', 'true_cost': 100}
        truth['c2'] = {'b': 'scaffold_1', 'genes': g2, 'edits': [], 'amap': [len(a1) + 100 + i for i in range(len(a2))],
                       'strand': '+', 'true_cost': 0}
    elif name == 'split_contig':                        # a misassembly broken into two contigs
        a, g = genome(r, L, 0.5); k = len(a) // 2
        A['chr'] = a; B['chr_1'] = a[:k]; B['chr_2'] = a[k:]
        truth['chr'] = {'b': 'chr_1', 'genes': g, 'edits': [], 'amap': None, 'strand': '+', 'true_cost': 0,
                        'parts': [(0, k, 'chr_1', list(range(k)), '+'), (k, len(a), 'chr_2', list(range(len(a) - k)), '+')]}
    elif name == 'merged_reversed':                     # scaffolding: one piece reversed, edits in both, a gap of Ns
        a1, b1, g1, e1, m1 = contig_case(r, 0.5, L // 2, pol(int(20 * scale)))
        a2, b2, g2, e2, m2 = contig_case(r, 0.5, L // 2, pol(int(20 * scale)))
        A['c1'] = a1; A['c2'] = a2; B['scaffold_1'] = b1 + 'N' * 100 + rc(b2)
        off, n2 = len(b1) + 100, len(b2)
        truth['c1'] = {'b': 'scaffold_1', 'genes': g1, 'edits': e1, 'amap': m1, 'strand': '+',
                       'true_cost': sum(cost(a1[s:e], alt) for s, e, alt in e1) + 100}
        truth['c2'] = {'b': 'scaffold_1', 'genes': g2, 'edits': e2, 'amap': [off + n2 - 1 - x if x >= 0 else -1 for x in m2],
                       'strand': '-', 'true_cost': sum(cost(a2[s:e], alt) for s, e, alt in e2)}
    elif name == 'split_at_gap':                        # a scaffold broken at its gap, the Ns dropped
        x, gx = genome(r, L // 2, 0.5); y, gy = genome(r, L // 2, 0.5)
        k = len(x)
        A['chr'] = x + 'N' * 200 + y; B['chr_1'] = x; B['chr_2'] = y
        truth['chr'] = {'b': 'chr_1', 'genes': gx + [(s + k + 200, e + k + 200, st) for s, e, st in gy],
                        'edits': [(k, k + 200, '')], 'amap': None, 'strand': '+', 'true_cost': 200,
                        'parts': [(0, k, 'chr_1', list(range(k)), '+'), (k, k + 200, None, [-1] * 200, '+'),
                                  (k + 200, k + 200 + len(y), 'chr_2', list(range(len(y))), '+')]}
    elif name in ('draft_to_closed', 'closed_to_draft'):
        # a draft broken at copies of a 3 kb repeat (collapsed into one contig of its own), its pieces with
        # draft errors, shuffled and partly reversed against the closed chromosome; and the same pair the other way
        R = rand_seq(r, 3000, 0.5)
        npieces = max(6, int(12 * scale))
        pieces = [contig_case(r, 0.5, max(8000, L // npieces), pol(r.randint(0, 6), lo=200, min_gap=40))
                  for _ in range(npieces)]
        order = list(range(npieces)); r.shuffle(order)
        chrom, places, pos = [], {}, 0
        for i in order:
            chrom.append(R); pos += len(R)
            st = '-' if r.random() < 0.4 else '+'
            seg = pieces[i][1] if st == '+' else rc(pieces[i][1])
            places[i] = (pos, st, len(seg)); chrom.append(seg); pos += len(seg)
        closed = ''.join(chrom)
        names = [f'NODE_{j + 1}' for j in range(npieces)]
        if name == 'draft_to_closed':
            B['chromosome'] = closed
            for i, (a_i, b_i, g_i, e_i, m_i) in enumerate(pieces):
                off, st, n = places[i]
                A[names[i]] = a_i
                truth[names[i]] = {'b': 'chromosome', 'genes': g_i, 'edits': e_i, 'strand': st,
                                   'amap': [(off + x if st == '+' else off + n - 1 - x) if x >= 0 else -1 for x in m_i],
                                   'true_cost': sum(cost(a_i[s:e], alt) for s, e, alt in e_i) + len(R)}
            A['NODE_rep'] = R
            truth['NODE_rep'] = {'b': 'chromosome', 'genes': [], 'edits': [], 'amap': [-1] * len(R), 'strand': '+',
                                 'true_cost': 0, 'ambiguous': True}
        else:
            A['chromosome'] = closed
            parts, edits, genes = [], [], []
            for i in order:
                a_i, b_i, g_i, e_i, m_i = pieces[i]
                off, st, n = places[i]
                parts.append((off - len(R), off, None, [-1] * len(R), '+'))
                inv = [-1] * n
                for x, y in enumerate(m_i):
                    if y >= 0:
                        inv[y] = x
                parts.append((off, off + n, names[i], inv if st == '+' else inv[::-1], st))
                for es, ee, alt in e_i:                 # the edit's span in the closed chromosome
                    bs = m_i[es - 1] + 1 if es > 0 else 0
                    lo, hi = (off + bs, off + bs + len(alt)) if st == '+' else (off + n - bs - len(alt), off + n - bs)
                    edits.append((lo, hi, ''))
                for gs, ge, gst in g_i:
                    x0, x1 = m_i[gs - 1], m_i[ge - 1]
                    if x0 >= 0 and x1 >= 0:
                        lo, hi = (off + x0 + 1, off + x1 + 1) if st == '+' else (off + n - x1, off + n - x0)
                        genes.append((lo, hi, gst if st == '+' else ('-' if gst == '+' else '+')))
                B[names[i]] = a_i
            B['NODE_rep'] = R
            truth['chromosome'] = {'b': names[order[0]], 'genes': sorted(genes), 'edits': sorted(edits), 'amap': None,
                                   'strand': '+', 'parts': parts,
                                   'true_cost': sum(cost(a[s:e], alt) for a, _, _, ee, _ in pieces for s, e, alt in ee)
                                   + npieces * len(R)}
    elif name == 'small_contig_joined':                 # a small contig placed inside a large one that pairs well
        a1, b1, g1, e1, m1 = contig_case(r, 0.5, L, pol(int(20 * scale)))
        a2, g2 = genome(r, 6000, 0.5, repeats=False)
        k = len(b1) // 3
        B['chr'] = b1[:k] + 'N' * 100 + a2 + 'N' * 100 + b1[k:]
        A['chr'] = a1; A['contig_small'] = a2
        truth['chr'] = {'b': 'chr', 'genes': g1, 'edits': e1, 'strand': '+',
                        'amap': [(x if x < k else x + len(a2) + 200) if x >= 0 else -1 for x in m1],
                        'true_cost': sum(cost(a1[s_:e_], alt) for s_, e_, alt in e1) + len(a2) + 200}
        truth['contig_small'] = {'b': 'chr', 'genes': g2, 'edits': [], 'strand': '+',
                                 'amap': [k + 100 + i for i in range(len(a2))], 'true_cost': 0}
    elif name == 'segment_moved':                       # a 20 kb piece moved from one contig into another, reversed
        a1, g1 = genome(r, L // 2, 0.5); a2, g2 = genome(r, L // 2, 0.5)
        x, y, w = len(a1) // 3, len(a2) // 2, 20_000
        piece = a1[x:x + w]
        A['c1'] = a1; A['c2'] = a2
        B['c1'] = a1[:x] + a1[x + w:]; B['c2'] = a2[:y] + rc(piece) + a2[y:]
        truth['c1'] = {'b': 'c1', 'genes': g1, 'edits': [(x, x, '')], 'amap': None, 'strand': '+', 'true_cost': w,
                       'parts': [(0, x, 'c1', list(range(x)), '+'), (x, x + w, 'c2', [y + w - 1 - i for i in range(w)], '-'),
                                 (x + w, len(a1), 'c1', [x + i for i in range(len(a1) - x - w)], '+')]}
        truth['c2'] = {'b': 'c2', 'genes': g2, 'edits': [(y, y, '')], 'strand': '+', 'true_cost': w,
                       'amap': [i if i < y else i + w for i in range(len(a2))]}
    elif name == 'inverted_piece_in_merge':             # a draft contig, reversed into a scaffold, holding a 7 kb piece
        a1, g1 = genome(r, L // 2, 0.5); a2, g2 = genome(r, L // 3, 0.5)   # that the closed genome has the other way
        x, w = len(a1) // 3, 7000
        c1 = a1[:x] + rc(a1[x:x + w]) + a1[x + w:]
        A['c1'] = a1; A['c2'] = a2; B['scaffold'] = rc(c1) + 'N' * 100 + a2
        n1 = len(a1)
        # base i of a1 is base n1-1-i of rc(c1) outside the piece; inside it, c1 holds it at x + (x+w-1-i)
        amap = [n1 - 1 - i if not (x <= i < x + w) else n1 - 1 - (x + (x + w - 1 - i)) for i in range(n1)]
        truth['c1'] = {'b': 'scaffold', 'genes': g1, 'edits': [], 'amap': None, 'strand': '-', 'true_cost': 100,
                       'parts': [(0, x, 'scaffold', amap[:x], '-'), (x, x + w, 'scaffold', amap[x:x + w], '+'),
                                 (x + w, n1, 'scaffold', amap[x + w:], '-')]}
        truth['c2'] = {'b': 'scaffold', 'genes': g2, 'edits': [], 'strand': '+', 'true_cost': 0,
                       'amap': [n1 + 100 + i for i in range(len(a2))]}
    elif name == 'unrelated_replacement':               # 5 kb replaced by unrelated sequence of the same length
        a, genes = genome(r, L, 0.5)
        s0 = len(a) // 2
        edits = [(s0, s0 + 5000, rand_seq(r, 5000, 0.5))]
        b, amap = apply_edits(a, edits)
        add('chr', 'chr', a, b, genes, edits, amap)
    elif name == 'identical':
        a, genes = genome(r, L, 0.5)
        add('chr', 'chr', a, a, genes, [], list(range(len(a))))
    else:
        raise ValueError(name)
    return {'A': A, 'B': B, 'truth': truth}


CASES = ['identical', 'polish_sparse', 'polish_dense_clustered', 'low_gc_homopolymers', 'high_gc', 'tandem_unit_change',
         'dispersed_repeat_copies', 'large_insertion_deletion', 'inversion', 'divergent_region', 'edits_at_ends',
         'gap_filled', 'renamed_contigs', 'swapped_names', 'equal_length_plasmids', 'reordered_contigs',
         'identical_copies_one_edited', 'fragmented_draft', 'rotation', 'rotation_with_edits', 'reverse_complement',
         'reverse_rotation_edits', 'merged_contigs', 'split_contig', 'merged_reversed', 'split_at_gap',
         'draft_to_closed', 'closed_to_draft', 'small_contig_joined', 'segment_moved',
         'inverted_piece_in_merge', 'unrelated_replacement']


# ------------------------------------------------------------------ independent oracle

def apply_tool_events(A, events, frames=None):
    """The tool's frames of A with its events applied (this script's own implementation).

    A frame joins blocks (contig, start, end, strand; 1-based) of A, each reverse complemented when its
    strand is '-'; a contig in no frame is its own. Returns ({frame or contig: seq}, bad_refs).
    """
    frames = frames or {}
    seqs = {}
    in_frames = set()
    for fid, fr in frames.items():
        shared = fr.get('shared') or [0] * len(fr['blocks'])     # leading bases written once with the block before
        seqs[fid] = ''.join((A[c][s - 1:e] if st == '+' else rc(A[c][s - 1:e]))[k:]
                            for (c, s, e, st), k in zip(fr['blocks'], shared))
        in_frames |= {b[0] for b in fr['blocks']}
    for c, seq in A.items():
        if c not in in_frames:
            seqs[c] = seq
    by = {}
    for e in events:
        by.setdefault(e['contig'], []).append(e)
    out, bad = {}, 0
    for c, seq in seqs.items():
        s = list(seq)
        evs = sorted(by.get(c, []), key=lambda e: (e['ref_pos'] + (0.5 if not e['ref'] else 0)), reverse=True)
        for e in evs:
            if e['ref']:
                i = e['ref_pos'] - 1
                if ''.join(s[i:i + len(e['ref'])]) != e['ref']:
                    bad += 1
                s[i:i + len(e['ref'])] = list(e['alt'])
            else:
                s[e['ref_pos']:e['ref_pos']] = list(e['alt'])
        out[c] = ''.join(s)
    return out, bad


def parts_of(t, n):
    """Truth parts of a contig of A: (start0, end0, contig of B or None, map of each base, strand)."""
    return t.get('parts') or [(0, n, t['b'], t['amap'], t['strand'])]


def truth_targets(t, n):
    return {p[2] for p in parts_of(t, n) if p[2] is not None and any(x >= 0 for x in p[3])}


def tool_targets(pair, c):
    out = {fr['contig_b'] for fr in (pair.get('frames') or {}).values() if any(b[0] == c for b in fr['blocks'])}
    if not out and c not in pair['unmatched_a']:
        out = {pair.get('crosswalk', {}).get(c, c)}
    return out


def write_fasta(path, seqs):
    with open(path, 'w') as fh:
        for n, s in seqs.items():
            fh.write(f'>{n}\n')
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + '\n')


def features(case, r):
    """Planted genes plus random intervals (1-based closed) on each contig of A."""
    rows = []
    for c, t in case['truth'].items():
        a = case['A'][c]
        for i, (s, e, strand) in enumerate(t['genes']):
            rows.append((c, s, e, strand, f'{c}_g{i}'))
        for i in range(max(5, len(a) // 5000)):
            s = r.randrange(1, max(2, len(a) - 6000)); e = min(len(a), s + r.randint(50, 5000))
            rows.append((c, s, e, '+', f'{c}_r{i}'))
    return rows


def run_case(name, out, seed=1, scale=1.0, keep=False):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
    from assemblytrace.cli import _pair_from_files
    from assemblytrace.lift import lift_pair
    from assemblytrace.core import load
    case = build_case(name, seed, scale)
    d = Path(out) / name; d.mkdir(parents=True, exist_ok=True)
    write_fasta(d / 'a.fa', case['A']); write_fasta(d / 'b.fa', case['B'])
    t0 = time.time()
    pair, _, _ = _pair_from_files(d / 'a.fa', d / 'b.fa', with_kmers=False)
    t_diff = time.time() - t0
    frames = pair.get('frames', {})
    rebuilt, bad = apply_tool_events(case['A'], pair['events'], frames)
    # every contig of B that has a source in A must come out of exactly one rebuilt frame or contig
    target = {fid: fr['contig_b'] for fid, fr in frames.items()}
    in_frames = {b[0] for fr in frames.values() for b in fr['blocks']}
    for c in case['A']:
        if c not in in_frames and c not in pair['unmatched_a'] and c not in target:
            target[c] = pair.get('crosswalk', {}).get(c, c)
    expected_b = set().union(*(truth_targets(t, len(case['A'][c])) for c, t in case['truth'].items()))
    ok = sum(1 for m in expected_b if any(target.get(u) == m and rebuilt.get(u) == case['B'][m] for u in rebuilt))
    tot = len(expected_b)
    wrong_pairs = []
    for c, t in case['truth'].items():
        if t.get('ambiguous'):
            continue
        want, got = truth_targets(t, len(case['A'][c])), tool_targets(pair, c)
        if got != want:
            wrong_pairs.append((c, sorted(got), sorted(want)))
    tool_cost = sum(cost(e['ref'], e['alt']) for e in pair['events'])
    true_cost = sum(t['true_cost'] for t in case['truth'].values())
    # lift
    r = random.Random(seed)
    rows = features(case, r)
    with open(d / 'src.gff3', 'w') as fh:
        fh.write('##gff-version 3\n')
        for c, s, e, strand, fid in rows:
            fh.write(f'{c}\tsyn\tregion\t{s}\t{e}\t.\t{strand}\t.\tID={fid}\n')
    t0 = time.time()
    try:
        stats, unmapped = lift_pair('gff', d / 'src.gff3', d / 'dst.gff3', pair, load(d / 'b.fa'))
        lift_error = None
    except Exception as exc:                                    # noqa: BLE001
        stats, unmapped, lift_error = {}, [], f'{type(exc).__name__}: {exc}'
    t_lift = time.time() - t0
    placed = {}
    if not lift_error:
        for line in open(d / 'dst.gff3'):
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            kv = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
            placed[kv['ID']] = (f[0], int(f[3]), int(f[4]), f[6], kv.get('at_lift'))
    lift = {'features': len(rows), 'untouched': 0, 'untouched_placed_exact_sequence': 0, 'untouched_truth_coords': 0,
            'untouched_unmapped': 0, 'misplaced': 0, 'touched': 0, 'touched_placed': 0, 'touched_wrong_ends': 0,
            'claimed_exact': 0, 'claimed_exact_wrong': 0, 'untouched_marked_changed': 0, 'unplaceable': 0,
            'unplaceable_placed': 0}
    for c, s, e, strand, fid in rows:
        t = case['truth'][c]
        a = case['A'][c]
        touched = any(not (ee <= s - 1 or es >= e) if ee > es else (s - 1 < es < e) for es, ee, _ in t['edits'])
        part = [pt for pt in parts_of(t, len(a)) if pt[0] <= s - 1 and e <= pt[1]]
        part = part[0] if part and part[0][2] is not None else None
        placeable = part is not None and not t.get('ambiguous')
        if placeable and not touched:               # an untouched feature over the origin of a rotated contig has no
            ts, te = part[3][s - 1 - part[0]], part[3][e - 1 - part[0]]   # single interval in B
            placeable = ts >= 0 and te >= 0 and abs(te - ts) == e - s
        if not placeable:                            # across a break, in a dropped gap or in a collapsed repeat
            lift['unplaceable'] += 1
            p = placed.get(fid)
            if p is not None:
                lift['unplaceable_placed'] += 1
                if p[4] in ('exact', 'inverted'):
                    lift['claimed_exact'] += 1
                    bseq = case['B'].get(p[0], '')[p[1] - 1:p[2]]
                    if bseq != (a[s - 1:e] if p[3] == strand else rc(a[s - 1:e])):
                        lift['claimed_exact_wrong'] += 1
            continue
        lo, hi, bname, amap, pstrand = part
        lift['touched' if touched else 'untouched'] += 1
        p = placed.get(fid)
        if p is None:
            if not touched:
                lift['untouched_unmapped'] += 1
            continue
        c2, s2, e2, st2, status = p
        bseq = case['B'].get(c2, '')
        src = a[s - 1:e]
        got = bseq[s2 - 1:e2]
        rev = pstrand == '-'
        if status in ('exact', 'inverted'):          # the tool's own claim: these bases are the source's
            lift['claimed_exact'] += 1
            if got != (src if st2 == strand else rc(src)):
                lift['claimed_exact_wrong'] += 1
        ts, te = amap[s - 1 - lo], amap[e - 1 - lo]
        if touched:
            lift['touched_placed'] += 1
            if ts >= 0 and te >= 0:
                exp = (min(ts, te) + 1, max(ts, te) + 1)
                if (c2 != bname or (s2, e2) != exp) and got[:20] != (rc(src) if rev else src)[:20]:
                    lift['touched_wrong_ends'] += 1
            continue
        want = rc(src) if rev else src
        if status == 'changed_inside':               # an equivalent placement of an indel at its edge, inside it
            lift['untouched_marked_changed'] += 1
            continue
        if got == want:
            lift['untouched_placed_exact_sequence'] += 1
            if c2 == bname and (s2, e2) == (min(ts, te) + 1, max(ts, te) + 1):
                lift['untouched_truth_coords'] += 1
        else:
            lift['misplaced'] += 1                   # marked exact (or inverted) on bases other than the source's
    res = {'case': name, 'seed': seed, 'scale': scale, 'contigs': tot, 'rebuilt': ok, 'bad_ref_events': bad,
           'wrong_pairs': wrong_pairs, 'events': len(pair['events']), 'true_edits': sum(len(t['edits']) for t in case['truth'].values()),
           'tool_cost': tool_cost, 'true_cost': true_cost, 'stretches': len(pair.get('stretches', [])),
           'unresolved': len(pair['unresolved']), 'unmatched': [len(pair['unmatched_a']), len(pair['unmatched_b'])],
           'frames': {k: v['blocks'] for k, v in frames.items()}, 'diff_s': round(t_diff, 2), 'lift_s': round(t_lift, 2), 'lift_error': lift_error,
           'lift': lift, 'lift_stats': stats}
    (d / 'result.json').write_text(json.dumps(res, indent=1))
    if keep:                                   # gene models and truth for other lift tools (synthetic_lift_compare.py)
        genes, flags = ['##gff-version 3'], {}
        for c, t in case['truth'].items():
            for i, (gs, ge, strand) in enumerate(t['genes']):
                gid = f'{c}_gene{i}'
                genes += [f'{c}\tsyn\tgene\t{gs}\t{ge}\t.\t{strand}\t.\tID={gid}',
                          f'{c}\tsyn\tmRNA\t{gs}\t{ge}\t.\t{strand}\t.\tID={gid}.t;Parent={gid}',
                          f'{c}\tsyn\texon\t{gs}\t{ge}\t.\t{strand}\t.\tID={gid}.e;Parent={gid}.t',
                          f'{c}\tsyn\tCDS\t{gs}\t{ge}\t.\t{strand}\t0\tID={gid}.c;Parent={gid}.t']
                touched = any(not (ee <= gs - 1 or es >= ge) if ee > es else (gs - 1 < es < ge) for es, ee, _ in t['edits'])
                pt = [x for x in parts_of(t, len(case['A'][c])) if x[0] <= gs - 1 and ge <= x[1] and x[2] is not None]
                flags[gid] = {'contig': c, 'start': gs, 'end': ge, 'strand': strand,
                              'touched': touched or not pt or bool(t.get('ambiguous')),
                              'b_contig': pt[0][2] if pt else None, 'reversed': bool(pt) and pt[0][4] == '-'}
        (d / 'genes.gff3').write_text('\n'.join(genes) + '\n')
        (d / 'genes_truth.json').write_text(json.dumps(flags))
        return res
    for f in ('a.fa', 'b.fa', 'src.gff3', 'dst.gff3'):
        (d / f).unlink(missing_ok=True)
    return res


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--out', required=True); p.add_argument('--cases', default=','.join(CASES))
    p.add_argument('--seed', type=int, default=1); p.add_argument('--scale', type=float, default=1.0)
    p.add_argument('--keep', action='store_true', help='keep FASTA and write gene models for other lift tools')
    a = p.parse_args(argv)
    rows = []
    for c in a.cases.split(','):
        res = run_case(c, a.out, a.seed, a.scale, keep=a.keep)
        rows.append(res)
        l = res['lift']
        print(f"{c:28s} rebuilt {res['rebuilt']}/{res['contigs']} badref {res['bad_ref_events']} pairs_wrong {len(res['wrong_pairs'])} "
              f"ev {res['events']}/{res['true_edits']} cost {res['tool_cost']}/{res['true_cost']} str {res['stretches']} unres {res['unresolved']} "
              f"| lift untouched {l['untouched_placed_exact_sequence']}/{l['untouched']} misplaced {l['misplaced']} claimed_wrong {l['claimed_exact_wrong']}/{l['claimed_exact']} unmapped {l['untouched_unmapped']} "
              f"touched {l['touched']} wrongends {l['touched_wrong_ends']} {res['lift_error'] or ''} [{res['diff_s']}s]", flush=True)
    Path(a.out, f'summary_seed{a.seed}.json').write_text(json.dumps(rows))


if __name__ == '__main__':
    main()
