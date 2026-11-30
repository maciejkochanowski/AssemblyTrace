"""Frames: the sequence of version A that a contig of version B was made from.

A frame lists blocks of A (contig, start, end, strand; 1-based, closed) in the
order they appear in one contig of B. Its sequence is the blocks joined, each
reverse complemented when its strand is '-'. The diff walks a frame against
its contig of B, so the events of a pair are in frame coordinates, and every
coordinate map between the versions goes through the blocks.

A contig paired one to one in its own orientation needs no stored frame: its
frame is itself. A rotated or reverse complemented contig has a frame of one
or two blocks of itself. A contig of B built from pieces of several contigs of
A (scaffolding, a closed genome from a draft) or from part of one (a broken
misassembly) has a frame of blocks from each.

Blocks come from anchors that occur exactly once in the contigs searched on
both sides and on both strands, chained where they keep one diagonal: a copy
of a repeat can never decide where a block goes. Each contig of A that holds
blocks is divided between them, so every base of it belongs to a frame and a
base missing from B shows up as a deletion event; bases that B holds at the
ends of two of its contigs belong to both blocks.
"""
from __future__ import annotations

import bisect
from collections import defaultdict

from .core import _TRANS

ANCHOR = 40             # anchor length (as in the diff)
MAX_ANCHORS = 200_000   # sampled anchors over the contigs searched; the spacing grows with their length
MIN_STEP = 32
MIN_CHAIN = 4           # colinear unique anchors before a chain is taken as a block
CHAIN_GAP = 5000        # largest change of diagonal between consecutive anchors of one chain
OPEN_SPAN = 200_000     # a chain whose last anchor is this far behind is closed
FULL_SCAN = 200_000_000  # uniqueness is checked over all contigs of a version up to this size, else the searched ones
FRAME_PREFIX = 'at_frame_'


def rc(seq: str) -> str:
    return seq.translate(_TRANS)[::-1]


def blocks_from_transform(n, t):
    """Blocks of a contig reverse complemented if t['strand'] is '-', then rotated left by t['offset']."""
    L = t['length']
    off = t['offset'] % L if L else 0
    if t['strand'] == '+':
        bl = [[n, off + 1, L, '+'], [n, 1, off, '+']]
    else:
        bl = [[n, 1, L - off, '-'], [n, L - off + 1, L, '-']]
    return [b for b in bl if b[2] >= b[1]]


def frame_sequence(blocks, A, shared=None):
    """The blocks joined; ``shared[i]`` leading bases of block i are the last ones of block i - 1, written once."""
    shared = shared or [0] * len(blocks)
    return ''.join((A[c][s - 1:e] if st == '+' else rc(A[c][s - 1:e]))[k:] for (c, s, e, st), k in zip(blocks, shared))


def frame_seq(fr, A):
    return frame_sequence(fr['blocks'], A, fr.get('shared'))


def junctions(blocks, shared=None):
    """Frame positions (bases before) where consecutive blocks are not adjacent in A."""
    shared = shared or [0] * len(blocks)
    out, at = [], 0
    for i, (c, s, e, st) in enumerate(blocks):
        if i:
            pc, ps, pe, pst = blocks[i - 1]
            if not (pc == c and pst == st and ((st == '+' and pe + 1 == s) or (st == '-' and e + 1 == ps))):
                out.append(at)
        at += e - s + 1 - shared[i]
    return out


MIN_SHARED, MAX_SHARED = 16, 2000


def shared_ends(blocks, A):
    """For each block, the bases its start shares with the end of the block before it.

    Draft assemblers repeat the bases where two contigs meet (a k-mer at a de Bruijn junction) at the end of
    one and the start of the other; where a frame joins such contig ends, the copy is written once, so both
    contigs' bases map to it. Only ends of contigs are compared, and at least MIN_SHARED bases.
    """
    out = [0]
    for i in range(1, len(blocks)):
        (pc, ps, pe, pst), (c, s, e, st) = blocks[i - 1], blocks[i]
        k = 0
        prev_at_end = pe == len(A[pc]) if pst == '+' else ps == 1
        this_at_start = s == 1 if st == '+' else e == len(A[c])
        if pc != c and prev_at_end and this_at_start:
            x = frame_sequence([blocks[i - 1]], A)[-MAX_SHARED:]
            y = frame_sequence([blocks[i]], A)[:MAX_SHARED]
            for n in range(min(len(x), len(y)) - 1, MIN_SHARED - 1, -1):
                if x[-n:] == y[:n]:
                    k = n
                    break
        out.append(k)
    return out


class Frames:
    """Coordinate maps between the contigs of A and the frames of a pair."""

    def __init__(self, frames=None):
        self.frames = frames or {}
        self.by_a = defaultdict(list)
        self.by_f = {}
        for fid, fr in self.frames.items():
            at, rows = 1, []
            for (c, s, e, st), k in zip(fr['blocks'], fr.get('shared') or [0] * len(fr['blocks'])):
                at -= k                                  # its first k bases are the previous block's last ones
                rows.append((at, at + e - s, c, s, e, st))
                self.by_a[c].append((s, e, fid, at, st))
                at += e - s + 1
            self.by_f[fid] = ([r[0] for r in rows], rows)
        for c in self.by_a:
            self.by_a[c].sort()
        self._starts = {c: [r[0] for r in v] for c, v in self.by_a.items()}

    def __bool__(self):
        return bool(self.frames)

    def contig_b(self, fid):
        fr = self.frames.get(fid)
        return fr['contig_b'] if fr else None

    def into(self, c, s, e):
        """(frame, x, y, flip) for the closed span s..e of contig c of A; None when it is not inside one block.

        Neighbouring blocks may share bases (held by two contigs of B); the span goes to a block that holds
        all of it.
        """
        rows = self.by_a.get(c)
        if rows is None:
            return c, s, e, False
        i = bisect.bisect_right(self._starts[c], s) - 1
        while i >= 0 and rows[i][1] < e and i > 0 and rows[i - 1][1] >= e:
            i -= 1
        if i < 0:
            return None
        bs, be, fid, f0, st = rows[i]
        if e > be or s < bs:
            return None
        if st == '+':
            return fid, f0 + s - bs, f0 + e - bs, False
        return fid, f0 + be - e, f0 + be - s, True

    def outof(self, fid, x, y):
        """(contig, start, end, flip) in A for the closed span x..y of a frame; None across a block end."""
        got = self.by_f.get(fid)
        if got is None:
            return fid, x, y, False
        starts, rows = got
        i = bisect.bisect_right(starts, x) - 1
        while i > 0 and rows[i][1] < y and rows[i - 1][1] >= y:   # blocks that share bases: one holding the span
            i -= 1
        if i < 0:
            return None
        f0, f1, c, s, e, st = rows[i]
        if y > f1 or x < f0:
            return None
        if st == '+':
            return c, s + x - f0, s + y - f0, False
        return c, e - (y - f0), e - (x - f0), True

    def pieces(self, fid, x, y):
        """Closed spans (contig, start, end) of A covered by the frame span x..y, split at block ends."""
        got = self.by_f.get(fid)
        if got is None:
            return [(fid, x, y)]
        out = []
        for f0, f1, c, s, e, st in got[1]:
            lo, hi = max(x, f0), min(y, f1)
            if lo > hi:
                continue
            out.append((c, s + lo - f0, s + hi - f0) if st == '+' else (c, e - (hi - f0), e - (lo - f0)))
        return out

    def contigs_a(self):
        return set(self.by_a)


# ------------------------------------------------------------------ blocks from unique anchors

def _extend(A, B, n, m, st, p, q, right=True):
    """Exact-match length continuing past an anchor (A at p, B at q, 0-based starts), rightwards or leftwards in A."""
    a, b, k = A[n], B[m], 0
    step = 1 if right else -1
    i = p + ANCHOR if right else p - 1
    if st == '+':
        j = q + ANCHOR if right else q - 1
        bstep = step
    else:                                 # along A is against B, complemented
        j = q - 1 if right else q + ANCHOR
        bstep = -step
    while 0 <= i + step * k < len(a) and 0 <= j + bstep * k < len(b):
        x, y = a[i + step * k], b[j + bstep * k]
        if (x != y) if st == '+' else (x != _COMP.get(y)):
            break
        k += 1
    return k


_COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}


def _span(c):
    qs = [x[0] for x in c['pts']]; ps = [x[1] for x in c['pts']]
    c['q0'], c['q1'] = min(qs), max(qs) + ANCHOR - 1
    c['p0'], c['p1'] = min(ps), max(ps) + ANCHOR - 1
    return c


def _disjoint(chains):
    """Chains that do not overlap on either side.

    Where two chains of one contig overlap, the one with more anchors inside the overlap keeps it and the
    other loses its anchors there; a chain that spans another (a piece inverted or moved inside a longer
    block) is cut in two around it. Pieces with fewer than MIN_CHAIN anchors are dropped.
    """
    chains = [_span(c) for c in chains]
    changed = True
    while changed:
        changed = False
        for key, lo, hi, x in (('m', 'q0', 'q1', 0), ('n', 'p0', 'p1', 1)):
            chains.sort(key=lambda c: (c[key], c[lo]))
            for i in range(len(chains) - 1):
                c, d = chains[i], chains[i + 1]
                if c[key] != d[key] or d[lo] > c[hi]:
                    continue
                o0, o1 = d[lo], min(c[hi], d[hi])
                inside = lambda ch: sum(1 for pt in ch['pts'] if o0 - ANCHOR < pt[x] <= o1)
                win, lose = (c, d) if inside(c) >= inside(d) else (d, c)
                left = [pt for pt in lose['pts'] if pt[x] + ANCHOR - 1 < o0]
                right = [pt for pt in lose['pts'] if pt[x] > o1]
                pieces = [dict(lose, pts=part) for part in (left, right) if len(part) >= MIN_CHAIN]
                chains = [ch for ch in chains if ch is not lose] + [_span(pc) for pc in pieces]
                changed = True
                break
            if changed:
                break
    return chains


def find_blocks(A, B, ra, rb):
    """Chains of unique anchors from contigs ``ra`` of A into contigs ``rb`` of B.

    Returns {contig of B: [[contig of A, start, end, strand], ...]} in B's order,
    each contig of A divided between its blocks (1-based, closed).
    """
    ra, rb = [n for n in ra if len(A[n]) >= ANCHOR], [m for m in rb if len(B[m]) >= ANCHOR]
    total = sum(len(A[n]) for n in ra)
    if not ra or not rb or not total:
        return {}
    step = max(MIN_STEP, total // MAX_ANCHORS)
    idx = {}
    for n in ra:
        s = A[n]
        for p in range(0, len(s) - ANCHOR + 1, step):
            km = s[p:p + ANCHOR]
            if 'N' in km:
                continue
            for key, st in ((km, '+'), (rc(km), '-')):
                idx[key] = None if key in idx else (n, p, st)
    hits = defaultdict(list)
    scan_b = list(B) if sum(len(x) for x in B.values()) <= FULL_SCAN else rb
    searched = set(rb)
    for m in scan_b:
        s, get = B[m], idx.get
        for q in range(len(s) - ANCHOR + 1):
            h = get(s[q:q + ANCHOR])
            if h:
                hits[(h[0], h[1])].append((m, q, h[2]))
    hits = {k: v[0] for k, v in hits.items() if len(v) == 1 and v[0][0] in searched}
    if not hits:
        return {}
    want = {}
    for n, p in hits:
        km = A[n][p:p + ANCHOR]
        want[km] = 0; want[rc(km)] = 0
    scan_a = list(A) if sum(len(x) for x in A.values()) <= FULL_SCAN else ra
    for n in scan_a:
        s, w = A[n], want
        for q in range(len(s) - ANCHOR + 1):
            k = s[q:q + ANCHOR]
            if k in w:
                w[k] += 1
    by = defaultdict(list)
    for (n, p), (m, q, st) in hits.items():
        km = A[n][p:p + ANCHOR]
        if want[km] + (want[rc(km)] if rc(km) != km else 0) == 1:
            by[(m, n, st)].append((q, p))
    chains = []
    for (m, n, st), pts in by.items():
        pts.sort()
        open_ = []
        for q, p in pts:
            best = None
            for ch in open_:
                q0, p0 = ch['pts'][-1]
                dq, dp = q - q0, (p - p0) if st == '+' else (p0 - p)
                if dp > 0 and abs(dq - dp) <= CHAIN_GAP and (best is None or abs(dq - dp) < best[0]):
                    best = (abs(dq - dp), ch)
            if best:
                best[1]['pts'].append((q, p))
            else:
                open_.append({'m': m, 'n': n, 'st': st, 'pts': [(q, p)]})
            keep = []
            for ch in open_:
                if q - ch['pts'][-1][0] > OPEN_SPAN:
                    chains.append(ch)
                else:
                    keep.append(ch)
            open_ = keep
        chains += open_
    chains = _disjoint([c for c in chains if len(c['pts']) >= MIN_CHAIN])
    # each contig of A is divided between its chains where their exact matches end
    per_a = defaultdict(list)
    for c in chains:
        per_a[c['n']].append(c)
    for n, cs in per_a.items():
        cs.sort(key=lambda c: c['p0'])
        for c in cs:
            q, p = max(c['pts'], key=lambda x: x[1])          # rightmost anchor in A
            c['ext_hi'] = c['p1'] + _extend(A, B, n, c['m'], c['st'], p, q)
            q, p = min(c['pts'], key=lambda x: x[1])          # leftmost
            c['ext_lo'] = c['p0'] - _extend(A, B, n, c['m'], c['st'], p, q, right=False)
        for i, c in enumerate(cs):
            # bases that two contigs of B both hold (the ends a draft assembler repeats) belong to both blocks;
            # neighbours in one contig of B share none, or the frame would hold them twice
            prev = cs[i - 1] if i else None
            c['a0'] = 0 if not prev else prev['a1'] + 1
            if prev and prev['m'] != c['m'] and prev['a1'] + 1 - max(c['ext_lo'], prev['a0'] + 1) >= MIN_SHARED:
                c['a0'] = max(c['ext_lo'], prev['a0'] + 1)
            if i == len(cs) - 1:
                c['a1'] = len(A[n]) - 1
            else:
                nxt = cs[i + 1]
                c['a1'] = max(c['p1'], min(c['ext_hi'], nxt['p0'] - 1))
                if nxt['m'] != c['m'] and min(c['ext_hi'], nxt['p1']) - c['a1'] >= MIN_SHARED:
                    c['a1'] = min(c['ext_hi'], nxt['p1'])
    frames = defaultdict(list)
    for c in sorted(chains, key=lambda c: (c['m'], c['q0'])):
        frames[c['m']].append([c['n'], c['a0'] + 1, c['a1'] + 1, c['st']])
    return dict(frames)
