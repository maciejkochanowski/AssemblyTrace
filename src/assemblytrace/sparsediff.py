"""Alignment-free diff of near-identical sequences and discriminating k-mers.

Assembly versions produced by polishing or manual curation differ at a few
hundred to a few thousand sites in genomes of tens of megabases. Whole-genome
alignment is unnecessary for such pairs: the walk compares the sequences in
large blocks, resolves a divergent stretch locally and resynchronises on the
next shared anchor (an exact 40-mer). Memory stays linear in the anchor
search window, not in the genome, and no external aligner is needed on any
platform.

A stretch with no shared anchor within the window (a rebuilt satellite or rDNA
array, a large insertion) is crossed by probing anchors further ahead that
occur once in each sequence near the probe; the stretch between the last
anchor and the next one becomes a single replacement event marked
``stretch``, so the events still turn the first sequence into the second
exactly. Only when no such anchor exists is the rest of the contig reported
unresolved.

Events use the AssemblyTrace coordinate convention: SNV and DEL positions are
1-based in the first sequence; INS positions name the base after which the
insertion occurs (0 = before the first base). ``alt_pos`` is the matching
1-based coordinate in the second sequence (for DEL, the base before the
deleted span). Indels are left-aligned.
"""
from __future__ import annotations

import bisect
from .localmatch import local_opcodes

from .core import _TRANS

K_DEFAULT = 31
ANCHOR = 40            # exact match length that re-synchronises the walk
NEAR = 512             # cheap search radius before indexing
WINDOW = 1 << 17       # indexed search radius; beyond it the stretch is unresolved
LOCAL = 4096           # difflib is used only for divergent stretches up to this size


def common_prefix(a: str, b: str) -> int:
    n = min(len(a), len(b))
    lo = 0
    chunk = 1 << 20
    while chunk >= 16:
        while lo + chunk <= n and a[lo:lo + chunk] == b[lo:lo + chunk]:
            lo += chunk
        chunk >>= 2
    while lo < n and a[lo] == b[lo]:
        lo += 1
    return lo


def _match_len(a: str, i: int, b: str, j: int, n: int) -> int:
    """Length of the common prefix of a[i:i+n] and b[j:j+n], copying only the probed blocks."""
    lo, step = 0, 64
    while lo < n:
        s = min(step, n - lo)
        if a[i + lo:i + lo + s] != b[j + lo:j + lo + s]:
            break
        lo += s
        step = min(step * 2, 1 << 20)
    else:
        return n
    hi = lo + s
    while hi - lo > 16:
        mid = (lo + hi) // 2
        if a[i + lo:i + mid] == b[j + lo:j + mid]:
            lo = mid
        else:
            hi = mid
    while lo < hi and a[i + lo] == b[j + lo]:
        lo += 1
    return lo


def common_suffix(a: str, b: str, limit: int) -> int:
    n = min(len(a), len(b), limit)
    lo = 0
    chunk = 1 << 20
    while chunk >= 16:
        while lo + chunk <= n and a[len(a) - lo - chunk:len(a) - lo] == b[len(b) - lo - chunk:len(b) - lo]:
            lo += chunk
        chunk >>= 2
    while lo < n and a[len(a) - lo - 1] == b[len(b) - lo - 1]:
        lo += 1
    return lo


def _spans(e):
    """0-based half-open spans of an event in a and in b."""
    if e['type'] == 'INS':
        sa = e['ref_pos']; sb = e['alt_pos'] - 1
    elif e['type'] == 'DEL':
        sa = e['ref_pos'] - 1; sb = e['alt_pos']
    else:
        sa = e['ref_pos'] - 1; sb = e['alt_pos'] - 1
    return sa, sa + len(e['ref']), sb, sb + len(e['alt'])


def _event(contig, sa, sb, ref, alt):
    if not ref:
        return {'contig': contig, 'type': 'INS', 'ref_pos': sa, 'alt_pos': sb + 1, 'ref': '', 'alt': alt}
    if not alt:
        return {'contig': contig, 'type': 'DEL', 'ref_pos': sa + 1, 'alt_pos': sb, 'ref': ref, 'alt': ''}
    kind = 'SNV' if len(ref) == len(alt) == 1 else 'COMPLEX'
    return {'contig': contig, 'type': kind, 'ref_pos': sa + 1, 'alt_pos': sb + 1, 'ref': ref, 'alt': alt}


def _emit(events, contig, kind, a_pos, b_pos, ref, alt):
    """Append an event; one touching the previous one where either is an indel is merged with it.

    Two touching edits with an empty side (an insertion next to a deletion, two
    deletions in a row after left alignment) would leave the order of their
    reversal undefined, so they become one event.
    """
    e = {'contig': contig, 'type': kind, 'ref_pos': a_pos, 'alt_pos': b_pos, 'ref': ref, 'alt': alt}
    if events and events[-1]['contig'] == contig:
        last = events[-1]
        la0, la1, lb0, lb1 = _spans(last)
        ea0, ea1, eb0, eb1 = _spans(e)
        indel = last['type'] in ('INS', 'DEL') or kind in ('INS', 'DEL')
        if indel and ea0 == la1 and eb0 == lb1:
            events[-1] = _event(contig, la0, lb0, last['ref'] + ref, last['alt'] + alt)
            return
    events.append(e)


def _bound(events, contig):
    """End, in a and in b, of the last event of this contig: left alignment must not cross it."""
    if events and events[-1]['contig'] == contig:
        _, ea, _, eb = _spans(events[-1])
        return ea, eb
    return 0, 0


def _left_align(a, b, i, j, ref, alt, bound=(0, 0)):
    """Shift an indel left through a repeat; i, j are 0-based starts in a and b; never past ``bound``."""
    if ref and alt:
        return i, j, ref, alt
    allele = ref or alt
    while i > bound[0] and j > bound[1] and a[i - 1] == b[j - 1] == allele[-1]:
        i -= 1; j -= 1
        allele = allele[-1] + allele[:-1]
    return (i, j, allele, '') if ref else (i, j, '', allele)


def _local_events(events, contig, a, b, i, ia, j, jb):
    """Events for the divergent stretch a[i:ia] versus b[j:jb]."""
    ra, rb = a[i:ia], b[j:jb]
    p = common_prefix(ra, rb)
    ra, rb, i, j = ra[p:], rb[p:], i + p, j + p
    s = common_suffix(ra, rb, min(len(ra), len(rb)))
    if s:
        ra, rb = ra[:-s], rb[:-s]
    if not ra and not rb:
        return
    if len(ra) + len(rb) > LOCAL:
        if not ra:                                   # pure insertion: after base i of a
            _emit(events, contig, 'INS', i, j + 1, '', rb)
        elif not rb:                                 # pure deletion: alt_pos is the base before the gap in b
            _emit(events, contig, 'DEL', i + 1, j, ra, '')
        else:
            e = _as_inversion(_event(contig, i, j, ra, rb), a, b, events, contig)
            if e.get('inversion'):
                events.append(e)
            else:
                _emit(events, contig, 'COMPLEX', i + 1, j + 1, ra, rb)
        return
    ops = local_opcodes(ra, rb) if (ra and rb) else \
        [('replace', 0, len(ra), 0, len(rb))]
    for tag, i1, i2, j1, j2 in ops:
        if tag == 'equal':
            continue
        ref, alt = ra[i1:i2], rb[j1:j2]
        q = common_prefix(ref, alt)
        ref, alt, x, y = ref[q:], alt[q:], i + i1 + q, j + j1 + q
        t = common_suffix(ref, alt, min(len(ref), len(alt)))
        if t:
            ref, alt = ref[:-t], alt[:-t]
        if not ref and not alt:
            continue
        if len(ref) == len(alt):
            for off, (u, v) in enumerate(zip(ref, alt)):
                if u != v:
                    _emit(events, contig, 'SNV', x + off + 1, y + off + 1, u, v)
        elif not ref or not alt:
            x, y, ref, alt = _left_align(a, b, x, y, ref, alt, _bound(events, contig))
            if not ref:
                _emit(events, contig, 'INS', x, y + 1, '', alt)
            else:
                _emit(events, contig, 'DEL', x + 1, y, ref, '')
        else:
            _emit(events, contig, 'COMPLEX', x + 1, y + 1, ref, alt)


MIN_INVERSION = 50     # shortest replaced span tested for being an exact inversion
INVERSION_FLANK = 64   # bases of identical flank an inversion may extend over (trimmed as common prefix/suffix)
STRETCH_MAX = 1 << 24  # beyond this many bases, a remainder without anchor is reported unresolved, not replaced
STRETCH_SHARE = 0.5    # nor when it is most of the contig (two unrelated sequences), unless it is an exact inversion


def _as_inversion(e, a, b, events, contig):
    """The event re-expressed as an exact inversion when B's allele is A's reverse complement.

    The walk trims bases the two sides share at either end, and an inverted
    segment and its reverse complement often share a few; the test therefore
    extends the replaced span over up to INVERSION_FLANK identical bases on
    each side (never into the previous event). The extended event replaces the
    same bases by the same bases, so B is rebuilt exactly as before; lift can
    then carry features inside it, mirrored onto the other strand.
    """
    ref, alt = e['ref'], e['alt']
    if len(ref) != len(alt) or len(ref) < MIN_INVERSION:
        return e
    sa = e['ref_pos'] - 1; sb = e['alt_pos'] - 1; ea = sa + len(ref); eb = sb + len(alt)
    bound_a, bound_b = _bound(events, contig)
    for p in range(0, INVERSION_FLANK + 1):
        if p and (sa - p < bound_a or sb - p < bound_b or a[sa - p] != b[sb - p]):
            break
        for q in range(0, INVERSION_FLANK + 1):
            if q and (ea + q > len(a) or eb + q > len(b) or a[ea + q - 1] != b[eb + q - 1]):
                break
            x0, x1, y0 = sa - p, ea + q, sb - p
            if b[y0] != a[x1 - 1].translate(_TRANS) or b[y0 + (x1 - x0) - 1] != a[x0].translate(_TRANS):
                continue
            seg = a[x0:x1]
            if seg.translate(_TRANS)[::-1] == b[y0:y0 + (x1 - x0)]:
                out = _event(contig, x0, y0, seg, b[y0:y0 + (x1 - x0)])
                out['inversion'] = True
                if e.get('stretch'):
                    out['stretch'] = True
                return out
    return e


TRUST = 512            # an anchor whose exact match runs this far is not second-guessed
RESCUE = 32768          # radius, in both sequences, searched for an anchor with a longer exact match
RESCUE_SKIP = 256      # a rescue is an indel: at most this many bases skipped on its shorter side
MATCH_CAP = 1 << 14    # exact matches are measured up to this length
MAX_HITS = 64          # anchor k-mers with more copies in the radius are skipped there


def _rescue(a, b, i, j, end_a, end_b, q0):
    """Anchor within RESCUE whose exact match is longest, if it is far longer than q0.

    Inside a tandem array, one unit inserted or deleted lets every unit be
    aligned with its neighbour at a small cost per unit: the cheapest anchor
    then follows the old diagonal and turns the indel into the differences
    between units, thousands of them along the array. Only the true diagonal
    is followed by a long exact match, so where the cheapest anchor's match
    is short, an anchor nearby with a match several times longer is taken.
    The jump must be an indel: on its shorter side it skips at most
    RESCUE_SKIP bases, else a stretch of ordinary small differences would be
    jumped over and reported as one replacement.
    """
    hi_a, hi_b = min(end_a, i + RESCUE + ANCHOR), min(end_b, j + RESCUE + ANCHOR)
    index = {}
    for t in range(i, hi_a - ANCHOR + 1):
        index.setdefault(a[t:t + ANCHOR], []).append(t)
    best, seen = None, set()
    for d in range(j, hi_b - ANCHOR + 1):
        hits = index.get(b[d:d + ANCHOR])
        if not hits or len(hits) > MAX_HITS:
            continue
        for pos in hits:
            k = pos - d
            if k in seen or min(pos - i, d - j) > RESCUE_SKIP:
                continue
            seen.add(k)
            q = ANCHOR + _match_len(a, pos + ANCHOR, b, d + ANCHOR, min(MATCH_CAP, end_a - pos, end_b - d) - ANCHOR)
            cost = (d - j) + abs(pos - (i + d - j))
            if best is None or q > best[0] or (q == best[0] and cost < best[1]):
                best = (q, cost, pos, d)
    if best is not None and best[0] >= max(TRUST, 4 * q0):
        return best[2], best[3]
    return None


RESYNC_STEPS = 32       # probes between two distances when narrowing down where the sequences agree again
RESYNC_SHIFTS = 8       # probe k-mers tried at each distance (a repeated or N-containing one is skipped)


def _unique_pair(a, b, p, lo_a, hi_a, lo_b, hi_b):
    """(p, position in b) when the ANCHOR-mer at a[p] occurs once in a[lo_a:hi_a] and once in b[lo_b:hi_b]."""
    kmer = a[p:p + ANCHOR]
    if len(kmer) < ANCHOR or 'N' in kmer:
        return None
    if a.find(kmer, lo_a, hi_a) != p or a.find(kmer, p + 1, hi_a) != -1:
        return None
    q = b.find(kmer, lo_b, hi_b)
    if q == -1 or b.find(kmer, q + 1, hi_b) != -1:
        return None
    return p, q


def _probe(a, b, i, j, end_a, end_b, d):
    """A unique shared anchor about d bases past (i, j), searched over d + WINDOW either way in b."""
    reach = d + WINDOW
    for t in range(RESYNC_SHIFTS):
        p = i + d + t * 997
        if p + ANCHOR > end_a:
            return None
        hit = _unique_pair(a, b, p, max(i, p - reach), min(end_a, p + reach),
                           max(j, j + d - reach), min(end_b, j + d + reach + ANCHOR))
        if hit:
            return hit
    return None


def _resync(a, b, i, j, end_a, end_b):
    """The nearest anchor past a stretch with no shared anchor within WINDOW, or None.

    Anchors are probed at distances doubling from WINDOW; once one is found, the
    gap to the last distance without one is searched in RESYNC_STEPS steps, so the
    replaced stretch is at most a few percent longer than the divergence.
    """
    prev, d, hit = 0, WINDOW, None
    while i + d + ANCHOR <= end_a:
        hit = _probe(a, b, i, j, end_a, end_b, d)
        if hit:
            break
        prev, d = d, d * 2
    else:
        hit = _probe(a, b, i, j, end_a, end_b, max(0, end_a - i - ANCHOR - RESYNC_SHIFTS * 997))
        if hit is None:
            return None
        d = hit[0] - i
    step = max(ANCHOR, (d - prev) // RESYNC_STEPS)
    for x in range(prev + step, d, step):
        near = _probe(a, b, i, j, end_a, end_b, x)
        if near and near[0] < hit[0] and near[1] >= j:
            return near
    return hit


def _back_match(a, i, ia, b, j, jb):
    """Length of the common suffix of a[i:ia] and b[j:jb]."""
    n = min(ia - i, jb - j)
    lo, step = 0, 64
    while lo < n:
        s_ = min(step, n - lo)
        if a[ia - lo - s_:ia - lo] != b[jb - lo - s_:jb - lo]:
            break
        lo += s_
        step = min(step * 2, 1 << 20)
    else:
        return n
    while lo < n and a[ia - lo - 1] == b[jb - lo - 1]:
        lo += 1
    return lo


def _anchor(a, b, i, j, end_a, end_b):
    """Next shared ANCHOR-mer after a divergence, chosen to minimise the implied edit.

    A candidate is a position d >= j in b whose ANCHOR-mer occurs in a at pos >= i.
    Its cost is (d - j) + |pos - diag|, where diag = i + (d - j) is the position the
    anchor would have without any indel: skipping bases of b plus the length of the
    implied indel. The search stops once d - j alone exceeds the best cost, so the
    anchor is the cheapest one; an occurrence of the same k-mer in a repeat copy far
    off the diagonal is never preferred to a nearby one. Near the diagonal, substring
    search is used; for indels longer than NEAR, an index of a WINDOW of a.
    Where the cheapest anchor's exact match is short and its k-mer has
    another copy within RESCUE (a repeat), an anchor nearby with a far longer
    match is preferred (``_rescue``).
    """
    first = _cheapest(a, b, i, j, end_a, end_b)
    if first is None:
        return None
    n = min(MATCH_CAP, end_a - first[0], end_b - first[1])
    q0 = _match_len(a, first[0], b, first[1], n)
    if q0 >= min(TRUST, n):
        return first
    probe = b[first[1]:first[1] + ANCHOR]          # only an anchor with another copy nearby is ambiguous
    lo = max(0, first[0] - RESCUE)
    if a.find(probe, lo, first[0] + ANCHOR - 1) == -1 and a.find(probe, first[0] + 1, first[0] + RESCUE + ANCHOR) == -1:
        return first
    return _rescue(a, b, i, j, end_a, end_b, q0) or first


def _cheapest(a, b, i, j, end_a, end_b):
    """Cheapest anchor (pos in a, d in b)."""
    best = None
    for d in range(j, min(end_b, j + NEAR) - ANCHOR + 1):
        if best is not None and d - j >= best[0]:
            break
        probe = b[d:d + ANCHOR]
        diag = i + (d - j)
        tol = NEAR if best is None else best[0] - (d - j)
        lo, hi = max(i, diag - tol), min(end_a, diag + tol + ANCHOR)
        pos = a.find(probe, lo, hi)
        while pos != -1:
            cost = (d - j) + abs(pos - diag)
            if best is None or cost < best[0]:
                best = (cost, pos, d)
            if pos >= diag:
                break
            pos = a.find(probe, pos + 1, hi)
    if best is not None:
        return best[1], best[2]
    hi_a = min(end_a, i + WINDOW)
    index = {}
    seg = a[i:hi_a]
    for t in range(len(seg) - ANCHOR + 1):
        index.setdefault(seg[t:t + ANCHOR], []).append(t + i)
    for d in range(j, min(end_b, j + WINDOW) - ANCHOR + 1):
        if best is not None and d - j >= best[0]:
            break
        hits = index.get(b[d:d + ANCHOR])
        if hits:
            diag = i + (d - j)
            pos = min(hits, key=lambda x: abs(x - diag))
            cost = (d - j) + abs(pos - diag)
            if best is None or cost < best[0]:
                best = (cost, pos, d)
    return None if best is None else (best[1], best[2])


def diff_sequences(a: str, b: str, contig: str = '') -> dict:
    """Return events turning ``a`` into ``b`` plus an unresolved record if any."""
    a, b = a.upper(), b.upper()
    events = []
    if a == b:
        return {'events': events, 'unresolved': None, 'compared_bases': len(a)}
    p = common_prefix(a, b)
    s = common_suffix(a, b, min(len(a), len(b)) - p)
    i, j = p, p
    end_a, end_b = len(a) - s, len(b) - s
    unresolved = None
    while i < end_a or j < end_b:
        if i >= end_a or j >= end_b:
            _local_events(events, contig, a, b, i, end_a, j, end_b)
            break
        hit = _anchor(a, b, i, j, end_a, end_b)
        if hit is None:
            if (end_a - i) + (end_b - j) <= LOCAL:
                _local_events(events, contig, a, b, i, end_a, j, end_b)
                break
            far = _resync(a, b, i, j, end_a, end_b)
            if far is None:
                # No shared anchor before the common suffix: the rest up to it is one replacement, which
                # still rebuilds B exactly (an inversion, a novel or rebuilt sequence at the end of a contig).
                rest = (end_a - i) + (end_b - j)
                e = _event(contig, i, j, a[i:end_a], b[j:end_b]) if rest <= STRETCH_MAX else None
                if e is not None:
                    e['stretch'] = True
                    e = _as_inversion(e, a, b, events, contig)
                if e is not None and (e.get('inversion') or rest <= STRETCH_SHARE * (len(a) + len(b))):
                    events.append(e)
                    break
                unresolved = {'contig': contig, 'ref_pos': i + 1, 'alt_pos': j + 1,
                              'reason': 'divergence_exceeds_window',
                              'remaining_a': end_a - i, 'remaining_b': end_b - j}
                break
            ia, jb = far
            back = _back_match(a, i, ia, b, j, jb)          # the replacement ends where the sequences start to agree
            if ia - back > i or jb - back > j:
                e = _event(contig, i, j, a[i:ia - back], b[j:jb - back])
                e['stretch'] = True
                events.append(_as_inversion(e, a, b, events, contig))
            i, j = ia, jb
            continue
        ia, jb = hit
        _local_events(events, contig, a, b, i, ia, j, jb)
        q = _match_len(a, ia, b, jb, min(end_a - ia, end_b - jb))
        i, j = ia + q, jb + q
    return {'events': _refine(events, a, b, contig), 'unresolved': unresolved, 'compared_bases': len(a)}


# ------------------------------------------------------------------ parsimony of clustered events

REFINE_TRIGGER = 50     # a cluster is re-aligned when one of its events replaces at least this many bases
REFINE_GAP = 2000       # events closer than this form one cluster
REFINE_MAX = 20000      # largest cluster span (each side) re-aligned
REFINE_BAND = 48        # band of the alignment around the diagonal shift
REFINE_IDENTITY = 0.8   # a re-alignment matching fewer of the span's bases is of unrelated sequence (random: about 0.6)


GAP_OPEN, GAP_EXTEND = 4.0, 0.1   # affine costs used to choose between descriptions of one span


def _cost(e):
    return max(len(e['ref']), len(e['alt']), 1)


def _affine(e):
    """Affine cost of an event: mismatched bases, plus a gap opened for any length difference."""
    r, a = len(e['ref']), len(e['alt'])
    d = abs(r - a)
    return min(r, a) + (GAP_OPEN + GAP_EXTEND * d if d else 0.0)


REFINE_CELLS = 4_000_000   # largest alignment matrix (band cells) computed


def _banded_ops(x, y, band):
    """Affine-gap edit script of x into y (list of '=', 'X', 'I', 'D') and its cost, or None.

    Gotoh's three-state recursion (mismatch 1, gap GAP_OPEN + GAP_EXTEND per base) within a band around the
    diagonal shift; a gap is opened once and extended, so an insertion in a repeat stays one event rather than
    interleaved single bases. Directions are kept as bytes. None when the band would exceed REFINE_CELLS or
    the path leaves it.
    """
    n, m = len(x), len(y)
    k = m - n
    lo, hi = min(0, k) - band, max(0, k) + band
    width = hi - lo + 1
    if (n + 1) * width > REFINE_CELLS:
        return None
    INF = float('inf')
    go, ge = GAP_OPEN + GAP_EXTEND, GAP_EXTEND
    # state 0: last op diagonal; 1: deletion (x consumed); 2: insertion (y consumed)
    M = [INF] * width; D = [INF] * width; I = [INF] * width
    t0 = -lo
    if 0 <= t0 < width:
        M[t0] = 0.0
    for t in range(t0 + 1, width):             # row 0: insertions only
        j = t + lo
        if 0 < j <= m:
            I[t] = GAP_OPEN + GAP_EXTEND * j
    tb = [(bytearray(width), bytearray(width), bytearray(width))]
    for i in range(1, n + 1):
        M2 = [INF] * width; D2 = [INF] * width; I2 = [INF] * width
        bm, bd, bi = bytearray(width), bytearray(width), bytearray(width)
        xi = x[i - 1]
        for t in range(width):
            j = i + lo + t
            if j < 0 or j > m:
                continue
            if j >= 1:                                         # diagonal from (i-1, j-1): offset t in the previous row
                pm, pd, pi = M[t], D[t], I[t]
                best, src = pm, 0
                if pd < best:
                    best, src = pd, 1
                if pi < best:
                    best, src = pi, 2
                if best < INF:
                    M2[t] = best + (xi != y[j - 1]); bm[t] = src
            if t + 1 < width:                                  # deletion from (i-1, j): offset t + 1
                om, od, oi = M[t + 1] + go, D[t + 1] + ge, I[t + 1] + go
                best, src = om, 0
                if od < best:
                    best, src = od, 1
                if oi < best:
                    best, src = oi, 2
                D2[t] = best; bd[t] = src
            if t >= 1 and j >= 1:                              # insertion from (i, j-1): offset t - 1, this row
                om, od, oi = M2[t - 1] + go, D2[t - 1] + go, I2[t - 1] + ge
                best, src = om, 0
                if od < best:
                    best, src = od, 1
                if oi < best:
                    best, src = oi, 2
                I2[t] = best; bi[t] = src
        tb.append((bm, bd, bi)); M, D, I = M2, D2, I2
    tm = m - n - lo
    if not (0 <= tm < width):
        return None
    ends = (M[tm], D[tm], I[tm])
    cost = min(ends)
    if cost == INF:
        return None
    state = ends.index(cost)
    ops, i, j = [], n, m
    while i > 0 or j > 0:
        t = j - i - lo
        if i == 0:
            ops.append('I'); j -= 1; continue
        bm, bd, bi = tb[i]
        if state == 0:
            if j == 0:
                return None
            ops.append('=' if x[i - 1] == y[j - 1] else 'X'); state = bm[t]; i -= 1; j -= 1
        elif state == 1:
            ops.append('D'); state = bd[t]; i -= 1
        else:
            if j == 0:
                return None
            ops.append('I'); state = bi[t]; j -= 1
    return ops[::-1], cost


def _refine(events, a, b, contig):
    """Clusters of nearby events re-aligned by banded edit distance when that costs fewer edited bases.

    The anchored walk can describe a small change inside a tandem array as a
    whole unit moved plus a replacement (both exact, but hundreds of bases
    where two or three changed). A cluster of events within REFINE_GAP of each
    other that holds an event of at least REFINE_TRIGGER bases (not a stretch or
    an inversion) is re-aligned over its span; the new events are kept only if
    they edit fewer bases, cost less under affine gap costs (open 4, extend 0.1
    per base: a unit inserted in a divergent satellite stays one gap) and
    rebuild the span exactly. An insertion and a deletion of about the same size within
    REFINE_MAX of each other form one cluster: between them the walk followed
    another copy of a repeat.
    """
    if not any(_cost(e) >= REFINE_TRIGGER and not e.get('stretch') and not e.get('inversion') for e in events):
        return events
    # an insertion and deletions of about the same total size a few kb apart (net change of opposite sign): between them
    # the walk followed another copy of a repeat, so everything between them is one cluster
    net = [len(e['alt']) - len(e['ref']) for e in events]
    spans = [_spans(e) for e in events]
    joined = [False] * len(events)              # joined[k]: event k belongs with event k - 1
    for i, d in enumerate(net):
        if abs(d) < REFINE_TRIGGER or events[i].get('stretch') or events[i].get('inversion'):
            continue
        pos, neg = max(d, 0), max(-d, 0)
        for j in range(i + 1, len(events)):
            if spans[j][0] - spans[i][1] > REFINE_MAX or events[j].get('stretch') or events[j].get('inversion'):
                break
            pos += max(net[j], 0); neg += max(-net[j], 0)
            # the opposite change, in one or several events: insertions and deletions nearly cancel
            if net[j] * d < 0 and min(pos, neg) >= REFINE_TRIGGER and abs(pos - neg) <= 0.2 * max(pos, neg):
                for k in range(i + 1, j + 1):
                    joined[k] = True
                break
    # windows: each costly event, or each insertion-deletion detour with everything between, plus neighbouring
    # events within REFINE_GAP; all other events are left as they are
    core = [_cost(e) >= REFINE_TRIGGER and not e.get('stretch') and not e.get('inversion') for e in events]
    groups, k = [], 0
    while k < len(events):
        if not core[k]:
            k += 1; continue
        lo_, hi_ = k, k
        while hi_ + 1 < len(events) and joined[hi_ + 1]:
            hi_ += 1
        groups.append([lo_, hi_]); k = hi_ + 1
    for g in groups:
        while g[0] > 0 and spans[g[0]][0] - spans[g[0] - 1][1] <= REFINE_GAP and not events[g[0] - 1].get('stretch') \
                and not events[g[0] - 1].get('inversion') and spans[g[1]][1] - spans[g[0] - 1][0] <= REFINE_MAX:
            g[0] -= 1
        while g[1] + 1 < len(events) and spans[g[1] + 1][0] - spans[g[1]][1] <= REFINE_GAP \
                and not events[g[1] + 1].get('stretch') and not events[g[1] + 1].get('inversion') \
                and spans[g[1] + 1][1] - spans[g[0]][0] <= REFINE_MAX:
            g[1] += 1
    merged = []
    for g in groups:
        if merged and g[0] <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], g[1])
        else:
            merged.append(list(g))
    clusters, k = [], 0
    for lo_, hi_ in merged:
        clusters += [[(*spans[t], events[t])] for t in range(k, lo_)]
        clusters.append([(*spans[t], events[t]) for t in range(lo_, hi_ + 1)])
        k = hi_ + 1
    clusters += [[(*spans[t], events[t])] for t in range(k, len(events))]
    out = []
    for cl in clusters:
        evs = [x[4] for x in cl]
        if not any(_cost(e) >= REFINE_TRIGGER and not e.get('stretch') and not e.get('inversion') for e in evs):
            out.extend(evs); continue
        sa, sb = cl[0][0], cl[0][2]
        ea, eb = max(x[1] for x in cl), max(x[3] for x in cl)
        if ea - sa > REFINE_MAX or eb - sb > REFINE_MAX:
            out.extend(evs); continue
        x, y = a[sa:ea], b[sb:eb]
        res = _banded_ops(x, y, REFINE_BAND)
        # an alignment that matches few bases describes unrelated sequence, not edits: the span stays replaced
        if res is None or res[1] >= sum(_affine(e) for e in evs) or \
                res[0].count('=') < REFINE_IDENTITY * max(len(x), len(y)):
            out.extend(evs); continue
        new = list(out)
        i = j = 0
        ops = res[0]
        t = 0
        while t < len(ops):
            o = ops[t]
            if o == '=':
                i += 1; j += 1; t += 1; continue
            if o == 'X':
                _emit(new, contig, 'SNV', sa + i + 1, sb + j + 1, x[i], y[j]); i += 1; j += 1; t += 1; continue
            u = t
            while u < len(ops) and ops[u] == o:
                u += 1
            n_ = u - t
            if o == 'D':
                bd = _bound(new, contig)
                xi, yj, ref, alt = _left_align(a, b, sa + i, sb + j, x[i:i + n_], '', (max(bd[0], sa), max(bd[1], sb)))
                _emit(new, contig, 'DEL', xi + 1, yj, ref, '')
                i += n_
            else:
                bd = _bound(new, contig)
                xi, yj, ref, alt = _left_align(a, b, sa + i, sb + j, '', y[j:j + n_], (max(bd[0], sa), max(bd[1], sb)))
                _emit(new, contig, 'INS', xi, yj + 1, '', alt)
                j += n_
            t = u
        added = new[len(out):]
        # the re-aligned events must rebuild the span exactly
        span = list(x)
        for e in sorted(added, key=lambda e: e['ref_pos'] + (0.5 if not e['ref'] else 0), reverse=True):
            if e['ref']:
                k = e['ref_pos'] - 1 - sa
                if k < 0 or ''.join(span[k:k + len(e['ref'])]) != e['ref']:
                    span = None; break
                span[k:k + len(e['ref'])] = list(e['alt'])
            else:
                k = e['ref_pos'] - sa
                if k < 0:
                    span = None; break
                span[k:k] = list(e['alt'])
        # a unit inserted in a divergent satellite is one change even when scattered edits cost fewer bases:
        # the re-alignment is kept only if it does not split the cluster into more events than one extra
        # kept only when cheaper under affine gap costs too: a unit inserted in a divergent satellite stays one
        # gap rather than scattered edits that cost fewer bases
        if span is None or ''.join(span) != y or len(new) < len(out) or new[:len(out)] != out \
                or sum(_affine(e) for e in added) >= sum(_affine(e) for e in evs):
            out.extend(evs)
        else:
            out = new
    return out


# ------------------------------------------------------------------ orientation of circular or reversed contigs

PROBES = 24            # anchor probes used to tell a rotated or reversed contig from a colinear one
COLINEAR_WINDOW = 20000


def rc(seq: str) -> str:
    return seq.translate(_TRANS)[::-1]


def orient(seq: str, t) -> str:
    """A contig in the frame of its partner: reverse complemented if ``t['strand']`` is '-', then rotated."""
    if not t:
        return seq
    s = rc(seq) if t['strand'] == '-' else seq
    off = t['offset'] % len(s) if s else 0
    return s[off:] + s[:off]


def to_frame(p: int, t) -> int:
    """1-based position of A in the oriented frame."""
    if not t:
        return p
    n = t['length']
    q = n - p + 1 if t['strand'] == '-' else p
    return (q - 1 - t['offset']) % n + 1


def from_frame(q: int, t) -> int:
    """1-based position of the oriented frame in A."""
    if not t:
        return q
    n = t['length']
    r = (q - 1 + t['offset']) % n + 1
    return n - r + 1 if t['strand'] == '-' else r


def _unique_find(hay: str, needle: str) -> int:
    i = hay.find(needle)
    return i if i != -1 and hay.find(needle, i + 1) == -1 else -1


def detect_orientation(a: str, b: str):
    """{'strand', 'offset', 'length'} when B is A rotated and/or reverse complemented (with edits), else None.

    A colinear pair is recognised cheaply: an anchor near A's start lies near B's
    start and one near A's end near B's end. Otherwise PROBES anchors spread over
    A that occur once in A are looked up in B on both strands; the strand with
    most unique hits is taken, and the rotation is the offset that the hits share
    (circular difference of positions, within 1% of the length), refined by
    locating B's first unique anchor in A. Fewer than half of the probes hitting
    one strand means the contigs are not two orientations of one sequence.
    """
    n = len(a)
    if n < 4 * ANCHOR or not b:
        return None

    def near(seq_a, x, lo, hi):
        km = seq_a[x:x + ANCHOR]
        return 'N' not in km and b.find(km, max(0, lo), min(len(b), hi)) != -1
    if any(near(a, x, 0, x + COLINEAR_WINDOW) for x in (0, 200, 1000, 3000) if x + ANCHOR <= n) and \
            any(near(a, n - ANCHOR - x, len(b) - x - COLINEAR_WINDOW, len(b)) for x in (0, 200, 1000, 3000) if n - ANCHOR - x >= 0):
        return None
    best = None
    for strand in ('+', '-'):
        s = a if strand == '+' else rc(a)
        hits = []
        for t in range(PROBES):
            p = (n - ANCHOR) * t // PROBES
            for shift in range(0, 2000, 97):
                km = s[p + shift:p + shift + ANCHOR]
                if len(km) < ANCHOR or 'N' in km or _unique_find(s, km) == -1:
                    continue
                h = _unique_find(b, km)
                if h != -1:
                    hits.append((p + shift, h))
                break
        if best is None or len(hits) > len(best[1]):
            best = (strand, hits, s)
    strand, hits, s = best
    if len(hits) < PROBES // 2:
        return None
    offs = sorted((p - h) % n for p, h in hits)
    tol = max(ANCHOR, n // 100)
    cluster = max((sum(1 for y in offs if min(abs(y - x), n - abs(y - x)) <= tol), x) for x in offs)
    if cluster[0] < len(hits) // 2:
        return None
    off = cluster[1]
    for x in range(0, min(len(b) - ANCHOR, 5000)):
        km = b[x:x + ANCHOR]
        if 'N' in km:
            continue
        y = _unique_find(s, km)
        if y != -1:
            cand = (y - x) % n
            if min(abs(cand - off), n - abs(cand - off)) <= tol:
                off = cand
            break
    if strand == '+' and min(off, n - off) <= COLINEAR_WINDOW:
        return None
    return {'strand': strand, 'offset': int(off), 'length': n}


def liftover(events):
    """Map 1-based positions in A to positions in B through the event list.

    The returned function gives None for a position inside a deleted or
    replaced span; positions after an event are shifted by the cumulative
    indel size.
    """
    shifts = []
    for e in events:
        if e['type'] == 'INS':
            shifts.append((e['ref_pos'], 0, len(e['alt'])))
        elif e['type'] == 'DEL':
            shifts.append((e['ref_pos'], len(e['ref']), -len(e['ref'])))
        elif e['type'] == 'COMPLEX':
            shifts.append((e['ref_pos'], len(e['ref']), len(e['alt']) - len(e['ref'])))
    shifts.sort()
    thresholds, cumulative = [], [0]
    for start, span, d in shifts:
        thresholds.append(start if span == 0 else start + span - 1)
        cumulative.append(cumulative[-1] + d)

    def pos_b(pos_a: int):
        i = bisect.bisect_left(thresholds, pos_a)      # shifts wholly before pos_a
        if i < len(shifts):
            start, span, _ = shifts[i]
            if span and start <= pos_a:                 # inside a deleted or replaced span
                return None
        return pos_a + cumulative[i]
    return pos_b


def reverse_events(events):
    """Events turning B into A, in the same coordinate convention."""
    swap = {'INS': 'DEL', 'DEL': 'INS'}
    out = []
    for e in events:
        r = {'contig': e.get('contig_b', e['contig']), 'contig_b': e['contig'], 'type': swap.get(e['type'], e['type']),
             'ref_pos': e['alt_pos'], 'alt_pos': e['ref_pos'], 'ref': e['alt'], 'alt': e['ref']}
        for flag in ('stretch', 'inversion'):
            if e.get(flag):
                r[flag] = True
        out.append(r)
    return out


def canonical(kmer: str) -> str:
    rc = kmer.translate(_TRANS)[::-1]
    return kmer if kmer <= rc else rc


def event_kmers(seq: str, pos: int, span: int, k: int = K_DEFAULT) -> set:
    """Canonical k-mers overlapping a 1-based span of ``span`` bases.

    ``span`` of 0 means the junction after base ``pos`` (0 = before the first
    base): every k-mer that straddles that junction is returned.
    """
    if span:
        first = pos - 1
        last = first + span - 1
        lo, hi = max(0, last - k + 1), min(len(seq) - k, first)
    else:
        lo, hi = max(0, pos - k + 1), min(len(seq) - k, pos - 1)
    out = set()
    for start in range(lo, hi + 1):
        kmer = seq[start:start + k]
        if len(kmer) == k and 'N' not in kmer:
            out.add(canonical(kmer))
    return out


def discriminating_kmers(a: str, b: str, events, k: int = K_DEFAULT) -> list:
    """Per event, the canonical k-mers specific to A and to B at that site."""
    a, b = a.upper(), b.upper()
    out = []
    for idx, e in enumerate(events):
        if e.get('stretch'):                       # a replaced stretch is not a site: no panel
            out.append({'event': idx, 'kmers_a': [], 'kmers_b': []})
            continue
        if e['type'] == 'INS':
            ka = event_kmers(a, e['ref_pos'], 0, k)
            kb = event_kmers(b, e['alt_pos'], len(e['alt']), k)
        elif e['type'] == 'DEL':
            ka = event_kmers(a, e['ref_pos'], len(e['ref']), k)
            kb = event_kmers(b, e['alt_pos'], 0, k)
        else:
            ka = event_kmers(a, e['ref_pos'], len(e['ref']), k)
            kb = event_kmers(b, e['alt_pos'], len(e['alt']), k)
        shared = ka & kb
        out.append({'event': idx, 'kmers_a': sorted(ka - shared), 'kmers_b': sorted(kb - shared)})
    return out
