"""What the sequences of assembly versions say about their lineage (validation protocol, lineage).

The pairwise diffs of a project describe each version as edits of every other.
Two diffs can write the same change differently (one deletion of four bases or
four nearby edits in a repeat), so edits are compared as haplotypes, not as
records: the edits of all versions against one pivot version are gathered into
windows of the pivot whose ends lie outside every edit, and a version's state in
a window is the pivot's bases there with the version's own edits applied (the
edits rebuild every paired contig exactly; ``lin_check``).

``carry(R, Y, Z)``: where Y differs from R, how often Z holds Y's bases, R's bases
or a third string. If Z were made from Y, Z would hold R's bases only where it
undid Y; if Z and Y were made from R side by side, wherever Z's step did not
repeat Y's change. On the development projects (all versions polished from one
draft) side-by-side versions return to the draft in 0 to 5% of the windows the
other changed, while in the C. elegans chain each version returns 14 to 25% of
its parent's changes to the grandparent's bases: the statistic points the wrong
way, and AssemblyTrace takes no lineage from sequence similarity.
"""
from __future__ import annotations

import bisect
from collections import defaultdict

from assemblytrace.sparsediff import reverse_events, _spans

PAD = 10                 # bases of the pivot around every edit before windows are merged


def _pair(graph_pairs, a, b):
    for p in graph_pairs:
        if p['a'] == a and p['b'] == b:
            return p, False
        if p['a'] == b and p['b'] == a:
            return p, True
    return None, False


def edits_on_pivot(pairs, pivot, other, pivot_contigs):
    """Edits turning the pivot into ``other`` as 0-based spans of the pivot, per pivot contig, and the pivot
    contigs whose state in ``other`` is unknown (unpaired, unresolved, or compared through a transformed frame)."""
    p, inverted = _pair(pairs, pivot, other)
    if p is None:
        return {}, set(pivot_contigs)
    missing = set()
    if not inverted:
        events = p['events']
        missing |= set(p['unmatched_a'])
        missing |= {u['contig'] for u in p['unresolved'] if 'contig' in u}
        for fid, fr in (p.get('frames') or {}).items():          # pivot contig read through a frame: skip it
            missing |= {b[0] for b in fr['blocks']}
            missing.add(fid)
        get_contig = lambda e: e['contig']
    else:
        events = reverse_events(p['events'])                    # the pivot is the second side: never transformed
        missing |= set(p['unmatched_b'])
        missing |= {u.get('contig_b', u.get('contig')) for u in p['unresolved']}
        get_contig = lambda e: e['contig']
    by = defaultdict(list)
    for e in events:
        c = get_contig(e)
        if c in missing or c not in pivot_contigs:
            continue
        sa, ea, _, _ = _spans(e)
        by[c].append((sa, ea, e['alt']))
    for c in by:
        by[c].sort()
    return by, missing & set(pivot_contigs)


def site_matrix(pairs, ids, pivot, P):
    """Windows and the state of every version in each.

    ``P``: pivot contigs {name: sequence}. Returns (windows, states): windows as (contig, start, end), 0-based
    half-open on the pivot; states[i][j] is an integer code of version ids[j] in window i (equal codes, equal
    bases), or -1 where the version's state is unknown.
    """
    edits, missing = {}, {}
    for v in ids:
        if v == pivot:
            edits[v], missing[v] = {}, set()
        else:
            edits[v], missing[v] = edits_on_pivot(pairs, pivot, v, P)
    windows = []
    for c in P:
        iv = sorted((max(0, s - PAD), min(len(P[c]), e + PAD)) for v in ids for s, e, _ in edits[v].get(c, ()))
        cur = None
        for s, e in iv:
            if cur and s <= cur[1]:
                cur[1] = max(cur[1], e)
            else:
                if cur:
                    windows.append((c, cur[0], cur[1]))
                cur = [s, e]
        if cur:
            windows.append((c, cur[0], cur[1]))
    states = [[0] * len(ids) for _ in windows]
    codes = [dict() for _ in windows]
    starts = defaultdict(list)                       # per contig: window starts and window indices, in order
    for i, (c, s, e) in enumerate(windows):
        starts[c].append((s, i))
    for j, v in enumerate(ids):
        inside = defaultdict(list)                   # window index -> this version's edits in it
        for c, ev in edits[v].items():
            st = starts[c]
            keys = [x for x, _ in st]
            for sa, ea, alt in ev:
                w = st[bisect.bisect_right(keys, sa) - 1][1]
                inside[w].append((sa, ea, alt))
        for i, (c, s, e) in enumerate(windows):
            if c in missing[v]:
                states[i][j] = -1
                continue
            parts, pos = [], s
            for sa, ea, alt in inside.get(i, ()):
                parts.append(P[c][pos:sa]); parts.append(alt); pos = ea
            parts.append(P[c][pos:e])
            h = ''.join(parts)
            states[i][j] = codes[i].setdefault(h, len(codes[i]))
    return windows, states


def carry(states, j_r, j_y, j_z):
    """Where Y differs from R: windows where Z holds Y's bases, R's bases, or a third string."""
    held = back = third = 0
    for row in states:
        r, y, z = row[j_r], row[j_y], row[j_z]
        if r < 0 or y < 0 or z < 0 or y == r:
            continue
        if z == y:
            held += 1
        elif z == r:
            back += 1
        else:
            third += 1
    return {'changed': held + back + third, 'held': held, 'revert': back, 'third': third}
