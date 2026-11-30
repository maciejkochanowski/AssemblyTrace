"""Version graph of the assemblies found in a project.

Assemblies with the same seqcol digest are one version, whatever their file
names. Versions with the same sequence content but different names or order
form an equivalence class. Pairs of versions are related by the seqcol
comparison and, where contigs can be paired, by an alignment-free diff that
lists the exact events separating them. Each event yields k-mers specific to
one side; the union over a pair is its discriminating panel, used to
attribute reads, variants, annotations and proteins to a version.

Contig pairing proceeds from strong to weak evidence: identical sequence,
identical name, unique identical length, and finally a sampled k-mer sketch
(containment of 500 regularly spaced 31-mers) for renamed and edited contigs.
"""
from __future__ import annotations

import functools
import itertools
import re
from collections import Counter, defaultdict, deque

from .core import load, _TRANS
from . import seqcol
from .sparsediff import diff_sequences, discriminating_kmers, canonical, K_DEFAULT, detect_orientation, orient, rc, ANCHOR
from .segments import blocks_from_transform, find_blocks, frame_sequence, junctions, shared_ends, FRAME_PREFIX

MAX_EVENTS_PER_PAIR = 2_000_000
SKETCH = 500


def _validate_identifiers(version):
    """Reject ambiguous coordinate references before any name-indexed work."""
    seen = set()
    for name in version['names']:
        if name in seen:
            source = version.get('representative', version.get('id', 'version'))
            raise ValueError(f'Duplicate FASTA sequence identifier {name!r} in {source}; '
                             'coordinate operations require unique identifiers')
        seen.add(name)


def group_versions(artefacts) -> list:
    """One version record per distinct seqcol digest, in a stable order.

    Assemblies whose sequences are a proper subset of another version's are
    marked ``assembly_subset`` and attributed like any other file.
    """
    by = defaultdict(list)
    for a in artefacts:
        if a.get('kind') == 'assembly' and a.get('seqcol_digest'):
            by[a['seqcol_digest']].append(a)
    versions = []
    for digest, members in by.items():
        members.sort(key=lambda m: (m.get('mtime', 0), m['relpath']))
        versions.append({'digest': digest, 'files': sorted({m['relpath'] for m in members}),
                         'representative': members[0]['path'], 'mtime': members[0].get('mtime', 0),
                         'n_sequences': members[0]['n_sequences'], 'total_length': members[0]['total_length'],
                         'names': members[0]['names'], 'lengths': members[0]['lengths'],
                         'sequence_digests': members[0]['sequence_digests'], 'level1': members[0]['level1'],
                         'md5': members[0].get('md5', []), 'descriptions': members[0].get('descriptions') or [],
                         'content_class': members[0]['level1']['sorted_sequences']})
    # A FASTA whose sequences are a proper subset of another version's (QUAST's misassembled contigs,
    # one extracted chromosome) is a file made from that version, not a version of its own.
    sets = [set(v['sequence_digests']) for v in versions]
    keep = []
    for i, v in enumerate(versions):
        if any(len(sets[j]) > len(sets[i]) and sets[i] <= sets[j] for j in range(len(versions))):
            for m in by[v['digest']]:
                m['kind'] = 'assembly_subset'; m['stage'] = 'derived_sequences'
        else:
            keep.append(v)
    versions = keep
    versions.sort(key=lambda v: (v['mtime'], v['files'][0]))
    for i, v in enumerate(versions, 1):
        v['id'] = f'v{i}'
    return versions


def _sketch(seq, k=K_DEFAULT, n=SKETCH):
    if len(seq) < k:
        return set()
    step = max(1, (len(seq) - k) // n)
    out = set()
    for s in range(0, len(seq) - k + 1, step):
        km = seq[s:s + k]
        if 'N' not in km:
            out.add(canonical(km))
    return out


def _index(seq, k=K_DEFAULT):
    """All canonical k-mers of a contig (used only for unmatched contigs)."""
    return {canonical(seq[s:s + k]) for s in range(len(seq) - k + 1)}


def _sketch_scores(rem_a, rem_b, A, B, k=K_DEFAULT):
    """(containment, name_a, name_b) for contigs of B containing at least half of a contig of A's sampled k-mers.

    One pass over B against an index of A's sampled k-mers (both strands): O(|B|)
    time and O(SKETCH * |rem_a|) memory. A k-mer sampled from two contigs of A is
    uninformative and dropped.
    """
    owner, size = {}, {}
    for n in rem_a:
        sk = _sketch(A[n], k=k); size[n] = len(sk)
        for km in sk:
            for x in (km, km.translate(_TRANS)[::-1]):
                hit = (n, km)
                owner[x] = hit if owner.get(x, hit) == hit else None
    # A shared or absent sample cannot identify any source contig. Do not scan
    # potentially chromosome-sized targets when no informative token exists.
    owner = {token: hit for token, hit in owner.items() if hit is not None}
    if not owner:
        return []
    scored = []
    for m in rem_b:
        s, get, hits = B[m], owner.get, defaultdict(set)
        if len(owner) <= 32:
            # Membership is all the score needs. A handful of C-level searches
            # avoids a Python visit to every target base in repetitive cases.
            for token, (n, km) in owner.items():
                if token in s:
                    hits[n].add(km)
        else:
            for t in range(len(s) - k + 1):
                hit = get(s[t:t + k])
                if hit is not None:
                    n, km = hit
                    hits[n].add(km)
        for n, h in hits.items():
            c = len(h) / size[n] if size[n] else 0.0
            if c >= 0.5:
                scored.append((c, n, m))
    return sorted(scored, reverse=True)


def crosswalk(va: dict, vb: dict, A=None, B=None, k: int = K_DEFAULT) -> tuple:
    """Pairs of contigs (name_a, name_b, how) and the unmatched remainder."""
    _validate_identifiers(va)
    _validate_identifiers(vb)
    seqs_b = defaultdict(deque)
    for n, d in zip(vb['names'], vb['sequence_digests']):
        seqs_b[d].append(n)
    names_b = set(vb['names'])
    pairs, used_a, used_b = [], set(), set()
    for n, d in zip(va['names'], va['sequence_digests']):
        if seqs_b.get(d):
            m = seqs_b[d].popleft()
            used_a.add(n); used_b.add(m)
            pairs.append((n, m, 'identical_sequence'))
    for n in va['names']:
        if n not in used_a and n in names_b and n not in used_b:
            used_a.add(n); used_b.add(n)
            pairs.append((n, n, 'same_name'))
    rem_a = [n for n in va['names'] if n not in used_a]
    rem_b = [n for n in vb['names'] if n not in used_b]
    if rem_a and rem_b:
        len_a = dict(zip(va['names'], va['lengths'])); len_b = dict(zip(vb['names'], vb['lengths']))
        count_a = Counter(len_a[n] for n in rem_a)
        by_len_b = defaultdict(list)
        for n in rem_b:
            by_len_b[len_b[n]].append(n)
        for n in rem_a:
            cands = by_len_b.get(len_a[n], [])
            if len(cands) == 1 and count_a[len_a[n]] == 1:
                m = cands[0]
                pairs.append((n, m, 'unique_length')); used_a.add(n); used_b.add(m)
        rem_a = [n for n in rem_a if n not in used_a]
        rem_b = [m for m in rem_b if m not in used_b]
    if rem_a and rem_b and A is not None and B is not None:
        for c, n, m in _sketch_scores(rem_a, rem_b, A, B, k):
            if n in rem_a and m in rem_b:
                pairs.append((n, m, f'sketch_containment_{c:.2f}'))
                rem_a.remove(n); rem_b.remove(m)
    if len(rem_a) == 1 and len(rem_b) == 1:
        pairs.append((rem_a[0], rem_b[0], 'lone_unmatched'))
        rem_a, rem_b = [], []
    return pairs, rem_a, rem_b


WEAK_PAIRING = ('same_name', 'unique_length', 'lone_unmatched')
IMPLAUSIBLE_CHANGE = 0.3   # changed bases above this fraction of the contig: the two are not versions of one sequence


def _diff_pair(a, b, n, m):
    """(diff, orientation, A's contig in B's frame): a rotated or reversed contig is oriented before the walk."""
    t = detect_orientation(a, b)
    seq_a = orient(a, t) if t else a
    return diff_sequences(seq_a, b, contig=n), t, seq_a


def _changed(d):
    return sum(max(len(e['ref']), len(e['alt'])) for e in d['events'])


def _implausible(done, length):
    d = done[0]
    return bool(d['unresolved']) or _changed(d) > IMPLAUSIBLE_CHANGE * max(1, length)


BIG_INDEL = 1000    # a stretch gained or lost in one event this long may hold an unplaced contig or a moved piece
PROBES_SHARED = 16


def _shared(x, y):
    """Whether anchors spread over x occur in y (either strand): at least half of up to 16, and two."""
    if len(x) < ANCHOR or len(y) < ANCHOR:
        return False
    step = max(1, (len(x) - ANCHOR) // PROBES_SHARED)
    probes = [x[i:i + ANCHOR] for i in range(0, len(x) - ANCHOR + 1, step) if 'N' not in x[i:i + ANCHOR]][:PROBES_SHARED]
    hits = sum(1 for q in probes if q in y or rc(q) in y)
    return bool(probes) and hits >= max(2, len(probes) // 2)


def _normal(blocks):
    """Blocks with neighbours that are adjacent in A joined."""
    out = []
    for c, s, e, st in blocks:
        if out and out[-1][0] == c and out[-1][3] == st and \
                ((st == '+' and out[-1][2] + 1 == s) or (st == '-' and e + 1 == out[-1][1])):
            out[-1] = [c, min(s, out[-1][1]), max(e, out[-1][2]), st]
        else:
            out.append([c, s, e, st])
    return out


def _frames_for_residue(A, B, to_diff, done, ua, ub):
    """Frames for contigs that pairing one to one does not explain (merged, split or moved pieces).

    The residue: unmatched contigs, pairs whose diff says they are not one sequence, and, when something
    is unplaced on the other side, pairs that gained (or lost) a long stretch in one event. Blocks of unique
    anchors are found between the two sides; a frame is kept only when the diff walks it to the end. Returns
    {contig of B: (blocks, diff, frame sequence, bases shared by neighbouring blocks)}.
    """
    imp = {n for n, m, how in to_diff if _implausible(done[n], len(A[n]))}
    ra = set(ua) | imp
    rb = set(ub) | {m for n, m, how in to_diff if n in imp}
    # a well-paired contig joins the search when what it gained holds an unplaced contig of A, what it lost
    # holds an unplaced contig of B, or a stretch lost by one pair is gained by another (a moved piece)
    # (an exact inversion is one event already, and an event is not a move of itself)
    big = [(n, m, e) for n, m, how in to_diff for e in done[n][0]['events'] if not e.get('inversion')]
    gains = [(n, m, id(e), e['alt']) for n, m, e in big if len(e['alt']) >= BIG_INDEL]
    losses = [(n, m, id(e), e['ref']) for n, m, e in big if len(e['ref']) >= BIG_INDEL]
    for n, m, i, g in gains:
        if any(_shared(A[u], g) for u in ua) or any(j != i and _shared(d, g) for _, _, j, d in losses):
            ra.add(n); rb.add(m)
    for n, m, i, d in losses:
        if any(_shared(B[u], d) for u in ub) or any(j != i and _shared(d, g) for _, _, j, g in gains):
            ra.add(n); rb.add(m)
    if not ra or not rb:
        return {}
    paired = {n: m for n, m, how in to_diff}
    out = {}
    for m, blocks in find_blocks(A, B, sorted(ra), sorted(rb)).items():
        blocks = _normal(blocks)
        c, s, e, st = blocks[0]
        if len(blocks) == 1 and st == '+' and s == 1 and e == len(A[c]) and paired.get(c) == m:
            continue                                  # the pair already in place
        shared = shared_ends(blocks, A)
        seq = frame_sequence(blocks, A, shared)
        d = diff_sequences(seq, B[m], contig=m)
        if not d['unresolved']:
            out[m] = (blocks, d, seq, shared)
    return out


def diff_versions(va: dict, vb: dict, *, k: int = K_DEFAULT, with_kmers: bool = True) -> dict:
    """Events and discriminating panel between two versions.

    Events are in frame coordinates (``segments``): a contig paired one to one is its own frame; the frames
    of rotated, reversed, merged, split or moved contigs are stored under ``frames``.

    Sequence data needed by this call are loaded afresh. The graph builder shares
    a bounded loader only within its own run; no cached sequences outlive an
    API invocation. Descriptors must describe the current inputs, which must
    remain unchanged during one comparison or graph run.
    """
    return _diff_versions(va, vb, k=k, with_kmers=with_kmers, load_sequences=load)


def _diff_versions(va, vb, *, k, with_kmers, load_sequences):
    quick, ua, ub = crosswalk(va, vb)
    cmp = seqcol.compare({'names': va['names'], 'lengths': va['lengths'], 'sequences': va['sequence_digests']},
                         {'names': vb['names'], 'lengths': vb['lengths'], 'sequences': vb['sequence_digests']})
    A = B = None
    if ua and ub:
        A, B = load_sequences(va['representative']), load_sequences(vb['representative'])
        pairs, ua, ub = crosswalk(va, vb, A, B)
    else:
        pairs = quick
    to_diff = [(n, m, how) for n, m, how in pairs if how != 'identical_sequence']
    result = {'a': va['id'], 'b': vb['id'], 'comparison': cmp, 'contig_pairs': len(pairs),
              'identical_contigs': sum(1 for p in pairs if p[2] == 'identical_sequence'),
              'renamed_contigs': sum(1 for p in pairs if p[2] == 'identical_sequence' and p[0] != p[1]),
              'pairing': {},
              'unmatched_a': ua, 'unmatched_b': ub, 'events': [], 'unresolved': [], 'panel': [],
              'event_counts': {'SNV': 0, 'INS': 0, 'DEL': 0, 'COMPLEX': 0}, 'crosswalk': {}, 'frames': {}}
    if not to_diff and not (ua and ub):
        for n, m, how in pairs:
            result['pairing'][how] = result['pairing'].get(how, 0) + 1
            if n != m:
                result['crosswalk'][n] = m
        return result
    if A is None:
        A, B = load_sequences(va['representative']), load_sequences(vb['representative'])
    done = {n: _diff_pair(A[n], B[m], n, m) for n, m, how in to_diff}
    # A pairing by name, by a unique length or by elimination is a guess about content: when the diff says the
    # two contigs are not versions of one sequence (no anchor to the end, or most bases changed), the contigs
    # involved are paired again by k-mer containment and rediffed.
    weak = [(n, m) for n, m, how in to_diff if how in WEAK_PAIRING and _implausible(done[n], len(A[n]))]
    if weak:
        pool_a = [n for n, _ in weak]
        pool_b = [m for _, m in weak] + [x for x in ub if x not in [m for _, m in weak]]
        new = {}
        for c, n, m in _sketch_scores(pool_a, pool_b, A, B, k):
            if n not in new and m not in new.values():
                new[n] = m
        if new:
            to_diff2 = []
            for n, m, how in to_diff:
                if n in new and new[n] != m:
                    to_diff2.append((n, new[n], 'repaired_sketch'))
                    done[n] = _diff_pair(A[n], B[new[n]], n, new[n])
                else:
                    to_diff2.append((n, m, how))
            to_diff = to_diff2
            used_b = {m for _, m, _ in to_diff} | {p[1] for p in pairs if p[2] == 'identical_sequence'}
            ub = [x for x in vb['names'] if x not in used_b]
    # contigs that no one-to-one pairing explains: frames of blocks from several contigs, or parts of one
    found = _frames_for_residue(A, B, to_diff, done, ua, ub)
    in_frames_a = {b[0] for blocks, *_ in found.values() for b in blocks}
    to_diff = [(n, m, how) for n, m, how in to_diff if n not in in_frames_a and m not in found]
    per_a = defaultdict(int)
    for blocks, *_ in found.values():
        for c in {b[0] for b in blocks}:
            per_a[c] += 1
    taken = set(A) | set(B)
    units = []                     # (frame id, contig of B, diff, frame sequence, blocks or None, how, shared bases)
    for n, m, how in to_diff:
        d, t, seq_a = done[n]
        units.append((n, m, d, seq_a, blocks_from_transform(n, t) if t else None, how, None))
    for m in sorted(found, key=lambda x: vb['names'].index(x)):
        blocks, d, seq, shared = found[m]
        cs = {b[0] for b in blocks}
        if len(cs) == 1 and per_a[next(iter(cs))] == 1:
            fid = next(iter(cs))
        else:
            fid = FRAME_PREFIX + m
            while fid in taken:
                fid += '_'
            taken.add(fid)
        whole = len(blocks) == 1 and blocks[0][3] == '+' and blocks[0][1] == 1 and blocks[0][2] == len(A[fid]) \
            if fid in A else False
        units.append((fid, m, d, seq, None if whole else blocks, 'segment_frame', shared if any(shared) else None))
    placed_a = {p[0] for p in pairs if p[2] == 'identical_sequence'} | {n for n, *_ in to_diff} | in_frames_a
    placed_b = {p[1] for p in pairs if p[2] == 'identical_sequence'} | {u[1] for u in units}
    result['unmatched_a'] = [x for x in va['names'] if x not in placed_a]
    result['unmatched_b'] = [x for x in vb['names'] if x not in placed_b]
    for n, m, how in [p for p in pairs if p[2] == 'identical_sequence'] + [(u[0], u[1], u[5]) for u in units]:
        key = 'sketch_containment' if how.startswith('sketch') else how
        result['pairing'][key] = result['pairing'].get(key, 0) + 1
        if n in A and (n != m or how != 'identical_sequence'):
            result['crosswalk'][n] = m
    result['contig_pairs'] = len(pairs) - len([p for p in pairs if p[2] != 'identical_sequence']) + len(units)
    for fid, m, d, seq, blocks, how, shared in units:
        if blocks:
            result['frames'][fid] = {'contig_b': m, 'blocks': blocks, **({'shared': shared} if shared else {})}
        for e in d['events']:
            e['contig'] = fid
            e['contig_b'] = m
        if d['unresolved']:
            d['unresolved']['contig'] = fid
            d['unresolved']['contig_b'] = m
            result['unresolved'].append(d['unresolved'])
        if len(result['events']) + len(d['events']) > MAX_EVENTS_PER_PAIR:
            result['unresolved'].append({'contig': fid, 'reason': 'event_limit_exceeded'})
            break
        offset = len(result['events'])
        result['events'].extend(d['events'])
        if with_kmers and d['events']:
            joins = set()
            for j in (junctions(blocks, shared) if blocks else ()):   # k-mers across a join of blocks are in neither version
                joins |= {canonical(seq[x:x + k]) for x in range(max(0, j - k + 1), j) if len(seq[x:x + k]) == k}
            for rec in discriminating_kmers(seq, B[m], d['events'], k):
                rec['event'] += offset
                if joins:
                    rec['kmers_a'] = [x for x in rec['kmers_a'] if x not in joins]
                result['panel'].append(rec)
    for e in result['events']:
        result['event_counts'][e['type']] = result['event_counts'].get(e['type'], 0) + 1
    result['indel_bases'] = sum(abs(len(e['alt']) - len(e['ref'])) for e in result['events'])
    result['stretches'] = [{'contig': e['contig'], 'contig_b': e.get('contig_b', e['contig']), 'ref_pos': e['ref_pos'],
                            'alt_pos': e['alt_pos'], 'length_a': len(e['ref']), 'length_b': len(e['alt'])}
                           for e in result['events'] if e.get('stretch')]
    return result


def _distance(p):
    """Changed bases between two versions; unresolved or unmatched contigs count as large."""
    d = sum(max(len(e['ref']), len(e['alt']), 1) for e in p['events'])
    return d + 1_000_000 * len(p['unresolved']) + 100_000 * (len(p['unmatched_a']) + len(p['unmatched_b']))


RACON_TAGS = re.compile(r'^LN:i:\d+\s+RC:i:\d+\s+XC:f:[\d.]+$')
POLISH_CHANGE_MAX = 0.1     # most changed bases, as a share of the genome, between a version and one it was polished from


def _tool(v):
    """The polisher that wrote a version, when its FASTA headers carry the tool's own mark, else None."""
    d = [x for x in (v.get('descriptions') or [])]
    if not d or len(d) != len(v['names']):
        return None
    if all(x == 'polypolish' or x.endswith(' polypolish') for x in d):
        return 'polypolish'                       # Polypolish appends ' polypolish' to each input header
    if all(RACON_TAGS.match(x) for x in d):
        return 'racon'                            # Racon replaces the description with its LN/RC/XC tags
    return None


def _layout_candidates(c, heads, by_id, pair_of):
    """Versions a version can have been polished from, and the inherited layout each shares with it.

    Polishers copy their input's contigs: they may drop some, never add one, and keep the names. A version
    whose contig names all occur in another, paired to them by name with few changed bases, may descend from
    it; one that has a contig the other lacks does not. The tool's own header mark narrows this further:
    Polypolish keeps its input's contigs, order and headers and appends ' polypolish'; Racon keeps the order.
    These marks are inherited from the input, not converged on as corrected bases are. Returns the
    candidates with what they share: {candidate: {'order': bool, 'set': bool, 'description': bool}}.
    """
    C = by_id[c]
    cnames = C['names']; cset = set(cnames)
    cdesc = dict(zip(cnames, C.get('descriptions') or [''] * len(cnames)))
    tool = _tool(C)
    out = {}
    for q in heads:
        if q == c:
            continue
        Q = by_id[q]
        if not cset <= set(Q['names']):
            continue
        p = pair_of(c, q)
        if p is None or p['unresolved'] or any(k not in ('identical_sequence', 'same_name') for k in p['pairing']):
            continue                              # not paired contig to contig by name: not a polish of it
        if sum(max(len(e['ref']), len(e['alt']), 1) for e in p['events']) > POLISH_CHANGE_MAX * max(1, C['total_length']):
            continue
        qdesc = dict(zip(Q['names'], Q.get('descriptions') or [''] * len(Q['names'])))
        order = [n for n in Q['names'] if n in cset] == cnames
        same_set = set(Q['names']) == cset
        desc = any(qdesc[n] for n in cnames) and all(cdesc[n] == qdesc[n] or cdesc[n].startswith(qdesc[n] + ' ')
                                                    for n in cnames if qdesc[n])
        if tool == 'polypolish' and not (order and same_set and all(
                cdesc[n] in ((qdesc[n] + ' polypolish').strip(), qdesc[n]) for n in cnames)):
            continue                              # Polypolish appended its mark, or a later tool kept the headers
        if tool == 'racon' and not order:
            continue
        out[q] = {'order': order, 'set': same_set, 'description': desc}
    return out


def _lineage(versions, pairs, *, recorded=(), declared_latest=None, origins=()):
    """Parent of each version, how it is known, and the latest version.

    The sequences of polished versions do not tell their lineage: versions polished side by side from one
    draft correct the same errors and end closer to each other than to the draft, and a version polished
    from another returns part of its changes to the earlier bases (validation protocol, lineage). Nor does
    the layout name a source safely: a source left out of the project can have a sibling with the same
    marks. A parent is therefore taken only from what records it:

    1. versions of identical sequences under other names or order point to the earliest member;
    2. edges recorded by the workflow (a command that read one version and wrote another, directly or
       through files outside the project), and versions recorded as made from reads alone (roots);
    3. for the rest the parent is not identified; the versions the inherited layout (``_layout_candidates``)
       allows as its source are listed, and a recorded parent the layout rules out is reported.

    The latest version is the declared one, else the only leaf of a lineage known for every version; in any
    other case it is the newest leaf by file time and marked ambiguous.
    """
    by_id = {v['id']: v for v in versions}
    num = lambda x: int(x[1:]) if x[1:].isdigit() else 0
    classes = defaultdict(list)
    for v in versions:
        classes[v['content_class']].append(v['id'])
    head_of = {}
    for cls, members in classes.items():
        members.sort(key=lambda x: (by_id[x]['mtime'], num(x)))
        for m in members:
            head_of[m] = members[0]
        for m in members[1:]:
            by_id[m]['parent'] = members[0]
            by_id[m]['parent_relation'] = 'same_sequence_content'
            by_id[m]['lineage_basis'] = 'identical_sequences'
    heads = sorted({head_of[v['id']] for v in versions}, key=lambda x: (by_id[x]['mtime'], num(x)))
    pidx = {}
    for p in pairs:
        pidx[(p['a'], p['b'])] = pidx[(p['b'], p['a'])] = p
    pair_of = lambda a, b: pidx.get((a, b))
    for h in heads:
        by_id[h]['nearest'] = min((x for x in heads if x != h and pair_of(h, x)), default=None,
                                  key=lambda x: _distance(pair_of(h, x)))
    parent, basis = {}, {}

    def ancestors(x):
        seen = set()
        while x in parent and parent[x] not in seen:
            x = parent[x]; seen.add(x)
        return seen

    roots = {head_of[o] for o in origins if o in head_of}
    for e in recorded:
        a, b = head_of.get(e['parent']), head_of.get(e['child'])
        if a and b and a != b and b not in parent and b not in roots and b not in ancestors(a) | {a}:
            parent[b] = a; basis[b] = 'recorded'
    for r in roots:
        basis.setdefault(r, 'recorded_origin')
    latest_fixed = head_of.get(declared_latest, declared_latest) if declared_latest else None
    # the inherited layout rules sources out; it never names one: when a version's source is not in the
    # project, the version it lists as the only fit can be a sibling that inherited the same marks
    layout = {c: {q: m for q, m in _layout_candidates(c, heads, by_id, pair_of).items()
                  if q != latest_fixed and c not in ancestors(q)} for c in heads}
    for c in heads:
        v = by_id[c]
        v['parent'] = parent.get(c)
        v['parent_relation'] = 'sequence_change' if c in parent else None
        v['lineage_basis'] = basis.get(c)
        v['parent_candidates'] = sorted(layout.get(c, {}), key=num) if c not in parent and c not in roots else []
        if c in parent and basis[c] == 'recorded' and c in layout:
            v['layout_check'] = 'consistent' if parent[c] in layout[c] else 'not_supported_by_layout'
    children = defaultdict(list)
    for c, p_ in parent.items():
        children[p_].append(c)
    leaves = [h for h in heads if not children[h]]
    complete = sum(1 for h in heads if h not in parent) == 1      # one tree: its only parentless version is the root
    reason = None
    if latest_fixed:
        latest, status = latest_fixed, 'declared'
    elif not heads:
        latest, status = None, 'none'
    elif len(heads) == 1:
        latest, status = heads[0], 'single'
    elif complete and len(leaves) == 1:
        latest = leaves[0]
        status = 'recorded'
    else:
        latest = max(leaves, key=lambda x: (by_id[x]['mtime'], num(x)))
        status = 'ambiguous'
        unknown = [h for h in heads if h not in parent and h not in roots]
        reason = (f'{len(leaves)} branches end in {", ".join(sorted(leaves, key=num))}' if complete else
                  f'no record or inherited layout gives the source of {", ".join(sorted(unknown, key=num))}; '
                  'the newest by file time is taken')
    return latest, status, reason


def version_graph(artefacts, *, k: int = K_DEFAULT, with_kmers: bool = True, recorded=(), declared_latest=None,
                  origins=()) -> dict:
    """Versions, pairwise diffs and lineage.

    ``recorded``: lineage edges {'parent': version id, 'child': version id} from
    workflow records; ``origins``: versions recorded as made from reads alone; ``declared_latest``: a version id or a FASTA path of the
    project declared as the release.
    """
    versions = group_versions(artefacts)
    for v in versions:
        _validate_identifiers(v)
        v['parent'] = None; v['parent_relation'] = None
    if declared_latest and not any(v['id'] == declared_latest for v in versions):
        hit = [v['id'] for v in versions if declared_latest in v['files']
               or any(f.endswith('/' + declared_latest.lstrip('/')) for f in v['files'])]
        if not hit:
            raise ValueError(f'--latest {declared_latest}: no assembly version of the project has this file')
        declared_latest = hit[0]
    # Consecutive pairs share inputs. Keep a small run-local cache, released when
    # this call returns, so repeated API/notebook runs cannot reuse stale bytes.
    load_sequences = functools.lru_cache(maxsize=3)(load)
    pairs = [_diff_versions(va, vb, k=k, with_kmers=with_kmers, load_sequences=load_sequences)
             for va, vb in itertools.combinations(versions, 2)]
    latest, status, reason = _lineage(versions, pairs, recorded=recorded, declared_latest=declared_latest,
                                      origins=origins)
    slim = [{key: v.get(key) for key in ('id', 'digest', 'files', 'representative', 'n_sequences', 'total_length',
                                         'parent', 'parent_relation', 'lineage_basis', 'parent_candidates',
                                         'layout_check', 'nearest', 'content_class', 'level1')}
            for v in versions]
    return {'versions': slim, 'pairs': pairs, 'full_versions': versions, 'latest': latest,
            'latest_status': status, 'latest_reason': reason}
