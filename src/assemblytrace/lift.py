"""Exact coordinate transfer between versions.

``lift`` moves GFF3/GTF, BED and VCF records from version A to version B
through the event list of the pair; no alignment and no annotation transfer
heuristics are involved, so a feature lands exactly where its sequence went.
Each GFF feature receives an ``at_lift`` attribute: ``exact`` (no event in
the feature), ``changed_inside`` (events inside, length may differ) or the
record goes to the unmapped list when an end falls in a deleted span. VCF
records whose REF no longer matches B are kept with the filter
``at_ref_changed``.
"""
from __future__ import annotations

import gzip
import re
from urllib.parse import quote, unquote
from collections import defaultdict

import bisect

from .sparsediff import liftover, reverse_events
from .segments import Frames


def unresolved_in(pair, src):
    """Unresolved stretches of a stored pair in the coordinates of ``src``."""
    fwd = pair['a'] == src
    return [{'contig': u['contig'] if fwd else u.get('contig_b', u['contig']),
             'ref_pos': u.get('ref_pos' if fwd else 'alt_pos', 1)} for u in pair.get('unresolved', [])]


def transition(pair, src, dst):
    """Events from ``src`` to ``dst``, the contig name map and the frames, from a stored pair.

    Events are in frame coordinates (``segments``): ``pre`` maps source contigs into the frames before the
    events (A to B) and ``post`` maps the frames back to contigs after them (B to A). Either is a
    ``Frames`` object, empty when the direction needs none.
    """
    frames = Frames(pair.get('frames'))
    walked = {e['contig']: e.get('contig_b', e['contig']) for e in pair['events']}
    walked.update({fid: fr['contig_b'] for fid, fr in (pair.get('frames') or {}).items()})
    if (pair['a'], pair['b']) == (src, dst):
        events = pair['events']
        names = dict(pair.get('crosswalk', {}))
        names.update(walked)
        pre, post = frames, Frames()
    elif (pair['b'], pair['a']) == (src, dst):
        events = reverse_events(pair['events'])
        names = {v: k for k, v in pair.get('crosswalk', {}).items()}
        names.update({m: fid for fid, m in walked.items()})
        pre, post = Frames(), frames
    else:
        raise ValueError(f'pair {pair["a"]}-{pair["b"]} does not connect {src} and {dst}')
    return events, names, pre, post


class Lifter:
    """Exact placement of positions and spans through an event list.

    Positions inside a deleted or replaced span have no place; a span wholly
    inside an exact inversion is mirrored onto the other strand. Source contigs
    are mapped into the frames the diff walked first (``pre``), and frames back
    to contigs last (``post``); a span that would cross the end of a block of a
    frame (the origin of a rotated contig, the join of two merged contigs, the
    break of a split one) has no single place and is unmapped.
    """

    def __init__(self, events, names, unmatched=(), unresolved=(), pre=None, post=None):
        by = defaultdict(list)
        for e in events:
            by[e['contig']].append(e)
        self.maps = {c: liftover([e for e in evs if not e.get('inversion')] +
                                 [dict(e, type='COMPLEX') for e in evs if e.get('inversion')]) for c, evs in by.items()}
        self.inversions = {c: sorted((e['ref_pos'], e['ref_pos'] + len(e['ref']) - 1, e['alt_pos'])
                                     for e in evs if e.get('inversion')) for c, evs in by.items()}
        # closed spans of replaced bases; an insertion after base p is the half-open gap (p + 0.5)
        self.spans = {}
        for c, evs in by.items():
            sp = sorted((e['ref_pos'] + 0.5, e['ref_pos'] + 0.5) if not e['ref'] else
                        (e['ref_pos'], e['ref_pos'] + len(e['ref']) - 1) for e in evs)
            ends, m = [], float('-inf')
            for _, t in sp:
                m = max(m, t); ends.append(m)
            self.spans[c] = ([s for s, _ in sp], ends)
        self.names = names
        self.unmatched = set(unmatched)
        self.pre = pre if isinstance(pre, Frames) else Frames(pre)
        self.post = post if isinstance(post, Frames) else Frames(post)
        # the walk lost synchrony at this position (or the contig was never diffed): nothing after it can be placed
        self.stop = {}
        for u in unresolved:
            self.stop[u['contig']] = min(self.stop.get(u['contig'], float('inf')), u.get('ref_pos', 1))

    def targets(self, c):
        """Contigs of the target that positions of source contig c can land on."""
        if c in self.unmatched:
            return []
        rows = self.pre.by_a.get(c)
        fids = [c] if rows is None else sorted({r[2] for r in rows})
        out = []
        for f in fids:
            if self.stop.get(f) == 1:
                continue
            t = self.names.get(f, f)
            got = self.post.by_f.get(t)
            out += [t] if got is None else sorted({r[2] for r in got[1]})
        return sorted(set(out))

    def contig(self, c):
        """The target contig of source contig c when there is exactly one, else None."""
        t = self.targets(c)
        return t[0] if len(t) == 1 else None

    def span(self, c, s, e):
        """{'contig', 'start', 'end', 'flip', 'inverted'} for the closed span s..e of contig c, or None."""
        if c in self.unmatched:
            return None
        fr = self.pre.into(c, s, e)
        if fr is None:
            return None
        fc, x, y, flip = fr
        if max(x, y) >= self.stop.get(fc, float('inf')):
            return None
        inverted = False
        f = self.maps.get(fc)
        inv = [(i0, i1, j0) for i0, i1, j0 in self.inversions.get(fc, ()) if i0 <= y and i1 >= x]
        if inv:
            i0, i1, j0 = inv[0]
            if len(inv) > 1 or x < i0 or y > i1:
                return None
            u, v = j0 + (i1 - y), j0 + (i1 - x)
            flip, inverted = not flip, True
        else:
            u, v = (x, y) if f is None else (f(x), f(y))
            if u is None or v is None or v < u:
                return None
        tc = self.names.get(fc, fc)
        back = self.post.outof(tc, u, v)
        if back is None:
            return None
        tc, u, v, flip2 = back
        return {'contig': tc, 'start': u, 'end': v, 'flip': flip != flip2, 'inverted': inverted}

    def pos(self, c, p):
        r = self.span(c, p, p)
        return None if r is None else r['start']

    def touched(self, c, start, end):
        fr = self.pre.into(c, start, end)
        if fr is None:
            return True
        fc, start, end, _ = fr
        starts, ends = self.spans.get(fc, ((), ()))
        i = bisect.bisect_right(starts, end)
        return i > 0 and ends[i - 1] >= start


FLIP = {'+': '-', '-': '+'}
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


class _BgzfText:
    """Text writer over pysam's BGZF so that lifted .vcf.gz/.gff3.gz can be indexed with tabix."""

    def __init__(self, path):
        import pysam
        self.fh = pysam.BGZFile(str(path), 'wb')

    def write(self, text):
        self.fh.write(text.encode('utf-8'))

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.fh.close()


def _open_text(path, mode='rt'):
    """Text in with universal newlines (gzip or BGZF by magic bytes); text out with LF line ends, .gz as BGZF."""
    if 'r' in mode:
        with open(path, 'rb') as fh:
            gz = fh.read(2) == b'\x1f\x8b'
        if gz:
            return gzip.open(path, 'rt', encoding='utf-8', newline=None)
        return open(path, 'r', encoding='utf-8', newline=None)
    if str(path).endswith(('.gz', '.bgz')):
        try:
            return _BgzfText(path)
        except ImportError:
            raise ValueError(f'{path}: compressed output needs pysam (BGZF); write it uncompressed and run bgzip') from None
    return open(path, 'w', encoding='utf-8', newline='\n')


GFF_SAFE = '.:^*$@!+_?-|'


def _is_gtf(path, attrs):
    return str(path).lower().endswith(('.gtf', '.gtf.gz')) or bool(re.match(r'^\s*\w+ "', attrs or ''))


def _cds_key(f, gtf):
    attrs = f[8]
    if gtf:
        m = re.search(r'transcript_id "([^"]+)"', attrs)
        return m.group(1) if m else None
    kv = dict(x.split('=', 1) for x in attrs.split(';') if '=' in x)
    return kv.get('Parent') or kv.get('ID')


def _recompute_phases(rows):
    """Phases of the segments of one CDS after their lengths changed: the first keeps its phase."""
    strand = rows[0][0][6]
    order = sorted(rows, key=lambda r: int(r[0][3]), reverse=(strand == '-'))
    if order[0][0][7] not in ('0', '1', '2'):
        return False
    done = int(order[0][0][7])
    changed = False
    total = -done
    for i, r in enumerate(order):
        f = r[0]
        if i:
            ph = str((3 - total % 3) % 3)
            if f[7] != ph:
                f[7] = ph; changed = True
        total += int(f[4]) - int(f[3]) + 1
    return changed


def _orf_state(rows, seqs_b):
    """'intact' when the lifted CDS segments, spliced in B, translate without an internal stop; else 'broken'."""
    from .annotation import _translate
    strand = rows[0][0][6]
    seq = seqs_b.get(unquote(rows[0][0][0]))
    if seq is None or strand not in ('+', '-'):
        return None
    order = sorted(rows, key=lambda r: int(r[0][3]), reverse=(strand == '-'))
    nt = ''.join(seq[int(r[0][3]) - 1:int(r[0][4])] if strand == '+' else
                 seq[int(r[0][3]) - 1:int(r[0][4])].translate(COMP)[::-1] for r in order).upper()
    ph = order[0][0][7]
    nt = nt[int(ph):] if ph in ('0', '1', '2') else nt
    if len(nt) % 3 or any(c not in 'ACGT' for c in nt):
        return 'broken'
    try:
        prot = _translate(nt)
    except ValueError:
        return 'broken'
    return 'intact' if prot and '*' not in prot else 'broken'


def lift_gff(src, dst, lifter: Lifter, lengths_b: dict, seqs_b=None):
    """GFF3 or GTF records moved exactly; a CDS loses every segment if one cannot be placed.

    Seqids are percent-decoded for the lookup and escaped again on output (GFF3
    column 1). CDS phases downstream of a length change inside the CDS are
    recomputed so the frame stays continuous (``at_phase=recomputed``). A CDS
    with a change inside, or carried through an inversion, is translated in the
    target and marked ``at_orf=intact`` or ``at_orf=broken`` (an internal stop or
    a length that is not a whole number of codons).
    """
    stats = defaultdict(int)
    unmapped, out, groups = [], [], defaultdict(list)
    orf = {}
    with _open_text(src) as fi:
        lines = list(fi)
    regions = set()
    for line in lines:
        if line.startswith('##FASTA') or line.startswith('>'):
            break                                     # target sequences are not written: no dangling ##FASTA
        if line.startswith('##sequence-region'):
            p = line.split()
            for c in (lifter.targets(unquote(p[1])) if len(p) >= 2 else ()):
                if c in lengths_b and c not in regions:   # merged contigs share one target region
                    regions.add(c)
                    out.append([f'##sequence-region {quote(c, safe=GFF_SAFE)} 1 {lengths_b[c]}\n'])
            continue
        if line.startswith('#') or not line.strip():
            out.append([line]); continue
        f = line.rstrip('\n').split('\t')
        if len(f) != 9:
            out.append([line]); continue
        gtf = _is_gtf(src, f[8])
        c = unquote(f[0]); start, end = int(f[3]), int(f[4])
        sp = lifter.span(c, start, end)
        row = [f, line, None, gtf]
        if sp is None:
            row[2] = 'unmapped'
        else:
            row[2] = 'inverted' if sp['inverted'] else ('changed_inside' if lifter.touched(c, start, end) else 'exact')
            f[0], f[3], f[4] = quote(sp['contig'], safe=GFF_SAFE), str(sp['start']), str(sp['end'])
            if sp['flip']:
                f[6] = FLIP.get(f[6], f[6])
        if f[2] == 'CDS':
            key = _cds_key(f, gtf)
            if key:
                groups[(c, key)].append(row)
        out.append(row)
    for rows in groups.values():
        # a CDS whose segments land on different contigs or strands (a break or a join between them) has no place
        if any(r[2] == 'unmapped' for r in rows) or len({(r[0][0], r[0][6]) for r in rows}) > 1:
            for r in rows:
                r[2] = 'unmapped'
        elif any(r[2] in ('changed_inside', 'inverted') for r in rows):
            if len(rows) > 1 and _recompute_phases(rows):
                for r in rows:
                    r.append('phase')
            state = _orf_state(rows, seqs_b) if seqs_b is not None else None
            if state:
                for r in rows:
                    orf[id(r)] = state
    with _open_text(dst, 'wt') as fo:
        for row in out:
            if len(row) == 1:
                fo.write(row[0]); continue
            f, line, status, gtf = row[:4]
            if status == 'unmapped':
                unmapped.append(line); stats['unmapped'] += 1; continue
            stats[status] += 1
            attrs = f[8] if f[8] not in ('', '.') else ''
            extra = [('at_lift', status)] + ([('at_phase', 'recomputed')] if len(row) > 4 else []) + \
                ([('at_orf', orf[id(row)])] if id(row) in orf else [])
            if gtf:
                f[8] = (attrs.rstrip('; ') + '; ' if attrs else '') + ' '.join(f'{k} "{v}";' for k, v in extra)
            else:
                f[8] = (attrs.rstrip(';') + ';' if attrs else '') + ';'.join(f'{k}={v}' for k, v in extra)
            fo.write('\t'.join(f) + '\n')
    return dict(stats), unmapped


def lift_bed(src, dst, lifter: Lifter):
    """BED3-12: coordinates, thickStart/thickEnd and blocks (BED12) move together; a header line is kept."""
    stats = defaultdict(int); unmapped = []
    with _open_text(src) as fi, _open_text(dst, 'wt') as fo:
        for line in fi:
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                fo.write(line); continue
            f = line.rstrip('\n').split('\t') if '\t' in line else line.split()
            try:
                c, start0, end = f[0], int(f[1]), int(f[2])
            except (IndexError, ValueError):
                unmapped.append(line); stats['unmapped'] += 1; continue
            sp = lifter.span(c, start0 + 1, max(end, start0 + 1))
            if sp is None:
                unmapped.append(line); stats['unmapped'] += 1; continue
            c2 = sp['contig']
            same = lambda x: x is not None and x['contig'] == c2 and x['flip'] == sp['flip']
            new_start = sp['start'] - 1
            new_end = sp['end'] if end > start0 else new_start
            try:
                if len(f) >= 8:
                    t0, t1 = int(f[6]), int(f[7])
                    if t1 > t0:
                        th = lifter.span(c, t0 + 1, t1)
                        if not same(th):
                            raise LookupError
                        f[6], f[7] = str(th['start'] - 1), str(th['end'])
                    else:                              # thickStart == thickEnd: no coding part, keep at the start
                        f[6] = f[7] = str(new_start)
                if len(f) >= 12:
                    sizes = [int(x) for x in f[10].rstrip(',').split(',') if x]
                    starts = [int(x) for x in f[11].rstrip(',').split(',') if x]
                    blocks = []
                    for st_, sz in zip(starts, sizes):
                        bl = lifter.span(c, start0 + st_ + 1, start0 + st_ + sz)
                        if not same(bl):
                            raise LookupError
                        blocks.append((bl['start'] - 1, bl['end']))
                    blocks.sort()
                    f[10] = ','.join(str(y - x) for x, y in blocks) + ','
                    f[11] = ','.join(str(x - new_start) for x, _ in blocks) + ','
                if len(f) >= 6 and sp['flip']:
                    f[5] = FLIP.get(f[5], f[5])
            except (LookupError, ValueError):
                unmapped.append(line); stats['unmapped'] += 1; continue
            stats['inverted' if sp['inverted'] else
                  'changed_inside' if lifter.touched(c, start0 + 1, max(end, start0 + 1)) else 'exact'] += 1
            f[0], f[1], f[2] = c2, str(new_start), str(new_end)
            fo.write('\t'.join(f) + '\n')
    return dict(stats), unmapped


def lift_vcf(src, dst, lifter: Lifter, seqs_b: dict, reference=None):
    """VCF records moved with INFO/END; REF re-checked against B; ##contig and ##reference rewritten.

    A record whose span (POS to END) contains a change keeps its alleles but is
    flagged ``at_span_changed``, since its END or SVLEN may no longer describe B.
    """
    stats = defaultdict(int); unmapped = []
    with _open_text(src) as fi, _open_text(dst, 'wt') as fo:
        for line in fi:
            if line.startswith(('##contig=', '##reference=')):
                continue
            if line.startswith('#CHROM'):
                if reference:
                    fo.write(f'##reference={reference}\n')
                for c, s in seqs_b.items():
                    fo.write(f'##contig=<ID={c},length={len(s)}>\n')
                fo.write('##FILTER=<ID=at_ref_changed,Description="REF allele differs in the target assembly version">\n')
                fo.write('##FILTER=<ID=at_span_changed,Description="The span POS to INFO/END contains a change between the versions">\n')
                fo.write(line); continue
            if line.startswith('#'):
                fo.write(line); continue
            f = line.rstrip('\n').split('\t')
            c, pos, ref = f[0], int(f[1]), f[3].upper()
            sp = lifter.span(c, pos, pos + len(ref) - 1)
            c2 = sp['contig'] if sp is not None else None
            alts = f[4].split(',') if len(f) > 4 else []
            if sp is not None and sp['flip']:
                # on the other strand only same-length alleles keep their meaning (an indel's padding base moves)
                if all(len(x) == len(ref) and re.fullmatch('[ACGTNacgtn]+', x) for x in alts):
                    f[3] = ref.translate(COMP)[::-1]
                    f[4] = ','.join(x.upper().translate(COMP)[::-1] for x in alts)
                    ref = f[3]
                else:
                    sp = None
            if sp is None:
                unmapped.append(line); stats['unmapped'] += 1; continue
            p2 = sp['start']
            flags = []
            m = re.search(r'(^|;)END=(\d+)', f[7]) if len(f) > 7 else None
            if m:
                info_end = int(m.group(2))
                e = lifter.span(c, pos, info_end)
                if e is None or e['flip'] or e['contig'] != c2:
                    unmapped.append(line); stats['unmapped'] += 1; continue
                f[7] = f[7][:m.start(2)] + str(e['end']) + f[7][m.end(2):]
                if lifter.touched(c, pos + 1, info_end):
                    flags.append('at_span_changed')
            f[0], f[1] = c2, str(p2)
            if seqs_b.get(c2, '')[p2 - 1:p2 - 1 + len(ref)] != ref:
                flags.append('at_ref_changed')
            if flags:
                f[6] = ';'.join(flags) if f[6] in ('.', 'PASS', '') else f[6] + ';' + ';'.join(flags)
                for x in flags:
                    stats[x.replace('at_', '')] += 1
            else:
                stats['exact'] += 1
            fo.write('\t'.join(f) + '\n')
    return dict(stats), unmapped


def lift_file(kind, src, dst, events, names, seqs_b: dict, unmatched=(), unresolved=(), reference=None,
              frames=None, post=None):
    """Lift one file; ``frames``/``post`` are the source-side and target-side frames (see ``transition``)."""
    lifter = Lifter(events, names, unmatched, unresolved, pre=frames, post=post)
    if kind == 'gff':
        return lift_gff(src, dst, lifter, {c: len(s) for c, s in seqs_b.items()}, seqs_b)
    if kind == 'bed':
        return lift_bed(src, dst, lifter)
    if kind == 'vcf':
        return lift_vcf(src, dst, lifter, seqs_b, reference)
    raise ValueError(f'lift supports gff, bed and vcf, not {kind}')


def lift_pair(kind, src, dst, pair, seqs_b: dict, reference=None):
    """Lift a file from version A of a stored pair to version B."""
    events, names, pre, post = transition(pair, pair['a'], pair['b'])
    return lift_file(kind, src, dst, events, names, seqs_b, pair.get('unmatched_a', ()), pair.get('unresolved', ()),
                     reference=reference, frames=pre, post=post)


def kind_of(path):
    low = str(path).lower()
    for ext, k in (('.gff3', 'gff'), ('.gff', 'gff'), ('.gtf', 'gff'), ('.bed', 'bed'), ('.vcf', 'vcf')):
        if low.endswith(ext) or low.endswith(ext + '.gz'):
            return k
    raise ValueError(f'Cannot tell the format of {path}; use .gff3, .gtf, .bed or .vcf')
