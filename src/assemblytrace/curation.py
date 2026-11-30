"""Change tracks of a transition: a VCF of the changes and BED tracks in both versions' coordinates.

``changes.vcf`` holds every change from A to B in A's coordinates (REF is A's
allele, ALT is B's); applied to A with ``bcftools consensus`` it gives B.
Indels carry the base before them (the base after at a contig start), as VCF
requires; changes whose padded records would overlap are written as one record
so that consensus tools apply them together. The BED tracks mark every change
in A's and in B's coordinates.
"""
from __future__ import annotations

import re
from datetime import date
from pathlib import Path

from . import __version__

def safe_name(x) -> str:
    return re.sub(r'[^A-Za-z0-9._-]+', '_', str(x)).strip('_') or 'version'


def _edit(e):
    """0-based half-open span of A replaced by B's allele (empty span for an insertion)."""
    if e['type'] == 'INS':
        return e['ref_pos'], e['ref_pos'], e['alt']
    s = e['ref_pos'] - 1
    return s, s + len(e['ref']), e['alt']


def records(events, seqs, chosen=None):
    """VCF records (contig, pos, ref, alt, event indices) for the events, padded and merged where they overlap."""
    chosen = range(len(events)) if chosen is None else chosen
    by = {}
    for i in chosen:
        e = events[i]
        s, t, repl = _edit(e)
        seq = seqs[e['contig']]
        if seq[s:t] != e['ref'].upper():
            raise ValueError(f'change {i} does not match {e["contig"]}:{s + 1}')
        if s == t or not repl:                      # an indel takes the base before it, or after at a contig start
            ws, we = (s - 1, t) if s > 0 else (s, t + 1)
        else:
            ws, we = s, t
        by.setdefault(e['contig'], []).append([ws, we, [(s, t, repl, i)]])
    out = []
    for contig in seqs:
        rows = sorted(by.get(contig, ()), key=lambda r: (r[0], r[1]))
        merged = []
        for r in rows:
            if merged and r[0] < merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], r[1]); merged[-1][2].extend(r[2])
            else:
                merged.append(r)
        seq = seqs[contig]
        for ws, we, edits in merged:
            ref = seq[ws:we]
            alt = ref
            for s, t, repl, _ in sorted(edits, key=lambda x: (x[0], x[1]), reverse=True):
                alt = alt[:s - ws] + repl + alt[t - ws:]
            if not alt:                              # a whole window deleted: keep the next base
                ref, alt = seq[ws:we + 1], seq[we:we + 1]
            out.append((contig, ws + 1, ref, alt, sorted(x[3] for x in edits)))
    return out


def _header(seqs, reference, a_name, b_name):
    h = ['##fileformat=VCFv4.2', f'##fileDate={date.today():%Y%m%d}', f'##source=AssemblyTrace {__version__}',
         f'##reference={reference}', f'##AssemblyTrace_transition=<From="{a_name}",To="{b_name}",Records="changes">']
    h += [f'##contig=<ID={c},length={len(s)}>' for c, s in seqs.items()]
    h += ['##INFO=<ID=AT_EVENT,Number=.,Type=Integer,Description="Index of the change in the transition (0-based)">',
          '##INFO=<ID=AT_TYPE,Number=.,Type=String,Description="Change type: SNV, INS, DEL or COMPLEX">',
          '##INFO=<ID=AT_POS_OTHER,Number=.,Type=Integer,Description="Position of the change in the other version '
          '(AssemblyTrace convention: an insertion follows this base, a deletion follows this base)">',
          '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO']
    return h


def changes_vcf(events, A, *, reference='', a_name='A', b_name='B') -> str:
    """Every change from A to B in A's coordinates."""
    lines = _header(A, reference, a_name, b_name)
    for contig, pos, ref, alt, members in records(events, A):
        info = (f'AT_EVENT={",".join(map(str, members))};AT_TYPE={",".join(events[i]["type"] for i in members)};'
                f'AT_POS_OTHER={",".join(str(events[i]["alt_pos"]) for i in members)}')
        lines.append(f'{contig}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t{info}')
    return '\n'.join(lines) + '\n'


def _span(e, side):
    """0-based BED span of a change in A ('a') or B ('b'); a pure insertion point shows its anchor base."""
    if side == 'a':
        pos, allele, empty = e['ref_pos'], e['ref'], e['type'] == 'INS'
    else:
        pos, allele, empty = e['alt_pos'], e['alt'], e['type'] == 'DEL'
    if empty:
        return max(0, pos - 1), max(1, pos)
    return pos - 1, pos - 1 + len(allele)


def changes_bed(events, *, side='a', name='changes', frames=None) -> str:
    """Changes as a BED track on one side; with ``frames`` (that side's), frame spans are mapped to its contigs."""
    lines = [f'track name="{name}" description="AssemblyTrace changes"']
    rows = []
    for i, e in enumerate(events):
        start, end = _span(e, side)
        contig = e['contig'] if side == 'a' else e.get('contig_b', e['contig'])
        if frames is not None and contig in frames.by_f:
            rows += [(c, s - 1, t, f'{i}:{e["type"]}') for c, s, t in frames.pieces(contig, start + 1, end)]
        else:
            rows.append((contig, start, end, f'{i}:{e["type"]}'))
    order = {}
    for r in rows:
        order.setdefault(r[0], len(order))
    for c, start, end, nm in sorted(rows, key=lambda r: (order[r[0]], r[1], r[2])):
        lines.append(f'{c}\t{start}\t{end}\t{nm}')
    return '\n'.join(lines) + '\n'


def curation_paths(out_dir, prefix):
    """All files of a transition, shared by preflight and the writer."""
    return {k: Path(out_dir) / f'{prefix}{k}' for k in ('changes.vcf', 'a.bed', 'b.bed')}


def write_curation(out_dir, prefix, events, A, *, a_path, a_name='A', b_name='B', pre=None, post=None):
    """Write the changes VCF and BED tracks of one transition; returns the paths written.

    Changes in a frame (a turned, merged or split contig, see ``segments``) are written on the frame,
    whose blocks are stated in the VCF header: ``pre`` holds the frames of the source, ``post`` those of
    the target. The BED tracks give every change in each version's own contigs.
    """
    from .io_safety import atomic_write_text, validate_output_paths
    from .segments import Frames, frame_seq
    p = curation_paths(out_dir, prefix)
    validate_output_paths([Path(a_path)], list(p.values()))
    pre = pre if isinstance(pre, Frames) else Frames(pre)
    post = post if isinstance(post, Frames) else Frames(post)
    seqs = {c: s for c, s in A.items() if c not in pre.by_a}
    for fid, fr in pre.frames.items():
        seqs[fid] = frame_seq(fr, A)
    text = changes_vcf(events, seqs, reference=Path(a_path).resolve().as_uri(), a_name=a_name, b_name=b_name)
    desc = lambda fr: ','.join(f'{c}:{s}-{e}:{st}' for c, s, e, st in fr['blocks']) + \
        (f'",Shared="{",".join(map(str, fr["shared"]))}' if fr.get('shared') else '')
    notes = [f'##AssemblyTrace_frame=<ID={fid},Side="source",Target={fr["contig_b"]},Blocks="{desc(fr)}",'
             f'Description="records on this ID are on these blocks of the source (contig:start-end:strand) joined in '
             f'this order, each reverse complemented when its strand is -, the first Shared bases of a block written once with '
             f'the block before>' for fid, fr in sorted(pre.frames.items())]
    notes += [f'##AssemblyTrace_frame=<ID={fid},Side="target",Source={fr["contig_b"]},Blocks="{desc(fr)}",'
              f'Description="the records turn the source contig into these blocks of the target (contig:start-end:strand) '
              f'joined in this order">' for fid, fr in sorted(post.frames.items())]
    if notes:
        head, _, rest = text.partition('#CHROM')
        text = head + '\n'.join(notes) + '\n#CHROM' + rest
    atomic_write_text(p['changes.vcf'], text)
    atomic_write_text(p['a.bed'], changes_bed(events, side='a', name=f'{a_name} to {b_name} on {a_name}', frames=pre))
    atomic_write_text(p['b.bed'], changes_bed(events, side='b', name=f'{a_name} to {b_name} on {b_name}', frames=post))
    return list(p.values())
