"""Share of complete gene models that read as no open frame on the assembly they were predicted on.

Usage: frame_background.py OUT.json GFF FASTA [GFF FASTA ...]
       frame_background.py OUT.json --deposits DIR   (every GFF/GTF of DIR/*/project with the FASTA naming its
                                                       sequences)

The models are filtered as gff_evidence filters those it checks for fit (complete, not pseudo, away from contig
ends) and read with the same functions, so the share is the background rate FRAME_FIT_ERROR stands for. Models
that test nothing (an ambiguous base, or no whole number of codons under their phase) are counted apart.
"""
import json
import sys

from assemblytrace.annotation import parse_gff
from assemblytrace.attribute import _cds_groups, _cds_seq, _genetic_code, _open_frame, transferred_annotation
from assemblytrace.core import _contigs


def measure(gff, fasta):
    recs = parse_gff(gff)
    seqids = {r['seqid'] for r in recs}
    seqs = {h.split()[0]: s.upper() for h, s in _contigs(fasta) if h.split()[0] in seqids}
    if not seqids <= set(seqs):
        return {'gff': gff, 'fasta': fasta, 'skipped': 'sequence names missing'}
    if transferred_annotation(recs):
        return {'gff': gff, 'fasta': fasta, 'skipped': 'transferred models'}
    groups = _cds_groups(recs)
    code = _genetic_code(groups, seqs)
    checked = broken = unobserved = 0
    why, sample = {'length': 0, 'stop': 0}, []
    for segs in groups.values():
        a = segs[0]['attributes']
        if segs[0]['strand'] not in ('+', '-') or len({r['seqid'] for r in segs}) != 1:
            continue
        if str(a.get('partial', '00')) not in ('00', '') or any(k in a for k in ('pseudo', 'pseudogene')):
            continue
        s = seqs[segs[0]['seqid']]
        if min(r['start'] for r in segs) <= 3 or max(r['end'] for r in segs) > len(s) - 3:
            continue
        r = _open_frame(segs, s, a.get('transl_table') or code)
        if r is None:
            unobserved += 1
            continue
        checked += 1
        if not r:
            broken += 1
            nt = _cds_seq(segs, s)
            why['length' if nt is None or len(nt) % 3 else 'stop'] += 1
            if len(sample) < 10:
                sample.append(segs[0]['attributes'].get('ID') or segs[0]['parents'])
    return {'gff': gff, 'fasta': fasta, 'genetic_code': code, 'checked': checked, 'broken': broken,
            'no_observation': unobserved, 'broken_by': why, 'broken_sample': sample,
            'share': round(broken / checked, 5) if checked else None}


ANNOTATION = ('.gff', '.gff3', '.gtf')
SEQUENCES = ('.fa', '.fasta', '.fna', '.fas')


def _stem(p):
    n = p.name.lower()
    return n[:-3] if n.endswith('.gz') else n


def _names(fasta):
    import gzip
    op = gzip.open if fasta.name.endswith('.gz') else open
    with op(fasta, 'rt', errors='replace') as fh:
        return {l[1:].split()[0] for l in fh if l.startswith('>') and l[1:].split()}


def pairs(root):
    from pathlib import Path
    for dep in sorted(Path(root).iterdir()):
        files = [p for p in (dep / 'project').rglob('*') if p.is_file() and 'audit' not in p.parts]
        fas = [p for p in files if _stem(p).endswith(SEQUENCES)]
        for g in (p for p in files if _stem(p).endswith(ANNOTATION)):
            try:
                ids = {r['seqid'] for r in parse_gff(g)}
            except Exception:                         # not a parseable annotation
                continue
            fit = [f for f in fas if ids and ids <= _names(f)]
            if fit:
                yield str(g), str(fit[0])


if __name__ == '__main__':
    args = sys.argv[2:]
    if args[:1] == ['--deposits']:
        args = [x for pr in pairs(args[1]) for x in pr]
    rows = [measure(args[i], args[i + 1]) for i in range(0, len(args), 2)]
    json.dump(rows, open(sys.argv[1], 'w'), indent=1)
    for r in rows:
        print(json.dumps(r))
