"""HG002 Q100 releases: AssemblyTrace's diff and lift against the official patch VCFs.

patch: the events AssemblyTrace finds between two releases are written as VCF
(curation.changes_vcf) and compared with the release's patch VCF. Both sets
are normalised elsewhere (bcftools norm); here the script writes our VCF and,
given the two normalised files, counts identical records and the records of
each side alone, by type.

  python hg002_compare.py vcf --diff diff.json --ref a.fa.gz --output ours.vcf
  python hg002_compare.py patch --ours ours.norm.vcf.gz --patch patch.norm.vcf.gz --output compare.json

lift: features of a GFF on release A are moved to release B by a tool (our
`lift`, LiftOn, Liftoff) and compared with the truth: the same features moved
through the official patch VCF (positions inside a changed span have no
truth). Features are matched by ID (or by type, parent and order when an ID
is missing). A feature type the tool never writes (LiftOn drops UTR
features) is counted apart from features missing among types it writes.
With --src-fasta and --dst-fasta, a feature placed off the patch position
but on the same sequence as in the source, where the patch position carries
another sequence, is counted apart (a patch can encode a shifted stretch as
substitutions, which moves no position).

  python hg002_compare.py lift --gff a.gff3 --patch patch.vcf.gz --lifted ours.gff3 [--lifted lifton.gff3 ...]
      --labels ours lifton --output lift.json
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from assemblytrace.sparsediff import liftover            # noqa: E402


def _open(p):
    return gzip.open(p, 'rt') if str(p).endswith('.gz') else open(p)


def cmd_vcf(a):
    from assemblytrace.core import load
    from assemblytrace.curation import changes_vcf
    pair = json.loads(Path(a.diff).read_text())
    A = load(a.ref)
    Path(a.output).write_text(changes_vcf(pair['events'], A, reference=a.ref))


def _records(path):
    out = Counter()
    with _open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split('\t', 6)
            for alt in f[4].split(','):
                out[(f[0], int(f[1]), f[3].upper(), alt.upper())] += 1
    return out


def _kind(ref, alt):
    return 'snv' if len(ref) == len(alt) == 1 else 'mnp' if len(ref) == len(alt) else 'del' if len(ref) > len(alt) else 'ins'


def cmd_patch(a):
    ours, patch = _records(a.ours), _records(a.patch)
    both = ours & patch
    only_o, only_p = ours - patch, patch - ours
    res = {'ours': sum(ours.values()), 'patch': sum(patch.values()), 'identical': sum(both.values()),
           'ours_only': sum(only_o.values()), 'patch_only': sum(only_p.values()),
           'identical_by_type': dict(Counter(_kind(r, x) for (_, _, r, x) in both.elements())),
           'ours_only_by_type': dict(Counter(_kind(r, x) for (_, _, r, x) in only_o.elements())),
           'patch_only_by_type': dict(Counter(_kind(r, x) for (_, _, r, x) in only_p.elements())),
           'ours_only_examples': [list(k) for k in list(only_o)[:10]],
           'patch_only_examples': [list(k) for k in list(only_p)[:10]]}
    Path(a.output).write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps({k: v for k, v in res.items() if not k.endswith('examples')}))


def patch_events(path):
    """Events (AssemblyTrace convention) per contig from a VCF whose REF/ALT may carry an anchor base."""
    by = defaultdict(list)
    with _open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            f = line.split('\t', 6)
            c, pos, ref, alt = f[0], int(f[1]), f[3].upper(), f[4].split(',')[0].upper()
            p = 0
            while p < min(len(ref), len(alt)) and ref[p] == alt[p]:
                p += 1
            r, x, start = ref[p:], alt[p:], pos + p
            if not r and not x:
                continue
            if not r:
                by[c].append({'contig': c, 'type': 'INS', 'ref_pos': start - 1, 'ref': '', 'alt': x})
            elif not x:
                by[c].append({'contig': c, 'type': 'DEL', 'ref_pos': start, 'ref': r, 'alt': ''})
            else:
                by[c].append({'contig': c, 'type': 'SNV' if len(r) == len(x) == 1 else 'COMPLEX',
                              'ref_pos': start, 'ref': r, 'alt': x})
    return {c: liftover(sorted(v, key=lambda e: e['ref_pos'])) for c, v in by.items()}


SYNONYMS = {'mRNA': 'transcript'}      # LiftOn writes protein-coding transcripts as mRNA


def _features(path, contigs=None):
    out = {}
    seen = Counter()
    with _open(path) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or (contigs and f[0] not in contigs):
                continue
            attrs = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
            key = attrs.get('ID')
            if not key:
                base = (f[2], attrs.get('Parent', ''))
                seen[base] += 1
                key = f'{f[2]}|{attrs.get("Parent", "")}|{seen[base]}'
            out[(key, SYNONYMS.get(f[2], f[2]))] = (f[0], int(f[3]), int(f[4]))
    return out


def _same_sequence(seqs, f_src, f_dst):
    A, B = seqs
    c, s, e = f_src
    c2, s2, e2 = f_dst
    return c in A and c2 in B and A[c][s - 1:e] == B[c2][s2 - 1:e2]


def cmd_lift(a):
    lifts = patch_events(a.patch)
    seqs = None
    if a.src_fasta and a.dst_fasta:
        from assemblytrace.core import load
        seqs = (load(a.src_fasta), load(a.dst_fasta))
    src = _features(a.gff, set(a.contigs) if a.contigs else None)
    truth = {}
    for k, (c, s, e) in src.items():
        f = lifts.get(c)
        truth[k] = (c, s, e) if f is None else (c, f(s), f(e))
    res = {'features': len(src), 'truth_defined': sum(1 for v in truth.values() if v[1] is not None and v[2] is not None),
           'moved': sum(1 for k, v in truth.items() if v[1] is not None and v[1:] != src[k][1:]), 'tools': {}}
    for label, path in zip(a.labels, a.lifted):
        got = _features(path, set(a.contigs) if a.contigs else None)
        emitted = {t for _, t in got}
        c = Counter()
        for k, t in truth.items():
            if t[1] is None or t[2] is None:
                c['no_truth'] += 1
                continue
            g = got.get(k)
            if g is None and k[1] not in emitted:
                c['type_not_written'] += 1              # the tool writes no feature of this type at all
            elif g is None:
                c['missing'] += 1
            elif g == t:
                c['exact'] += 1
            elif g[0] != t[0]:
                c['other_contig'] += 1
            elif seqs and _same_sequence(seqs, src[k], g) and not _same_sequence(seqs, src[k], t):
                c['patch_position_other_sequence'] += 1  # the tool keeps the feature's sequence, the patch position does not
            else:
                c['shifted'] += 1
        res['tools'][label] = dict(c)
    Path(a.output).write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps(res))


def main(argv=None):
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest='cmd', required=True)
    q = sub.add_parser('vcf'); q.add_argument('--diff', required=True); q.add_argument('--ref', required=True)
    q.add_argument('--output', required=True)
    q = sub.add_parser('patch'); q.add_argument('--ours', required=True); q.add_argument('--patch', required=True)
    q.add_argument('--output', required=True)
    q = sub.add_parser('lift'); q.add_argument('--gff', required=True); q.add_argument('--patch', required=True)
    q.add_argument('--lifted', action='append', required=True); q.add_argument('--labels', nargs='+', required=True)
    q.add_argument('--contigs', nargs='*'); q.add_argument('--output', required=True)
    q.add_argument('--src-fasta'); q.add_argument('--dst-fasta')
    a = p.parse_args(argv)
    {'vcf': cmd_vcf, 'patch': cmd_patch, 'lift': cmd_lift}[a.cmd](a)


if __name__ == '__main__':
    main()
