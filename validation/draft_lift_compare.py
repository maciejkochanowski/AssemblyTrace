#!/usr/bin/env python3
"""Lift of real gene models between assemblies of different layout, scored by an independent content oracle.

The gene models (Prodigal GFF, CDS records) are on assembly A. For each gene the oracle looks up its exact
sequence in B on both strands: a gene found once ('unique') or several times ('multi') has a known place,
so a tool's placement is 'exact' when B holds the source sequence there, 'boundary' when it overlaps a true
place with other ends, 'misplaced' when it lies elsewhere, 'missing' when not written. A gene whose sequence
B does not hold ('absent': changed between the versions, or broken by a contig end) has no known place and
is only counted as placed or missing. Nothing in the oracle uses any tool's coordinates.

usage: draft_lift_compare.py --a A.fa --b B.fa --gff A.gff --label NAME --out DIR
                             [--ours NAME=SRC_DIR ...] [--liftoff PATH] [--lifton PATH] [--threads N]
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

COMP = str.maketrans('ACGTN', 'TGCAN')


def rc(s):
    return s.translate(COMP)[::-1]


def fasta(p):
    out, name, buf = {}, None, []
    for line in open(p):
        if line.startswith('>'):
            if name:
                out[name] = ''.join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name:
        out[name] = ''.join(buf).upper()
    return out


def genes_of(gff):
    """CDS records of A: {id: (contig, start, end, strand)} (single-segment genes)."""
    out = {}
    for line in open(gff):
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'CDS':
            continue
        kv = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
        gid = kv.get('ID') or f'{f[0]}:{f[3]}-{f[4]}'
        out[gid] = (f[0], int(f[3]), int(f[4]), f[6])
    return out


def write_models(genes, path):
    """Gene/mRNA/exon/CDS hierarchy, which every lift tool reads."""
    rows = ['##gff-version 3']
    for gid, (c, s, e, st) in genes.items():
        rows += [f'{c}\tprodigal\tgene\t{s}\t{e}\t.\t{st}\t.\tID={gid}',
                 f'{c}\tprodigal\tmRNA\t{s}\t{e}\t.\t{st}\t.\tID={gid}.t;Parent={gid}',
                 f'{c}\tprodigal\texon\t{s}\t{e}\t.\t{st}\t.\tID={gid}.e;Parent={gid}.t',
                 f'{c}\tprodigal\tCDS\t{s}\t{e}\t.\t{st}\t0\tID={gid}.c;Parent={gid}.t']
    Path(path).write_text('\n'.join(rows) + '\n')


class Index:
    """All contigs of B joined (separated by a character no sequence holds) for one search per gene and strand."""

    def __init__(self, B):
        self.names, self.starts, at = list(B), [], 0
        for n in self.names:
            self.starts.append(at); at += len(B[n]) + 1
        self.text = '|'.join(B[n] for n in self.names)

    def occurrences(self, seq):
        import bisect
        out = []
        for x in {seq, rc(seq)}:
            i = self.text.find(x)
            while i != -1:
                k = bisect.bisect_right(self.starts, i) - 1
                s = i - self.starts[k]
                out.append((self.names[k], s + 1, s + len(x)))
                i = self.text.find(x, i + 1)
        return out


def placed_of(gff):
    got = {}
    if not gff or not Path(gff).exists():
        return got
    for line in open(gff):
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'CDS':
            continue
        kv = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
        gid = (kv.get('Parent') or kv.get('ID', '')).rsplit('.', 1)[0]
        if kv.get('ID', '').endswith('.c'):
            gid = kv['ID'][:-2]
        got.setdefault(gid, []).append((f[0], int(f[3]), int(f[4]), f[6], kv.get('at_lift')))
    return got


def score(A, B, genes, oracle, gff):
    """Counts over all genes with a known place, and over those the target holds exactly once."""
    got = placed_of(gff)
    keys = ('exact', 'boundary', 'misplaced', 'missing')
    res = {k: 0 for k in ('genes', 'known', *keys, 'absent', 'absent_placed', 'absent_missing')}
    one = {k: 0 for k in ('genes', *keys)}
    labels = {}                    # misplaced single-copy genes by the tool's own label (AssemblyTrace's at_lift)
    for gid, (c, s, e, st) in genes.items():
        res['genes'] += 1
        src = A[c][s - 1:e]
        src = src if st == '+' else rc(src)
        occ = oracle[gid]
        segs = got.get(gid)
        if not occ:
            res['absent'] += 1
            res['absent_placed' if segs else 'absent_missing'] += 1
            continue
        if not segs:
            k = 'missing'
        else:
            c2, s2, e2, st2 = segs[0][0], min(x[1] for x in segs), max(x[2] for x in segs), segs[0][3]
            seq = B.get(c2, '')[s2 - 1:e2]
            if (seq if st2 == '+' else rc(seq)) == src:
                k = 'exact'
            elif any(oc == c2 and min(oe, e2) - max(os_, s2) + 1 >= 0.5 * (oe - os_ + 1) for oc, os_, oe in occ):
                k = 'boundary'
            else:
                k = 'misplaced'
        res['known'] += 1; res[k] += 1
        if len(occ) == 1:
            one['genes'] += 1; one[k] += 1
            if k == 'misplaced':
                lab = segs[0][4] or 'none'
                labels[lab] = labels.get(lab, 0) + 1
    res['single_copy'] = one
    res['misplaced_labels'] = labels
    return res


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--a', required=True); p.add_argument('--b', required=True); p.add_argument('--gff', required=True)
    p.add_argument('--label', required=True); p.add_argument('--out', required=True)
    p.add_argument('--ours', action='append', default=[], help='NAME=SRC: an AssemblyTrace version to run (repeatable)')
    p.add_argument('--liftoff'); p.add_argument('--lifton'); p.add_argument('--threads', type=int, default=4)
    a = p.parse_args(argv)
    d = Path(a.out) / a.label
    d.mkdir(parents=True, exist_ok=True)
    A, B = fasta(a.a), fasta(a.b)
    genes = genes_of(a.gff)
    write_models(genes, d / 'genes.gff3')
    t0 = time.time()
    oracle, index = {}, Index(B)
    for gid, (c, s, e, st) in genes.items():
        src = A[c][s - 1:e]
        oracle[gid] = index.occurrences(src if st == '+' else rc(src))
    row = {'label': a.label, 'a_contigs': len(A), 'b_contigs': len(B), 'oracle_s': round(time.time() - t0, 1),
           'known_unique': sum(1 for v in oracle.values() if len(v) == 1),
           'known_multi': sum(1 for v in oracle.values() if len(v) > 1)}
    for spec in a.ours:
        name, src = spec.split('=', 1)
        env = dict(os.environ, PYTHONPATH=src)
        t0 = time.time()
        r = subprocess.run([sys.executable, '-m', 'assemblytrace', 'lift', str(d / 'genes.gff3'), '--from', a.a, '--to', a.b,
                            '--output', str(d / f'{name}.gff3')], capture_output=True, text=True, env=env)
        row[name] = score(A, B, genes, oracle, d / f'{name}.gff3')
        row[name]['s'] = round(time.time() - t0, 1)
        if r.returncode:
            row[name]['error'] = r.stderr[-500:]
    if a.liftoff:
        t0 = time.time()
        r = subprocess.run([a.liftoff, '-g', str(d / 'genes.gff3'), '-o', str(d / 'liftoff.gff3'), '-p', str(a.threads),
                            '-dir', str(d / 'liftoff_tmp'), '-u', str(d / 'liftoff.unmapped'), a.b, a.a],
                           capture_output=True, text=True)
        row['liftoff'] = score(A, B, genes, oracle, d / 'liftoff.gff3'); row['liftoff']['s'] = round(time.time() - t0, 1)
        if not (d / 'liftoff.gff3').exists():
            row['liftoff']['error'] = (r.stderr or r.stdout)[-800:]
    if a.lifton:
        t0 = time.time()
        r = subprocess.run([a.lifton, '-g', str(d / 'genes.gff3'), '-o', str(d / 'lifton.gff3'), '-t', str(a.threads),
                            str(Path(a.b).resolve()), str(Path(a.a).resolve())], capture_output=True, text=True, cwd=d)
        row['lifton'] = score(A, B, genes, oracle, d / 'lifton.gff3'); row['lifton']['s'] = round(time.time() - t0, 1)
        if not (d / 'lifton.gff3').exists():
            row['lifton']['error'] = (r.stderr or r.stdout)[-800:]
    for x in d.iterdir():                      # the tools' working directories hold many small files
        if x.is_dir():
            shutil.rmtree(x, ignore_errors=True)
    (d / 'row.json').write_text(json.dumps(row, indent=1))
    print(json.dumps(row))


if __name__ == '__main__':
    main()
