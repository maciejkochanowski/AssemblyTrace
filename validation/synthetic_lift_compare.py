#!/usr/bin/env python3
"""Lift of synthetic genes by AssemblyTrace, Liftoff and LiftOn, scored against the source sequence.

For each case directory written by ``synthetic_suite.py --keep`` (a.fa, b.fa, genes.gff3,
genes_truth.json), each tool's lifted CDS is spliced from B: 'exact' when it equals the source CDS
(reverse complemented for a reversed contig, any strand accepted for genes inside an inversion),
'misplaced' when a gene untouched by any edit lands on other sequence, 'changed' for a touched
gene placed elsewhere than the identical sequence, 'missing' when not written.

usage: synthetic_lift_compare.py CASE_DIR [CASE_DIR ...] --liftoff PATH --lifton PATH --threads N
"""
import argparse
import json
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


def cds_of(gff):
    got = {}
    for line in open(gff):
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'CDS':
            continue
        attrs = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
        gid = (attrs.get('ID') or attrs.get('Parent', '')).split('.')[0]
        got.setdefault(gid, []).append((f[0], int(f[3]), int(f[4]), f[6]))
    return got


def score(d, gff):
    A, B = fasta(d / 'a.fa'), fasta(d / 'b.fa')
    truth = json.loads((d / 'genes_truth.json').read_text())
    got = cds_of(gff) if gff and Path(gff).exists() else {}
    res = {'genes': len(truth), 'untouched': 0, 'exact': 0, 'untouched_exact': 0, 'misplaced': 0, 'missing': 0,
           'untouched_missing': 0, 'touched_placed': 0}
    for gid, t in truth.items():
        src = A[t['contig']][t['start'] - 1:t['end']]
        src = src if t['strand'] == '+' else rc(src)
        res['untouched'] += not t['touched']
        segs = got.get(gid)
        if not segs:
            res['missing'] += 1; res['untouched_missing'] += not t['touched']; continue
        c, s, e, st = segs[0][0], min(x[1] for x in segs), max(x[2] for x in segs), segs[0][3]
        seq = B.get(c, '')[s - 1:e]
        seq = seq if st == '+' else rc(seq)
        if seq == src:
            res['exact'] += 1; res['untouched_exact'] += not t['touched']
        elif not t['touched']:
            res['misplaced'] += 1
        else:
            res['touched_placed'] += 1
    return res


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('cases', nargs='+'); p.add_argument('--liftoff'); p.add_argument('--lifton')
    p.add_argument('--threads', type=int, default=4); p.add_argument('--out', required=True)
    a = p.parse_args(argv)
    rows = []
    for c in a.cases:
        d = Path(c)
        if not (d / 'genes_truth.json').exists():
            continue
        row = {'case': d.name}
        t0 = time.time()
        subprocess.run([sys.executable, '-m', 'assemblytrace', 'lift', str(d / 'genes.gff3'), '--from', str(d / 'a.fa'),
                        '--to', str(d / 'b.fa'), '--output', str(d / 'ours.gff3')], check=False, capture_output=True)
        row['ours'] = score(d, d / 'ours.gff3'); row['ours']['s'] = round(time.time() - t0, 1)
        if a.liftoff:
            t0 = time.time()
            subprocess.run([a.liftoff, '-g', str(d / 'genes.gff3'), '-o', str(d / 'liftoff.gff3'), '-p', str(a.threads),
                            '-dir', str(d / 'liftoff_tmp'), '-u', str(d / 'liftoff.unmapped'), str(d / 'b.fa'), str(d / 'a.fa')],
                           check=False, capture_output=True)
            row['liftoff'] = score(d, d / 'liftoff.gff3'); row['liftoff']['s'] = round(time.time() - t0, 1)
        if a.lifton:
            t0 = time.time()
            subprocess.run([a.lifton, '-g', str(d / 'genes.gff3'), '-o', str(d / 'lifton.gff3'), '-t', str(a.threads),
                            str(d / 'b.fa'), str(d / 'a.fa')], check=False, capture_output=True, cwd=d)
            row['lifton'] = score(d, d / 'lifton.gff3'); row['lifton']['s'] = round(time.time() - t0, 1)
        rows.append(row)
        print(json.dumps(row), flush=True)
    Path(a.out).write_text(json.dumps(rows, indent=1))


if __name__ == '__main__':
    main()
