#!/usr/bin/env python3
"""Synthetic projects of known lineage for the lineage benchmark (validation protocol, lineage).

Each seed draws a genealogy of polished versions from one draft: a random tree in which every step is one
tool, applied with the header and layout behaviour that tool has in real projects (checked on the C. elegans
and development projects): Polypolish appends ' polypolish' to each header and keeps contigs and order;
Racon writes its LN/RC/XC tags, keeps the order and may drop contigs; Medaka removes descriptions and sorts
contigs by length; pypolca and an unnamed tool keep the headers. Each step corrects a share of the draft's
planted errors (the same errors for every branch, as real polishers converge) and adds a few of its own.
Then the project is made harder: one version may be left out (its children keep it as an unrecorded
ancestor), file times are shuffled, and the release may or may not be declared. Half of the projects record
some steps in a shell script with variables and loops.

The tool's claims are scored with lineage_eval: a claim naming a version that is neither the true parent nor,
when the parent was left out, a true ancestor is wrong.

usage: synthetic_lineage.py --seeds 1-100 --out DIR
"""
from __future__ import annotations

import argparse
import json
import os
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))

from assemblytrace.project import run_project  # noqa: E402

BASES = 'ACGT'
TOOLS = ('polypolish', 'racon', 'medaka', 'pypolca', 'other')


def _rand(rng, n):
    return ''.join(rng.choice(BASES) for _ in range(n))


def _apply(seq, edits):
    s = list(seq)
    for p, kind, b in sorted(edits, reverse=True):
        if p >= len(s):
            continue
        if kind == 'snv':
            s[p] = b if b != s[p] else BASES[(BASES.index(s[p]) + 1) % 4]
        elif kind == 'ins':
            s.insert(p, b)
        else:
            del s[p]
    return ''.join(s)


def make(seed, root):
    rng = random.Random(seed)
    n_contigs = rng.randint(3, 9)
    truth = {f'contig_{i}': _rand(rng, rng.randint(3000, 12000)) for i in range(1, n_contigs + 1)}
    errors = {c: [(rng.randrange(50, len(s) - 50), rng.choice(('snv', 'ins', 'del')), rng.choice(BASES))
                  for _ in range(rng.randint(10, 40))] for c, s in truth.items()}
    draft = {c: _apply(s, errors[c]) for c, s in truth.items()}
    # versions: list of dicts {name, parent, tool, contigs {name: (desc, seq)}, order}
    vs = [{'name': 'draft', 'parent': None, 'tool': None,
           'contigs': {c: ('', s) for c, s in draft.items()}, 'order': list(draft)}]
    n = rng.randint(2, 7)
    for i in range(n):
        par = rng.choice(vs)
        tool = rng.choice(TOOLS)
        order = list(par['order'])
        contigs = {}
        drop = set()
        if tool == 'racon' and len(order) > 2 and rng.random() < 0.5:
            drop = set(rng.sample(order, rng.randint(1, max(1, len(order) // 4))))
        for c in order:
            if c in drop:
                continue
            desc, seq = par['contigs'][c]
            own = [(rng.randrange(50, max(51, len(seq) - 50)), rng.choice(('snv', 'ins', 'del')), rng.choice(BASES))
                   for _ in range(rng.randint(0, 4))]
            seq2 = _apply(seq, own)
            if tool == 'polypolish':
                desc2 = (desc + ' polypolish').strip()
            elif tool == 'racon':
                desc2 = f'LN:i:{len(seq2)} RC:i:{rng.randint(20, 400)} XC:f:{rng.uniform(0.9, 1):.6f}'
            elif tool == 'medaka':
                desc2 = ''
            else:
                desc2 = desc
            contigs[c] = (desc2, seq2)
        order = [c for c in order if c not in drop]
        if all(contigs[c][1] == par['contigs'][c][1] for c in order):      # every step changes some base
            c = rng.choice(order)
            d0, s0 = contigs[c]
            p0 = rng.randrange(50, len(s0) - 50)
            contigs[c] = (d0, s0[:p0] + BASES[(BASES.index(s0[p0]) + 1) % 4] + s0[p0 + 1:])
        if tool == 'medaka':
            order = sorted(order, key=lambda c: -len(contigs[c][1]))
        vs.append({'name': f'{tool}_{i + 1}', 'parent': par['name'], 'tool': tool, 'contigs': contigs, 'order': order})
    by = {v['name']: v for v in vs}
    withheld = None
    inner = [v['name'] for v in vs[1:] if any(w['parent'] == v['name'] for w in vs)]
    if inner and rng.random() < 0.4:
        withheld = rng.choice(inner)
    leaves = [v['name'] for v in vs if not any(w['parent'] == v['name'] for w in vs)]
    declare = rng.choice(leaves) if len(leaves) == 1 or rng.random() < 0.5 else None
    if declare == withheld:
        declare = None
    script = rng.random() < 0.5
    asm = root / 'assembly'
    asm.mkdir(parents=True, exist_ok=True)
    kept = [v for v in vs if v['name'] != withheld]
    times = list(range(1000, 1000 + 100 * len(kept), 100))
    rng.shuffle(times)
    for v, t in zip(kept, times):
        path = asm / f'{v["name"]}.fasta'
        path.write_text(''.join(f'>{c}{(" " + v["contigs"][c][0]) if v["contigs"][c][0] else ""}\n{v["contigs"][c][1]}\n'
                                for c in v['order']))
        os.utime(path, (t, t))
    recorded = []
    if script:
        lines = ['#!/bin/bash', 'T=4', 'A=assembly']
        steps = [v for v in kept[1:] if v['parent'] != withheld and rng.random() < 0.6]
        for v in steps:
            cmd = {'polypolish': 'polypolish polish $A/{p}.fasta il_1f.sam il_2f.sam > $A/{c}.fasta',
                   'racon': 'racon -t $T reads.fq.gz {c}.paf $A/{p}.fasta > $A/{c}.fasta',
                   'medaka': 'medaka_consensus -i reads.fq.gz -d $A/{p}.fasta -o work/{c} -t $T\ncp work/{c}/consensus.fasta $A/{c}.fasta',
                   'pypolca': 'pypolca run -a $A/{p}.fasta -1 r1.fq.gz -2 r2.fq.gz -t $T -o work/pp_{c}\ncp work/pp_{c}/pypolca_corrected.fasta $A/{c}.fasta',
                   'other': 'polish_tool --in $A/{p}.fasta --out $A/{c}.fasta'}[v['tool']]
            lines += cmd.format(p=v['parent'], c=v['name']).split('\n')
            recorded.append(v['name'])
        (root / 'workflow').mkdir(exist_ok=True)
        (root / 'workflow' / 'polish.sh').write_text('\n'.join(lines) + '\n')
    # truth: the nearest kept ancestor (the parent, or its parent when the parent was left out)
    def kept_parent(name):
        p = by[name]['parent']
        while p == withheld and p is not None:
            p = by[p]['parent']
        return p
    with open(root.parent / 'truth.tsv', 'w') as fh:
        for v in kept:
            p = kept_parent(v['name']) if v['parent'] else None
            fh.write(f'assembly/{v["name"]}.fasta\t{"assembly/" + p + ".fasta" if p else "-"}\n')
    meta = {'seed': seed, 'versions': [{k: v[k] for k in ('name', 'parent', 'tool')} for v in vs], 'withheld': withheld,
            'declared': declare, 'script': script, 'recorded_steps': recorded}
    (root.parent / 'meta.json').write_text(json.dumps(meta) + '\n')
    return meta


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--seeds', required=True); p.add_argument('--out', required=True)
    a = p.parse_args(argv)
    lo, hi = (int(x) for x in a.seeds.split('-'))
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import lineage_eval
    rows = []
    for seed in range(lo, hi + 1):
        d = Path(a.out) / f's{seed:04d}'
        if d.exists():
            import shutil
            shutil.rmtree(d)
        meta = make(seed, d / 'project')
        run_project(d / 'project', d / 'audit', quiet=True,
                    latest=f'assembly/{meta["declared"]}.fasta' if meta['declared'] else None)
        lineage_eval.main(['--scan', str(d / 'audit'), '--truth', str(d / 'truth.tsv'), '--label', f's{seed}',
                           '--output', str(d / 'lin.json')])
        r = json.loads((d / 'lin.json').read_text())
        r['meta'] = meta
        rows.append(r)
    Path(a.out, f'synthetic_lineage_{lo}_{hi}.json').write_text(json.dumps(rows) + '\n')


if __name__ == '__main__':
    main()
