#!/usr/bin/env python3
"""Write the small deterministic example project under examples/project.

A synthetic genome (the truth) is assembled as a draft carrying 18 errors.
Polishing fixes all of them but introduces two new ones: a substitution and
a one-base deletion inside a gene. The project holds the draft, the polished
version, a renamed copy of the polished version, an annotation made on the
draft, proteins from the polished version, Illumina-like reads from the
truth (about 12x), an alignment of part of them to the polished version,
variant calls against the draft and QC summaries. AssemblyTrace should
attribute every file to its version, find that the reads support the 18
corrections and contradict the 2 new errors, and reconcile the truth.

usage: make_example_project.py [out_dir]
"""
from __future__ import annotations

import gzip
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from assemblytrace.annotation import _translate

RNG = random.Random(2026)
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}


def genome(n, length):
    return {f'ctg{i+1}': ''.join(RNG.choice('ACGT') for _ in range(length)) for i in range(n)}


def plant_orfs(seq, n, start=500, step=2500, length=600):
    seq = list(seq); spans = []
    for i in range(n):
        s = start + i * step
        body = []
        while len(body) < length - 6:
            c = ''.join(RNG.choice('ACGT') for _ in range(3))
            if c not in ('TAA', 'TAG', 'TGA'):
                body.append(c)
        orf = 'ATG' + ''.join(body) + 'TAA'
        seq[s - 1:s - 1 + len(orf)] = orf
        spans.append((s, s + len(orf) - 1))
    return ''.join(seq), spans


def mutate(seq, snvs, indels):
    seq = list(seq)
    for i, p in enumerate(sorted(RNG.sample(range(100, len(seq) - 100), snvs + indels))):
        if i < snvs:
            seq[p] = RNG.choice([c for c in 'ACGT' if c != seq[p]])
        elif i % 3:
            seq[p] = ''
        else:
            seq[p] = seq[p] + RNG.choice('ACGT')
    return ''.join(seq)


def carry(truth, version, spans):
    """Gene coordinates of the truth carried to a version (which may have indels)."""
    from assemblytrace.sparsediff import diff_sequences, liftover
    out = {}
    for c, sp in spans.items():
        lift = liftover(diff_sequences(truth[c], version[c], contig=c)['events'])
        out[c] = [(lift(s), lift(e)) for s, e in sp]
        if any(x is None for pair in out[c] for x in pair):
            raise RuntimeError('a gene end fell into a deleted base; change the seed')
    return out


def fasta(path, g, gz=False):
    text = ''.join(f'>{n}\n' + '\n'.join(s[i:i + 80] for i in range(0, len(s), 80)) + '\n' for n, s in g.items())
    if gz:
        with gzip.open(path, 'wt') as fh:
            fh.write(text)
    else:
        path.write_text(text)


def reads(path, g, n, length=150, error=0.005):
    names = list(g)
    with gzip.open(path, 'wt') as fh:
        for i in range(n):
            c = RNG.choice(names); s = g[c]
            start = RNG.randrange(0, len(s) - length)
            r = [x if RNG.random() > error else RNG.choice('ACGT') for x in s[start:start + length]]
            if RNG.random() < 0.5:
                r = [COMP[x] for x in reversed(r)]
            fh.write(f'@read{i}\n{"".join(r)}\n+\n{"I" * length}\n')


def sam(path, ref, sample, n, length=150):
    """Reads from the sample, header and coordinates from the reference version."""
    names = list(ref)
    with path.open('w') as fh:
        fh.write('@HD\tVN:1.6\tSO:unsorted\n')
        for c, s in ref.items():
            fh.write(f'@SQ\tSN:{c}\tLN:{len(s)}\n')
        fh.write('@PG\tID:bwa\tPN:bwa\tCL:bwa mem polished.fa.gz illumina.fastq.gz\n')
        for i in range(n):
            c = RNG.choice(names); s = sample[c]
            start = RNG.randrange(0, len(s) - length)
            fh.write(f'read{i}\t0\t{c}\t{start+1}\t60\t{length}M\t*\t0\t0\t{s[start:start+length]}\t{"I"*length}\n')


def n50(g):
    ls = sorted((len(s) for s in g.values()), reverse=True); half = sum(ls) / 2; c = 0
    for x in ls:
        c += x
        if c >= half:
            return x


def gff(path, g, spans):
    lines = ['##gff-version 3'] + [f'##sequence-region {c} 1 {len(s)}' for c, s in g.items()]
    prots = []; k = 0
    for c, sp in spans.items():
        for a, b in sp:
            k += 1
            lines += [f'{c}\t.\tgene\t{a}\t{b}\t.\t+\t.\tID=gene{k}',
                      f'{c}\t.\tmRNA\t{a}\t{b}\t.\t+\t.\tID=rna{k};Parent=gene{k}',
                      f'{c}\t.\tCDS\t{a}\t{b}\t.\t+\t0\tID=cds{k};Parent=rna{k};protein_id=prot{k}']
            prots.append((f'prot{k}', c, a, b))
    path.write_text('\n'.join(lines) + '\n')
    return prots


def faa(path, g, prots):
    with path.open('w') as fh:
        for pid, c, a, b in prots:
            fh.write(f'>{pid}\n{_translate(g[c][a-1:b])}\n')


def vcf(path, ref, n):
    with path.open('w') as fh:
        fh.write('##fileformat=VCFv4.2\n')
        for c, s in ref.items():
            fh.write(f'##contig=<ID={c},length={len(s)}>\n')
        fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        for c, s in ref.items():
            for p in sorted(RNG.sample(range(1, len(s)), n)):
                r = s[p - 1]
                fh.write(f'{c}\t{p}\t.\t{r}\t{RNG.choice([x for x in "ACGT" if x != r])}\t50\tPASS\t.\n')


def main(out):
    out = Path(out)
    for d in ('assembly', 'annotation', 'reads', 'qc'):
        (out / d).mkdir(parents=True, exist_ok=True)
    truth = genome(3, 20000); spans = {}
    for c in truth:
        truth[c], spans[c] = plant_orfs(truth[c], 6)
    v1 = {c: mutate(s, 4, 2) for c, s in truth.items()}            # draft: 18 errors
    v2 = dict(truth)                                                # polished: fixes them all ...
    a, b = spans['ctg2'][1][0] + 40, spans['ctg3'][3][0] + 90       # ... but adds two errors in genes
    v2['ctg2'] = v2['ctg2'][:a] + COMP[v2['ctg2'][a]] + v2['ctg2'][a + 1:]
    v2['ctg3'] = v2['ctg3'][:b] + v2['ctg3'][b + 1:]
    spans = {c: [(s, e) for s, e in sp] for c, sp in spans.items()}
    v3 = {f'scaffold_{i+1}': v2[c] for i, c in enumerate(v2)}
    fasta(out / 'assembly' / 'draft.fasta', v1)
    fasta(out / 'assembly' / 'polished.fa.gz', v2, gz=True)
    fasta(out / 'assembly' / 'final_renamed.fa', v3)
    gff(out / 'annotation' / 'genes.gff3', v1, carry(truth, v1, spans))
    v2_spans = carry(truth, v2, spans)                              # proteins predicted on the polished version
    prots, k = [], 0
    for c, sp in v2_spans.items():
        for a_, b_ in sp:
            k += 1
            if (b_ - a_ + 1) % 3 == 0:
                prots.append((f'prot{k}', c, a_, b_))
    faa(out / 'annotation' / 'proteins.faa', v2, prots)
    reads(out / 'reads' / 'illumina.fastq.gz', truth, 4800)
    sam(out / 'reads' / 'aligned.sam', v2, truth, 300)
    vcf(out / 'reads' / 'calls.vcf', v1, 15)
    total1 = sum(len(s) for s in v1.values()); total2 = sum(len(s) for s in v2.values())
    (out / 'qc' / 'quast_report.tsv').write_text(f'Assembly\tdraft\n# contigs (>= 0 bp)\t3\nTotal length (>= 0 bp)\t{total1}\nN50\t{n50(v1)}\n')
    (out / 'qc' / 'short_summary.busco.txt').write_text(f'# BUSCO version is: 5.8.0\n\tC:95.0%[S:94.0%,D:1.0%],F:2.0%,M:3.0%,n:100\n\t3\tNumber of scaffolds\n\t{total2}\tTotal length\n')
    (out / 'workflow').mkdir(exist_ok=True)
    (out / 'workflow' / 'polish.sh').write_text('#!/bin/bash\nset -euo pipefail\n'
                                                'medaka_consensus -i reads/ont.fastq.gz -d assembly/draft.fasta -o assembly/polished.fa.gz\n'
                                                "seqkit replace -p 'ctg' -r 'scaffold_' assembly/polished.fa.gz > assembly/final_renamed.fa\n")
    fasta(out.parent / f'{out.name}_truth.fasta', truth)               # outside the project: the answer key
    print(f'example project written to {out}')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / 'examples' / 'project')
