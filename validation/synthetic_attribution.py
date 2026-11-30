#!/usr/bin/env python3
"""Synthetic attribution projects with hard cases and a known truth.

A truth genome is sequenced in silico (Illumina-like pairs and ONT-like reads);
assembly versions are the truth with version-specific differences, as polishing
rounds leave them. For every version, files are made by real tools under
neutral names: minimap2 alignments (short and long reads, with or without MD
tags), bcftools calls, Pyrodigal genes and proteins (Prodigal-style headers
with coordinates, and Prokka-style proteins whose identifiers repeat across
runs), a QUAST-format report, and a subset FASTA. One version is withheld from
the project, so its files are negative controls.

Cases (each can be combined with any seed):
  standard              six versions of distinct lengths
  equal_lengths         every version has the same contig lengths (substitutions and balanced indels)
  near_identical        two versions one substitution apart, in a gene; two one apart, intergenic
  withheld_same_layout  the withheld version has the names and lengths of a listed one
  renamed_copy          one version is a renamed copy of another (identical sequences)
  rotated_version       one version is another rotated to a new start
  plasmids              a chromosome and two plasmids per version
  bam_without_md        alignments written without MD tags
  sparse_vcf            VCFs reduced to 10 records away from changed sites
  mixed_vcf             a VCF concatenated from calls against two versions

usage: synthetic_attribution.py --out DIR --minimap2 PATH [--cases ...] [--seed 1] [--size 400000]
"""
from __future__ import annotations

import argparse
import gzip
import json
import random
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from synthetic_suite import genome, rand_seq, rc, apply_edits, random_edits, write_fasta  # noqa: E402

CASES = ['standard', 'equal_lengths', 'near_identical', 'withheld_same_layout', 'renamed_copy', 'rotated_version',
         'plasmids', 'bam_without_md', 'sparse_vcf', 'mixed_vcf']


def balanced_edits(r, a, n):
    """Substitutions and insertion/deletion pairs of equal size close together: lengths unchanged."""
    edits = []
    for p in sorted(r.sample(range(2000, len(a) - 2000, 97), n)):
        if r.random() < 0.6:
            edits.append((p, p + 1, r.choice([c for c in 'ACGT' if c != a[p]])))
        else:
            k = r.randint(1, 3)
            edits.append((p, p, rand_seq(r, k, 0.5)))
            edits.append((p + 40, p + 40 + k, ''))
    edits.sort()
    out, end = [], -1
    for e in edits:
        if e[0] > end + 1:
            out.append(e); end = max(e[1], e[0])
    return out


def versions_for(case, r, size):
    """{name: {contig: seq}} plus the name of the withheld version and the truth genome."""
    contigs = {'chr': genome(r, size, 0.5)[0]}
    if case == 'plasmids':
        contigs['pA'] = genome(r, size // 10, 0.45)[0]
        contigs['pB'] = genome(r, size // 25, 0.40)[0]
    truth = contigs
    V = {}
    draft = {c: apply_edits(s, random_edits(r, s, max(20, len(s) // 2000)))[0] for c, s in truth.items()}
    names = ['draft', 'medaka', 'polypolish_50', 'polypolish_5', 'pypolca_50', 'pypolca_5', 'pypolca-careful_5']
    for i, n in enumerate(names):
        if case == 'equal_lengths':
            V[n] = {c: apply_edits(s, balanced_edits(r, s, 40))[0] for c, s in truth.items()}
        else:
            V[n] = {c: apply_edits(s, random_edits(r, s, max(5, len(s) // (4000 + 1500 * i))))[0] for c, s in draft.items()}
    if case == 'near_identical':
        base = V['polypolish_50']['chr']
        p = len(base) // 3
        V['pypolca_50'] = {'chr': base[:p] + ('A' if base[p] != 'A' else 'C') + base[p + 1:]}
        q = len(base) // 3 * 2
        V['pypolca_5'] = {'chr': base[:q] + ('G' if base[q] != 'G' else 'T') + base[q + 1:]}
    withheld = 'pypolca-careful_5'
    if case == 'withheld_same_layout':
        src = V['medaka']['chr']
        V[withheld] = {'chr': apply_edits(src, balanced_edits(r, src, 30))[0]}
    if case == 'renamed_copy':
        V['pypolca_50'] = {('contig_1' if c == 'chr' else c): s for c, s in V['polypolish_50'].items()}
    if case == 'rotated_version':
        s = V['medaka']['chr']; off = int(len(s) * 0.4)
        V['medaka_reoriented'] = {'chr': s[off:] + s[:off]}
        V.pop('pypolca_5')
    return V, withheld, truth


def simulate_reads(r, truth, out, *, depth_sr=6, depth_lr=6):
    """Illumina-like 2x150 pairs (0.1% substitutions) and ONT-like reads (5 kb, 3% errors)."""
    total = sum(len(s) for s in truth.values())
    with open(out / 'r1.fq', 'w') as f1, open(out / 'r2.fq', 'w') as f2:
        for i in range(total * depth_sr // 300):
            c = r.choices(list(truth), weights=[len(s) for s in truth.values()])[0]; s = truth[c]
            p = r.randrange(0, len(s) - 500); frag = s[p:p + r.randint(300, 450)]
            a, b = frag[:150], rc(frag)[:150]
            if r.random() < 0.5:
                a, b = b, a
            a = ''.join(x if r.random() > 0.001 else r.choice('ACGT') for x in a)
            f1.write(f'@p{i}/1\n{a}\n+\n{"I" * len(a)}\n'); f2.write(f'@p{i}/2\n{b}\n+\n{"I" * len(b)}\n')
    with open(out / 'ont.fq', 'w') as fo:
        for i in range(total * depth_lr // 5000):
            c = r.choices(list(truth), weights=[len(s) for s in truth.values()])[0]; s = truth[c]
            p = r.randrange(0, max(1, len(s) - 6000)); read = s[p:p + r.randint(2000, 8000)]
            if r.random() < 0.5:
                read = rc(read)
            o = []
            for x in read:
                u = r.random()
                if u < 0.01:
                    continue
                if u < 0.02:
                    o.append(x + r.choice('ACGT'))
                elif u < 0.03:
                    o.append(r.choice('ACGT'))
                else:
                    o.append(x)
            q = ''.join(o)
            fo.write(f'@o{i}\n{q}\n+\n{"5" * len(q)}\n')


def run(cmd, **kw):
    return subprocess.run(cmd, check=True, **kw)


def make_files(mm2, ref_seqs, tmp, files, sid, *, md=True, prokka_ids=False):
    import pysam
    from pysam import bcftools as pbcf
    import pyrodigal
    ref = tmp / f'{sid}.ref.fa'
    write_fasta(ref, ref_seqs)
    for kind, preset, reads in (('ill', 'sr', ['r1.fq', 'r2.fq']), ('ont', 'map-ont', ['ont.fq'])):
        sam = tmp / f'{sid}.{kind}.sam'
        with open(sam, 'w') as fh:
            run([mm2, '-t', '4', '-a', '-x', preset] + (['--MD'] if md else []) + [str(ref)] + [str(tmp / x) for x in reads],
                stdout=fh, stderr=subprocess.DEVNULL)
        lines = [l for l in open(sam) if not l.startswith('@PG')]
        open(sam, 'w').writelines(lines)
        bam = files / f'{sid}.{kind}.bam'
        pysam.sort('-o', str(bam), str(sam)); pysam.index(str(bam))
        sam.unlink()
    pysam.faidx(str(ref))
    vcf = pbcf.mpileup('--no-version', '-f', str(ref), str(files / f'{sid}.ill.bam'))
    (tmp / 'mp.vcf').write_text(vcf)
    calls = pbcf.call('--no-version', '-mv', str(tmp / 'mp.vcf'))
    calls = ''.join(l + '\n' for l in calls.splitlines() if not l.startswith(('##reference', '##bcftools', '##source')))
    (files / f'{sid}.vcf').write_text(calls)
    gff, faa, faa2, gff2 = ['##gff-version 3'], [], [], ['##gff-version 3']
    k = 0
    for c, s in ref_seqs.items():
        finder = pyrodigal.GeneFinder(meta=len(s) < 20000)
        if len(s) >= 20000:
            finder.train(s.encode())
        genes = finder.find_genes(s.encode())
        for i, g in enumerate(genes, 1):
            k += 1
            strand = '+' if g.strand == 1 else '-'
            gid = f'{list(ref_seqs).index(c) + 1}_{i}'
            gff.append(f'{c}\tProdigal_v2.6.3\tCDS\t{g.begin}\t{g.end}\t{g.score:.1f}\t{strand}\t0\tID={gid};partial={int(g.partial_begin)}{int(g.partial_end)}')
            prot = g.translate()
            prot = prot if prot.endswith('*') else prot + '*'
            faa.append(f'>{c}_{i} # {g.begin} # {g.end} # {g.strand} # ID={gid};partial={int(g.partial_begin)}{int(g.partial_end)}\n{prot}')
            loc = f'LOCUS_{k:05d}'
            gff2.append(f'{c}\tProkka:002006\tCDS\t{g.begin}\t{g.end}\t.\t{strand}\t0\tID={loc};locus_tag={loc};product=hypothetical protein')
            faa2.append(f'>{loc} hypothetical protein\n{prot.rstrip("*")}')
    (files / f'{sid}.gff').write_text('\n'.join(gff) + '\n')
    (files / f'{sid}.faa').write_text('\n'.join(faa) + '\n')
    (files / f'{sid}.prokka.gff').write_text('\n'.join(gff2) + '\n')
    (files / f'{sid}.prokka.faa').write_text('\n'.join(faa2) + '\n')
    lens = sorted((len(s) for s in ref_seqs.values()), reverse=True)
    tot = sum(lens); acc = 0; n50 = lens[0]
    for x in lens:
        acc += x
        if acc * 2 >= tot:
            n50 = x; break
    gc = 100 * sum(s.count('G') + s.count('C') for s in ref_seqs.values()) / tot
    rows = [('Assembly', 'assembly'), ('# contigs (>= 0 bp)', len(lens)), ('# contigs (>= 1000 bp)', sum(x >= 1000 for x in lens)),
            ('Total length (>= 0 bp)', tot), ('Total length (>= 1000 bp)', sum(x for x in lens if x >= 1000)),
            ('# contigs', sum(x >= 500 for x in lens)), ('Largest contig', lens[0]), ('Total length', sum(x for x in lens if x >= 500)),
            ('GC (%)', f'{gc:.2f}'), ('N50', n50), ('L50', 1), ("# N's per 100 kbp", '0.00')]
    (files / f'{sid}.quast.tsv').write_text(''.join(f'{a}\t{b}\n' for a, b in rows))
    kinds = ['ill.bam', 'ont.bam', 'vcf', 'gff', 'faa', 'prokka.gff', 'prokka.faa', 'quast.tsv']
    if len(ref_seqs) > 1:                        # one replicon of a multi-replicon version: a file made from it
        last = list(ref_seqs)[-1]
        write_fasta(files / f'{sid}.subset.fa', {last: ref_seqs[last]})
        kinds.append('subset.fa')
    return kinds


def build(case, out, mm2, seed, size):
    r = random.Random(f'{case}:{seed}')
    d = Path(out) / f'{case}_s{seed}'
    if d.exists():
        shutil.rmtree(d)
    proj, tmp = d / 'project', d / 'tmp'
    (proj / 'assembly').mkdir(parents=True); (proj / 'files').mkdir(); tmp.mkdir()
    V, withheld, truth = versions_for(case, r, size)
    simulate_reads(r, truth, tmp)
    rows = []
    for i, (name, seqs) in enumerate(V.items(), 1):
        sid = f's{i:02d}'
        if name != withheld:
            write_fasta(proj / 'assembly' / f'{name}.fasta', seqs)
        kinds = make_files(mm2, seqs, tmp, proj / 'files', sid, md=(case != 'bam_without_md'))
        src = 'withheld' if name == withheld else f'assembly/{name}.fasta'
        rows += [(f'files/{sid}.{k}', src) for k in kinds]
        if case == 'sparse_vcf':
            p = proj / 'files' / f'{sid}.vcf'
            lines = p.read_text().splitlines(True)
            head = [l for l in lines if l.startswith('#')]; body = [l for l in lines if not l.startswith('#')]
            p.write_text(''.join(head + body[:10]))
    if case == 'mixed_vcf':
        a = (proj / 'files' / 's02.vcf').read_text().splitlines(True)
        b = [l for l in (proj / 'files' / 's05.vcf').read_text().splitlines(True) if not l.startswith('#')]
        (proj / 'files' / 'mixed.vcf').write_text(''.join(a + b))
        rows.append(('files/mixed.vcf', 'mixed'))
    (d / 'truth.tsv').write_text(''.join(f'{a}\t{b}\n' for a, b in rows))
    shutil.rmtree(tmp)
    return d


def score_result(r, truth):
    """Score an already-completed scan without executing it or writing files.

    ``truth`` must come from the duplicate-checking ``load_truth`` reader when
    read from a file. Candidate IDs and file mappings use the same validation
    as the real-project scorer. Outcome names retain the synthetic protocol.
    """
    from attribution_real import version_index, attribution_index, same_content
    vid, content = version_index(r['graph']['versions'])
    att = attribution_index(r['attributions'], content)
    for rel, made_from in truth.items():
        if made_from not in ('withheld', 'mixed') and made_from not in vid:
            raise ValueError(f'Truth for {rel!r} names an assembly absent from the version mapping: {made_from!r}')
    out = []
    for rel, mf in truth.items():
        a = att.get(rel, {}).get('attribution', {'status': 'not_scanned'})
        st = a['status']; best = a.get('best'); best = best if isinstance(best, list) else ([best] if best else [])
        kind = rel.split('.', 1)[1]
        if mf == 'withheld':
            res = 'withheld_detected' if st in ('matches_no_version', 'inconsistent_with_every_version') else \
                'withheld_assigned_confident' if st in ('decisive', 'very_strong', 'strong') else \
                'withheld_assigned_weak' if st in ('substantial', 'weak') else 'withheld_undecided'
            covered = None
        elif mf == 'mixed':
            res = 'mixed_flagged' if st in ('conflicting_evidence', 'inconsistent_with_every_version', 'matches_no_version') else f'mixed_{st}'
            covered = None
        else:
            tv = vid[mf]
            same = bool(best) and all(same_content(b, tv, content) for b in best)
            covered = bool(best) and any(same_content(b, tv, content) for b in best)
            if st in ('no_evidence', 'not_scanned', 'not_version_bound'):
                res = st
            elif same:
                res = 'correct_tied_identical' if st == 'undecided' else \
                    'correct_confident' if st in ('decisive', 'very_strong', 'strong') else 'correct_weak'
            elif st == 'undecided' and covered:
                res = 'undecided_covering_truth'
            elif st in ('decisive', 'very_strong', 'strong'):
                res = 'wrong_confident'
            elif st in ('substantial', 'weak'):
                res = 'wrong_weak'
            else:
                res = f'other_{st}'
        out.append({'file': rel, 'kind': kind, 'truth': mf, 'status': st, 'best': best, 'result': res, 'covered': covered,
                    'basis': a.get('basis'), 'capped_from': a.get('capped_from')})
    return out


def score(d):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
    from assemblytrace.project import run_project
    from attribution_real import load_truth
    d = Path(d)
    truth = load_truth(d / 'truth.tsv')
    r = run_project(d / 'project', d / 'audit', quiet=True)
    out = score_result(r, truth)
    (d / 'scored.json').write_text(json.dumps(out, indent=1))
    return out


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--out', required=True); p.add_argument('--minimap2', required=True)
    p.add_argument('--cases', default=','.join(CASES)); p.add_argument('--seed', type=int, default=1)
    p.add_argument('--size', type=int, default=400_000); p.add_argument('--score-only', action='store_true')
    a = p.parse_args(argv)
    from collections import Counter
    allrows = []
    for c in a.cases.split(','):
        d = Path(a.out) / f'{c}_s{a.seed}'
        if not a.score_only:
            build(c, a.out, a.minimap2, a.seed, a.size)
        rows = score(d)
        for x in rows:
            x['case'] = c
        allrows += rows
        cnt = Counter(x['result'] for x in rows)
        bad = [x for x in rows if x['result'].startswith(('wrong', 'withheld_assigned_confident'))]
        print(f'{c:22s} ' + ' '.join(f'{k}={v}' for k, v in sorted(cnt.items())), flush=True)
        for x in bad:
            print('    BAD', x['file'], x['truth'], x['status'], x['best'], x['basis'])
    Path(a.out, f'synthetic_attribution_seed{a.seed}.json').write_text(json.dumps(allrows))


if __name__ == '__main__':
    main()
