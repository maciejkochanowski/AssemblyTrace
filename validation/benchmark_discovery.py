"""Reproducible, bounded alignment-to-event benchmark.

Two distinct estimands:
  1. Conditional recall on published error-enriched biological windows.
  2. Engineering correctness on real-genome windows with *introduced* edits.

Neither is unbiased whole-genome biological polishing sensitivity.
"""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
from datetime import date
import hashlib
import json
from pathlib import Path
import random
import sys

from Bio.Align import PairwiseAligner
from scipy.stats import beta
from assemblytrace.change import parse_cs_paf
from assemblytrace.core import _contigs
from validation.validate_independent_alignment_pipeline import cs_from_alignment
from validation.validate_published_truth_windows import independent_events

SCORES = {'match': 2, 'mismatch': -3, 'gap_open': -5, 'gap_extend': -1}
SEED = 20261008


def interval(success: int, n: int):
    """Two-sided exact Clopper-Pearson descriptive interval; iid assumption NOT justified."""
    if n == 0:
        return None
    return [float(beta.ppf(.025, success, n - success + 1)) if success else 0.0,
            float(beta.ppf(.975, success + 1, n - success)) if success < n else 1.0]


def digest(path: Path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def independent_alignment(records, directory):
    """Biopython alignment generates cs; AssemblyTrace only extracts events."""
    directory.mkdir(parents=True, exist_ok=True)
    aligner = PairwiseAligner(mode='global', match_score=2, mismatch_score=-3,
                              open_gap_score=-5, extend_gap_score=-1)
    before = directory / 'before.fa'
    after = directory / 'after.fa'
    paf = directory / 'independent_alignments.paf'
    counts = []
    with before.open('w') as bf, after.open('w') as af, paf.open('w') as pf:
        for name, old, new, label, group in records:
            bf.write(f'>{name}\n{old}\n')
            af.write(f'>{name}\n{new}\n')
            alignments = aligner.align(old, new)
            counts.append(len(alignments))
            cs = cs_from_alignment(alignments[0], old, new)
            pf.write(f'{name}\t{len(new)}\t0\t{len(new)}\t+\t{name}\t{len(old)}\t0\t{len(old)}\t{min(len(old),len(new))}\t{max(len(old),len(new))}\t60\tcs:Z:{cs}\n')
    parsed = parse_cs_paf(paf, before=before, after=after)
    return parsed, counts, {'before': str(before), 'after': str(after), 'paf': str(paf)}


def score(records, parsed, counts, *, label):
    truth = Counter()
    for name, old, new, expected, group in records:
        if expected:
            truth[(name, expected[0], expected[1])] += 1
    got = Counter((v['contig'], v['type'], max(len(v['ref']), len(v['alt']))) for v in parsed['variants'])
    tp = sum((truth & got).values())
    fn = sum((truth - got).values())
    fp = sum((got - truth).values())
    per_type = {}
    for kind in ('SNV', 'INS', 'DEL'):
        t = sum(c for (n, k, z), c in truth.items() if k == kind)
        g = sum(c for (n, k, z), c in (truth & got).items() if k == kind)
        per_type[kind] = {'tp': g, 'truth': t, 'recall': g / t if t else None}
    by_group = defaultdict(lambda: {'truth': 0, 'tp': 0})
    for name, old, new, expected, group in records:
        if expected:
            by_group[group]['truth'] += 1
            if (name, expected[0], expected[1]) in got:
                by_group[group]['tp'] += 1
    nneg = sum(not expected for *_, expected, group in records)
    false_windows = len({n for n, *_ in got if n in {x[0] for x in records if not x[3]}})
    return {
        'label': label, 'records': len(records), 'positive_events': sum(truth.values()),
        'negative_windows': nneg, 'true_positives': tp, 'false_negatives': fn,
        'false_positives': fp, 'negative_windows_with_calls': false_windows,
        'conditional_recall': tp / (tp + fn) if tp + fn else None,
        'descriptive_binomial_interval_95pct_NOT_BIOLOGICAL_CI': interval(tp, tp + fn),
        'by_type': per_type, 'by_group': dict(by_group),
        'multi_optimal_alignment_windows': sum(n > 1 for n in counts),
        'max_optimal_alignments': max(counts) if counts else 0,
        'unresolved': parsed['unresolved'],
        'scope': 'Only event type and length are scored for indels; exact repeat-dependent positions are not treated as unique.'
    }


def published_records(path):
    records = []
    ntruth = 0
    for i, line in enumerate(path.read_text().splitlines(), 1):
        sample, aligned_old, aligned_curated = line.split('\t')
        events = independent_events(aligned_old, aligned_curated)
        assert events
        ntruth += len(events)
        old, new = aligned_old.replace('-', ''), aligned_curated.replace('-', '')
        # One window has two SNVs: record truth separately after processing.
        records.append((f'published_{i:03}', old, new, events, sample))
    return records, ntruth


def score_published(path, out):
    originals, ntruth = published_records(path)
    # Use one row per window in independent alignment; for the one 2-SNV window,
    # independently score both events using multiset matching.
    positives = [(n, o, a, ('MULTI', 0), g) for n, o, a, ev, g in originals]
    negatives = [(f'negative_{i:03}', o, o, None, g) for i, (n, o, a, ev, g) in enumerate(originals, 1)]
    records = positives + negatives
    parsed, counts, paths = independent_alignment(records, out / 'published')
    truth = Counter()
    grouptruth = defaultdict(lambda: {'truth': 0, 'tp': 0})
    for n, old, new, ev, group in originals:
        for k, ref, alt in ev:
            truth[(n, k, max(len(ref), len(alt)))] += 1
            grouptruth[group]['truth'] += 1
    pred = Counter((v['contig'], v['type'], max(len(v['ref']), len(v['alt']))) for v in parsed['variants'])
    tp = sum((truth & pred).values())
    fn = sum((truth - pred).values())
    fp = sum((pred - truth).values())
    for (name, kind, size), count in (truth & pred).items():
        sample = next(g for n, old, new, ev, g in originals if n == name)
        grouptruth[sample]['tp'] += count
    by_type = {}
    for kind in ('SNV', 'INS', 'DEL'):
        t = sum(v for (n, k, s), v in truth.items() if k == kind)
        p = sum(v for (n, k, s), v in (truth & pred).items() if k == kind)
        by_type[kind] = {'truth': t, 'tp': p, 'recall': p / t if t else None}
    negative_calls = sum(v for (n, k, s), v in pred.items() if n.startswith('negative_'))
    return {
        'source': 'Bouras et al. (2024), DOI 10.1099/mgen.0.001254',
        'input_sha256': digest(path),
        'independent_alignment': 'Biopython PairwiseAligner, global, fixed scores',
        'alignment_parameters': SCORES, 'biological_genomes': len(grouptruth),
        'error_enriched_positive_windows': len(originals),
        'published_truth_events': sum(truth.values()),
        'negative_self_comparison_windows': len(negatives),
        'tp': tp, 'fn': fn, 'fp': fp, 'negative_false_calls': negative_calls,
        'conditional_event_recall': tp / (tp + fn),
        'descriptive_binomial_interval_95pct_NOT_BIOLOGICAL_CI': interval(tp, tp + fn),
        'by_type': by_type, 'by_genome': dict(grouptruth),
        'ambiguous_alignment_windows': sum(c > 1 for c in counts[:len(originals)]),
        'unresolved': parsed['unresolved'],
        'evidence_limitations': 'Ascertainment-selected known error windows. Not whole-genome de novo sensitivity, specificity or FDR. No orthogonal read-based verification. Alignment-optimal indel positions may be non-unique.',
        'artifacts': paths
    }


def genome_records(path, count_per_type=40, seed=SEED):
    rng = random.Random(seed)
    # Source contigs are real; introduced changes are NOT observed biological events.
    candidates = []
    for name, seq in _contigs(path):
        seq = seq.upper()
        if len(seq) >= 300:
            candidates.append((name, seq))
    rng.shuffle(candidates)
    wanted = count_per_type * 4
    records = []
    for name, seq in candidates:
        if len(records) >= wanted:
            break
        start = rng.randrange(0, len(seq) - 220)
        old = seq[start:start+200]
        if set(old) - set('ACGT'):
            continue
        idx = len(records)
        kind = ('SNV', 'INS', 'DEL', 'NEG')[idx % 4]
        pos = rng.randrange(30, 170)
        if kind == 'SNV':
            alt = rng.choice([x for x in 'ACGT' if x != old[pos]])
            new = old[:pos] + alt + old[pos+1:]
            expected = ('SNV', 1)
        elif kind == 'INS':
            new = old[:pos] + rng.choice('ACGT') + old[pos:]
            expected = ('INS', 1)
        elif kind == 'DEL':
            new = old[:pos] + old[pos+1:]
            expected = ('DEL', 1)
        else:
            new = old
            expected = None
        records.append((f'genome_{idx+1:03}', old, new, expected, name))
    if len(records) != wanted:
        raise ValueError(f'Insufficient unambiguous 200 bp windows: {len(records)}/{wanted}')
    return records


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genome', type=Path, help='Actual FASTA used for semi-synthetic engineering challenge')
    ap.add_argument('--published', type=Path, default=Path(__file__).parent / 'published_truth' / 'ont_errors_aligned.tsv')
    ap.add_argument('--out', type=Path, default=Path(__file__).parent / 'results_v050')
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    result = {'run_date': str(date.today()), 'python': sys.version.split()[0],
              'biopython': __import__('Bio').__version__,
              'scipy': __import__('scipy').__version__,
              'published': score_published(args.published, args.out)}
    if args.genome:
        records = genome_records(args.genome)
        parsed, counts, paths = independent_alignment(records, args.out / 'semisynthetic')
        r = score(records, parsed, counts, label='Real Pseudoterranova sequences with controlled edits')
        r['source_fasta_sha256'] = digest(args.genome)
        r['seed'] = SEED
        r['challenge_design'] = '160 different real contigs; one 200 bp window per contig; 40 SNV, 40 INS, 40 DEL, 40 no-change.'
        r['biological_sensitivity'] = 'not_estimated'
        r['artifacts'] = paths
        result['semisynthetic'] = r
    path = args.out / 'benchmark_discovery.json'
    path.write_text(json.dumps(result, indent=2, ensure_ascii=False) + '\n')
    print(json.dumps({'published': {k: result['published'][k] for k in ('tp','fn','fp','negative_false_calls','ambiguous_alignment_windows')},
                      'semisynthetic': {k: result['semisynthetic'][k] for k in ('true_positives','false_negatives','false_positives','negative_windows_with_calls')} if args.genome else None,
                      'report': str(path)}, indent=2))
    if result['published']['fn'] or result['published']['fp'] or result['published']['unresolved']:
        raise SystemExit('Published truth benchmark failed')
    if args.genome and (result['semisynthetic']['false_negatives'] or result['semisynthetic']['false_positives'] or result['semisynthetic']['unresolved']):
        raise SystemExit('Semi-synthetic benchmark failed')


if __name__ == '__main__':
    main()
