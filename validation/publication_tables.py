#!/usr/bin/env python3
"""Generate publication tables from scored files, retaining units and denominators.

Real inputs are attribution_real.py row objects; synthetic inputs are lists
written by synthetic_attribution.py. Metadata must identify the evaluated
commit and freeze; these are supplied provenance, not inferred from this script.
Optional source-manifest SHA256 entries and expected cohort sizes are checked.

Example:
  python validation/publication_tables.py --real real_*.json \
    --synthetic synthetic_attribution_seed*.json --commit FULL_SHA --freeze freeze-12 \
    --evaluation regression --bootstrap 10000 --seed 20261111 --out-dir tables

Only supplied data can replace manuscript blocks. Attribution inputs generate
abstract_results, attribution_results and attribution_table. An optional
--eukaryotic-json or --census-json generates only its corresponding block.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import glob
import hashlib
import io
import csv
import json
import math
from pathlib import Path, PurePosixPath
import random
import re
import sys
import tempfile

SCHEMA = 'assemblytrace.publication-tables.v1'
ROLES = ('listed', 'withheld', 'mixed')
CORRECT = ('correct_confident', 'correct_weak', 'correct_tied_identical')
COMMON = {'no_evidence', 'not_scanned', 'not_version_bound', 'undecided'}
LISTED = set(CORRECT) | COMMON | {'undecided_covering_truth', 'undecided_missing_truth',
                                 'wrong_confident', 'wrong_weak'}
WITHHELD = COMMON | {'withheld_detected', 'withheld_assigned_confident',
                     'withheld_assigned_weak', 'withheld_undecided'}
STATUSES = {'decisive', 'very_strong', 'strong', 'substantial', 'weak', 'undecided',
            'no_evidence', 'not_scanned', 'not_version_bound', 'matches_no_version',
            'inconsistent_with_every_version', 'conflicting_evidence'}
ALIASES = {'withheld_assigned': 'withheld_assigned_confident'}
KIND_SUFFIXES = ('ill.bam', 'ont.bam', 'prokka.gff', 'prokka.faa', 'quast.tsv', 'subset.fa')
LABELS = {'correct_confident': 'Correct, confident', 'correct_weak': 'Correct, weaker',
          'correct_tied_identical': 'Correct, identical-content tie',
          'undecided_covering_truth': 'Unresolved, truth retained',
          'undecided_missing_truth': 'Unresolved, truth absent from candidates returned',
          'no_evidence': 'No evidence', 'not_scanned': 'Not scanned',
          'wrong_confident': 'Wrong, confident', 'wrong_weak': 'Wrong, weaker',
          'withheld_detected': 'Omitted version detected',
          'withheld_assigned_confident': 'Assigned confidently to a listed version',
          'withheld_assigned_weak': 'Assigned weakly to a listed version',
          'withheld_undecided': 'Omitted version unresolved', 'mixed_flagged': 'Mixed control flagged'}


def identifier(value, field):
    if not isinstance(value, str) or not value or value != value.strip():
        raise ValueError(f'{field}: expected a nonempty identifier without surrounding whitespace')
    return value


def integer(value, field):
    if type(value) is not int or value < 0:
        raise ValueError(f'{field}: expected a nonnegative integer')
    return value


def source_file(path, metadata):
    path = Path(path).resolve()
    data = path.read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    manifest = metadata.get('files')
    matched = None
    if manifest is not None:
        matched = manifest.get(str(path), manifest.get(path.name))
        if not isinstance(matched, dict) or matched.get('sha256') != sha:
            raise ValueError(f'{path}: missing or mismatched SHA256 in source manifest')
    return json.loads(data), {'path': str(path), 'bytes': len(data), 'sha256': sha,
                              'manifest_sha256_checked': matched is not None}


def input_paths(values, dataset):
    paths = []
    for value in values or []:
        path = Path(value)
        if path.is_dir():
            patterns = ('row*.json', 'real_*.json') if dataset == 'real' else ('synthetic_attribution_seed*.json',)
            found = sorted({p.resolve() for pattern in patterns for p in path.rglob(pattern)})
        elif path.is_file():
            found = [path.resolve()]
        else:
            found = sorted(Path(p).resolve() for p in glob.glob(value) if Path(p).is_file())
        if not found:
            raise ValueError(f'No {dataset} input files match {value!r}')
        paths.extend(found)
    if len(paths) != len(set(paths)):
        raise ValueError(f'Duplicate {dataset} input file')
    return sorted(paths)


def source_unit(path, data, dataset, metadata):
    override = metadata.get('units', {}).get(str(path), metadata.get('units', {}).get(path.name))
    if override is not None:
        return identifier(str(override), 'unit')
    if dataset == 'real':
        return identifier(data.get('label'), f'{path}: project label')
    match = re.fullmatch(r'synthetic_attribution_seed(\d+)\.json', path.name)
    if not match:
        raise ValueError(f'{path}: seed is not explicit; provide a metadata.units mapping')
    return str(int(match.group(1)))


def normalise_row(row, dataset, unit, path):
    if not isinstance(row, dict):
        raise ValueError(f'{path}: scored row must be an object')
    original_file = identifier(row.get('file'), 'file')
    file = str(PurePosixPath(original_file.replace('\\', '/')))
    if (PurePosixPath(file).is_absolute() or re.match(r'^[A-Za-z]:', file)
            or '..' in PurePosixPath(file).parts or file == '.'):
        raise ValueError(f'{path}: artefact identifier must be a relative path: {original_file!r}')
    case = identifier(row.get('case', 'project') if dataset == 'real' else row.get('case'), 'case')
    truth = identifier(row.get('made_from') if dataset == 'real' else row.get('truth'), 'truth')
    role = truth if truth in ('withheld', 'mixed') else 'listed'
    status = identifier(row.get('status'), 'status')
    if status not in STATUSES:
        raise ValueError(f'{path}: unknown attribution status {status!r}')
    raw = identifier(row.get('result'), 'result')
    outcome = ALIASES.get(raw, raw)
    allowed = LISTED if role == 'listed' else WITHHELD if role == 'withheld' else COMMON | {'mixed_flagged'}
    if role == 'listed' and outcome.startswith('other_') and outcome[6:] in STATUSES:
        pass
    elif role == 'mixed' and outcome.startswith('mixed_') and outcome[6:] in STATUSES:
        pass
    elif outcome not in allowed:
        raise ValueError(f'{path}: outcome {raw!r} contradicts or does not define truth stratum {role!r}')
    kind = row.get('kind')
    if kind is None:
        kind = next((suffix for suffix in KIND_SUFFIXES if file.endswith('.' + suffix)), file.rsplit('.', 1)[-1])
    kind = identifier(kind, 'kind')
    return {'dataset': dataset, 'unit': unit, 'case': case, 'file': file, 'kind': kind,
            'role': role, 'truth': truth, 'status': status, 'outcome': outcome,
            'source_outcome': raw, 'source_file': str(path)}


def declared_counter(value, field):
    if not isinstance(value, dict):
        raise ValueError(f'{field}: expected a count object')
    return {str(k): integer(v, field) for k, v in value.items() if integer(v, field)}


def load_inputs(real, synthetic, metadata):
    records, sources, seen, units = [], [], set(), defaultdict(set)
    for dataset, paths in (('real', real), ('synthetic', synthetic)):
        for path in paths:
            data, provenance = source_file(path, metadata)
            if dataset == 'real' and not isinstance(data, dict):
                raise ValueError(f'{path}: real input must be a scored project object')
            detail = data.get('detail') if dataset == 'real' else data
            if not isinstance(detail, list):
                raise ValueError(f'{path}: scored detail must be a list')
            unit = source_unit(path, data, dataset, metadata)
            units[dataset].add(unit)
            provenance.update(dataset=dataset, unit=unit, records=len(detail),
                              scoring_protocol=data.get('scoring_protocol') if dataset == 'real' else None)
            sources.append(provenance)
            current = [normalise_row(row, dataset, unit, path) for row in detail]
            if dataset == 'real':
                if integer(data.get('files'), f'{path}: files') != len(current):
                    raise ValueError(f'{path}: files denominator does not equal detail rows')
                if declared_counter(data.get('results'), f'{path}: results') != dict(Counter(r['source_outcome'] for r in current)):
                    raise ValueError(f'{path}: declared outcome counts do not equal detail rows')
                if 'by_kind' in data:
                    if not isinstance(data['by_kind'], dict):
                        raise ValueError(f'{path}: by_kind must be a count object')
                    actual = defaultdict(Counter)
                    for row in current:
                        actual[row['file'].rsplit('.', 1)[-1]][row['source_outcome']] += 1
                    declared = {k: declared_counter(v, f'{path}: by_kind') for k, v in data['by_kind'].items()}
                    if declared != {k: dict(v) for k, v in actual.items()}:
                        raise ValueError(f'{path}: declared by_kind counts do not equal detail rows')
            for row in current:
                key = tuple(row[k] for k in ('dataset', 'unit', 'case', 'file'))
                if key in seen:
                    raise ValueError(f'Duplicate dataset/unit/case/file key: {key!r}')
                seen.add(key)
                records.append(row)
    records.sort(key=lambda r: tuple(r[k] for k in ('dataset', 'unit', 'case', 'file')))
    return records, sources, units


def fraction(numerator, denominator):
    return {'numerator': numerator, 'denominator': denominator,
            'estimate': numerator / denominator if denominator else None}


def summarize_rows(rows):
    counts = {role: Counter(r['outcome'] for r in rows if r['role'] == role) for role in ROLES}
    totals = {role: sum(counts[role].values()) for role in ROLES}
    if sum(totals.values()) != len(rows):
        raise ValueError('Stratum accounting failed')
    correct = sum(counts['listed'][k] for k in CORRECT)
    metrics = {'listed_accuracy': fraction(correct, totals['listed']),
               'listed_wrong_confident': fraction(counts['listed']['wrong_confident'], totals['listed']),
               'listed_wrong_weak': fraction(counts['listed']['wrong_weak'], totals['listed']),
               'withheld_detection': fraction(counts['withheld']['withheld_detected'], totals['withheld']),
               'withheld_confident_assignment': fraction(counts['withheld']['withheld_assigned_confident'], totals['withheld']),
               'withheld_weak_assignment': fraction(counts['withheld']['withheld_assigned_weak'], totals['withheld']),
               'mixed_flagging': fraction(counts['mixed']['mixed_flagged'], totals['mixed'])}
    return {'records': len(rows), 'strata': totals,
            'outcomes': {role: dict(sorted(counts[role].items())) for role in ROLES},
            'statuses': {role: dict(sorted(Counter(r['status'] for r in rows if r['role'] == role).items())) for role in ROLES},
            'metrics': metrics}


def quantile(values, probability):
    values = sorted(values)
    position = probability * (len(values) - 1)
    left = math.floor(position)
    right = math.ceil(position)
    return values[left] + (values[right] - values[left]) * (position - left)


def cluster_bootstrap(unit_metrics, replicates, seed):
    eligible = [m for m in unit_metrics if m['denominator']]
    out = {'method': 'percentile bootstrap of whole independent units', 'replicates': replicates,
           'seed': seed, 'confidence_level': 0.95, 'eligible_units': len(eligible),
           'micro_accuracy_interval': None, 'macro_accuracy_interval': None}
    if not replicates:
        out['reason'] = 'not_requested'
        return out
    if len(eligible) < 2:
        out['reason'] = 'fewer_than_two_units_with_listed_files'
        return out
    rng, micro, macro = random.Random(seed), [], []
    for _ in range(replicates):
        sample = [eligible[rng.randrange(len(eligible))] for _ in eligible]
        micro.append(sum(m['numerator'] for m in sample) / sum(m['denominator'] for m in sample))
        macro.append(sum(m['estimate'] for m in sample) / len(sample))
    for name, samples in (('micro_accuracy_interval', micro), ('macro_accuracy_interval', macro)):
        if max(samples) - min(samples) <= 1e-15:
            out[name + '_reason'] = 'degenerate_empirical_resampling_distribution'
        else:
            out[name] = {'lower': quantile(samples, 0.025), 'upper': quantile(samples, 0.975)}
    return out


def aggregate(records, sources, units, metadata, replicates=0, seed=20261111):
    datasets = {}
    for dataset in ('real', 'synthetic'):
        specification = metadata.get('datasets', {}).get(dataset, {})
        available = units.get(dataset, set())
        if not available and not specification:
            continue
        rows = [r for r in records if r['dataset'] == dataset]
        for key, observed in (('expected_units', len(available)), ('expected_records', len(rows))):
            expected = specification.get(key)
            if expected is not None and integer(expected, key) != observed:
                raise ValueError(f'{dataset}: {key}={expected}, observed {observed}')
        expected_ids = specification.get('expected_unit_ids')
        if expected_ids is not None:
            if not isinstance(expected_ids, list) or len(set(map(str, expected_ids))) != len(expected_ids):
                raise ValueError(f'{dataset}: expected_unit_ids must be a list of unique identifiers')
            if set(map(str, expected_ids)) != available:
                raise ValueError(f'{dataset}: independent unit identifiers differ from expected_unit_ids')
        summary = summarize_rows(rows)
        per_unit = [{'unit': unit, **summarize_rows([r for r in rows if r['unit'] == unit])} for unit in sorted(available)]
        per_kind = [{'kind': kind, **summarize_rows([r for r in rows if r['kind'] == kind])} for kind in sorted({r['kind'] for r in rows})]
        accuracy = [u['metrics']['listed_accuracy'] for u in per_unit if u['metrics']['listed_accuracy']['denominator']]
        values = [m['estimate'] for m in accuracy]
        summary.update(label=specification.get('label', 'Real projects' if dataset == 'real' else 'Synthetic seeds'),
                       independent_unit='project' if dataset == 'real' else 'seed', units=len(available),
                       eligible_accuracy_units=len(accuracy), zero_record_units=[u['unit'] for u in per_unit if not u['records']],
                       macro_accuracy=sum(values) / len(values) if values else None,
                       unit_accuracy_range={'minimum': min(values), 'maximum': max(values)} if values else None,
                       cluster_bootstrap=cluster_bootstrap(accuracy, replicates, seed), per_unit=per_unit, per_kind=per_kind)
        datasets[dataset] = summary
    return {'schema': SCHEMA, 'created_utc': datetime.now(timezone.utc).isoformat(),
            'generator': {'script': Path(__file__).name,
                          'sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                          'python_version': sys.version.split()[0]},
            'evaluation': {k: metadata[k] for k in ('commit', 'freeze', 'evaluation')},
            'source_metadata': metadata, 'sources': sources, 'records': len(records), 'datasets': datasets,
            'estimands': {
                'listed_accuracy_micro': 'Correct listed-version files, including ties confined to identical content, divided by all listed-version truth files; no-evidence and unscanned files remain in the denominator.',
                'listed_accuracy_macro': 'Unweighted mean of listed-version accuracy across independent projects or seeds with at least one listed-version file.',
                'withheld_detection': 'Detected omitted-version files divided by all omitted-version truth files.',
                'cluster_bootstrap': 'Whole projects or seeds sampled with replacement; percentile intervals describe empirical between-unit uncertainty conditional on these selected units. They are not guarantees for a wider population.',
                'zero_errors': 'Zero observed errors are reported as counts. No zero-width error-rate confidence interval is constructed.',
                'normalization': 'Backslashes in relative artefact identifiers become slashes. Legacy withheld_assigned is harmonized to withheld_assigned_confident; original outcome and status are retained.'}}


def percent(value):
    return 'undefined' if value is None else f'{100 * value:.2f}%'


def ratio(metric):
    return f'{metric["numerator"]:,}/{metric["denominator"]:,} ({percent(metric["estimate"])})'


def markdown_table(headers, rows):
    def cell(x):
        return str(x).replace('|', '\\|').replace('\n', ' ')
    return '\n'.join(['| ' + ' | '.join(map(cell, headers)) + ' |',
                      '|' + '|'.join('---' for _ in headers) + '|'] +
                     ['| ' + ' | '.join(map(cell, row)) + ' |' for row in rows])


def count_rows(report, level):
    rows = []
    for dataset, summary in report['datasets'].items():
        groups = [summary] if level == 'dataset' else summary['per_' + level]
        for group in groups:
            for role in ROLES:
                for outcome, n in group['outcomes'][role].items():
                    row = {'dataset': dataset}
                    if level != 'dataset':
                        row[level] = group[level]
                    denominator = group['strata'][role]
                    row.update(role=role, outcome=outcome, count=n, stratum_denominator=denominator,
                               proportion=n / denominator if denominator else None)
                    rows.append(row)
    return rows


def attribution_blocks(report):
    if not report['datasets']:
        return {}
    version = report['evaluation']
    heading = f'{version["freeze"]} {version["evaluation"]} evaluation (commit {version["commit"]})'
    prose, abstract = [], []
    for summary in report['datasets'].values():
        name = summary['label']
        acc = summary['metrics']['listed_accuracy']
        abstract.append(f'{name} included {summary["units"]} {summary["independent_unit"]} units; listed-version correct resolution was {ratio(acc)}.')
        prose.append(f'{name} included {summary["records"]:,} records from {summary["units"]} independent {summary["independent_unit"]} units: '
                     f'{summary["strata"]["listed"]:,} listed-version files, {summary["strata"]["withheld"]:,} omitted-version files and '
                     f'{summary["strata"]["mixed"]:,} mixed controls. Listed-version correct resolution was {ratio(acc)}, including identical-content ties. '
                     f'The unweighted mean across units was {percent(summary["macro_accuracy"])}. '
                     f'Confident wrong assignments among listed-version files numbered {ratio(summary["metrics"]["listed_wrong_confident"])}.')
        spread = summary['unit_accuracy_range']
        if spread is not None:
            prose.append(f'Accuracy across {summary["independent_unit"]} units ranged from '
                         f'{percent(spread["minimum"])} to {percent(spread["maximum"])}.')
        bootstrap = summary['cluster_bootstrap']
        interval = bootstrap['micro_accuracy_interval']
        if interval:
            prose.append(f'The 95% percentile interval for pooled listed-version accuracy was '
                         f'{percent(interval["lower"])}–{percent(interval["upper"])}, resampling whole '
                         f'{summary["independent_unit"]} units ({bootstrap["replicates"]:,} resamples; seed {bootstrap["seed"]}).')
        if summary['strata']['withheld']:
            prose.append(f'For omitted-version files in {name}, detection was {ratio(summary["metrics"]["withheld_detection"])}; '
                         f'weak assignment to a supplied candidate was {ratio(summary["metrics"]["withheld_weak_assignment"])} and '
                         f'confident assignment was {ratio(summary["metrics"]["withheld_confident_assignment"])}.')
        if summary['strata']['mixed']:
            prose.append(f'Mixed-control flagging in {name} was {ratio(summary["metrics"]["mixed_flagging"])}.')
    rows = [[report['datasets'][r['dataset']]['label'], r['role'], LABELS.get(r['outcome'], r['outcome']),
             r['count'], r['stratum_denominator'], percent(r['proportion'])]
            for r in count_rows(report, 'dataset')]
    note = ('Each file is counted once within its origin stratum. Mixed controls are excluded from the listed-version denominator. '
            'File-level percentages are descriptive; projects and simulation seeds are the independent units. '
            'A zero observed error count does not imply a zero population error rate.')
    return {'abstract_results': f'In the {heading}, ' + ' '.join(abstract) + ' These are version-specific results conditional on the evaluated candidate sets.',
            'attribution_results': f'Table 4 reports the {heading}.\n\n' + '\n\n'.join(prose) + '\n\n' + note,
            'attribution_table': f'Table 4. Complete attribution accounting for the {heading}.\n\n' +
                markdown_table(['Dataset', 'Origin stratum', 'Outcome', 'Files', 'Stratum denominator', 'Proportion'], rows) + '\n\n' + note}


def application_block(data, metadata):
    if data.get('complete') is not True:
        raise ValueError('Eukaryotic summary must explicitly mark complete=true')
    if 'attributions' in data:
        counts = dict(Counter(r['attribution']['status'] for r in data['attributions']))
        versions = len(data['graph']['versions'])
        rows = len(data['attributions'])
        verdict = data['verdict']['status']
    else:
        counts = declared_counter(data.get('status_counts'), 'eukaryotic status_counts')
        versions = integer(data.get('versions'), 'eukaryotic versions')
        rows = integer(data.get('attribution_rows'), 'eukaryotic attribution_rows')
        verdict = data.get('verdict')
    if sum(counts.values()) != rows or verdict not in ('pass', 'review', 'fail'):
        raise ValueError('Eukaryotic summary counts or verdict are invalid')
    text = (f'The {metadata["freeze"]} application scan (commit {metadata["commit"]}) completed with {versions} assembly versions '
            f'and {rows} attribution records: ' + ', '.join(f'{n} {status}' for status, n in sorted(counts.items())) +
            f'. The completed audit verdict was {verdict}; execution completion is distinct from that verdict.')
    for key in ('elapsed_seconds', 'max_rss_kib'):
        if key in data and (type(data[key]) not in (int, float) or not math.isfinite(data[key]) or data[key] < 0):
            raise ValueError(f'Eukaryotic {key} must be a finite nonnegative measurement')
    if 'elapsed_seconds' in data:
        text += f' Recorded elapsed time was {data["elapsed_seconds"]:.2f} s.'
    if 'max_rss_kib' in data:
        text += f' Peak resident memory was {data["max_rss_kib"] / (1024 ** 2):.2f} GiB.'
    return text + ' This application is development material and does not supply an independent held-out accuracy estimate.'


def census_block(data, metadata):
    rows = data.get('deposits')
    if not isinstance(rows, list) or any(not isinstance(row, dict) for row in rows):
        raise ValueError('Census summary must contain deposit rows')
    identifiers = [identifier(r.get('deposit'), 'deposit') for r in rows]
    if len(set(identifiers)) != len(identifiers):
        raise ValueError('Duplicate census deposit identifier')
    if 'candidates' in data and integer(data['candidates'], 'candidates') != len(rows):
        raise ValueError('Census candidate count does not equal deposit rows')
    for row in rows:
        if type(row.get('included')) is not bool:
            raise ValueError('Census rows must explicitly mark included=true or false')
        if row.get('verdict') not in (None, 'pass', 'review', 'fail'):
            raise ValueError('Census row has an invalid audit verdict')
        for key in ('execution_status', 'reason'):
            if row.get(key) is not None:
                identifier(row[key], f'census {key}')
    execution = Counter(str(r.get('execution_status') or 'unrecorded') for r in rows)
    verdict = Counter(r['verdict'] for r in rows if r.get('verdict') in ('pass', 'review', 'fail'))
    reasons = Counter(r.get('reason') or ('included' if r['included'] else 'unspecified') for r in rows)
    included = sum(r.get('included') is True for r in rows)
    return (f'The {metadata["freeze"]} census summary (commit {metadata["commit"]}) accounts for {len(rows)} selected deposits, '
            f'of which {included} met the inclusion criteria. Recorded execution categories were ' +
            ', '.join(f'{k}: {v}' for k, v in sorted(execution.items())) + '. Recorded audit verdicts were ' +
            (', '.join(f'{k}: {v}' for k, v in sorted(verdict.items())) or 'unavailable') + '. Inclusion or noncompletion categories were ' +
            ', '.join(f'{k}: {v}' for k, v in sorted(reasons.items())) +
            '. Legacy output presence does not establish execution freshness. These selected-deposit results do not estimate '
            'population error prevalence or sensitivity; alert verification and missing-reference explanations are reported separately.')


def atomic_text(path, text):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', newline='', dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        stream.write(text)
    temporary.replace(path)


def replace_blocks(text, blocks):
    for name, replacement in blocks.items():
        start, end = f'<!-- BEGIN GENERATED: {name} -->', f'<!-- END GENERATED: {name} -->'
        if text.count(start) != 1 or text.count(end) != 1 or text.index(start) > text.index(end):
            raise ValueError(f'Manuscript requires exactly one ordered block {name!r}')
        begin, finish = text.index(start) + len(start), text.index(end)
        text = text[:begin] + '\n' + replacement + '\n' + text[finish:]
    return text


def csv_text(rows, fields):
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def write_outputs(out, report, records, blocks):
    out = Path(out)
    files = {'publication_summary.json': json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + '\n',
             'manuscript_blocks.json': json.dumps(blocks, indent=2, ensure_ascii=False) + '\n',
             'publication_records.csv': csv_text(records, ['dataset', 'unit', 'case', 'file', 'kind', 'role', 'truth', 'status', 'outcome', 'source_outcome', 'source_file'])}
    for level in ('dataset', 'unit', 'kind'):
        fields = ['dataset'] + ([] if level == 'dataset' else [level]) + ['role', 'outcome', 'count', 'stratum_denominator', 'proportion']
        files[f'counts_by_{level}.csv'] = csv_text(count_rows(report, level), fields)
    accuracy_rows = [{'dataset': dataset, 'unit': unit['unit'],
                      'listed_files': unit['metrics']['listed_accuracy']['denominator'],
                      'correct_files': unit['metrics']['listed_accuracy']['numerator'],
                      'accuracy': unit['metrics']['listed_accuracy']['estimate']}
                     for dataset, summary in report['datasets'].items() for unit in summary['per_unit']]
    files['accuracy_by_unit.csv'] = csv_text(accuracy_rows, ['dataset', 'unit', 'listed_files', 'correct_files', 'accuracy'])
    accuracy_summary = []
    for dataset, summary in report['datasets'].items():
        metric = summary['metrics']['listed_accuracy']
        spread = summary['unit_accuracy_range'] or {}
        bs = summary['cluster_bootstrap']
        entry = {'dataset': dataset, 'independent_unit': summary['independent_unit'], 'units': summary['units'],
                 'eligible_accuracy_units': summary['eligible_accuracy_units'],
                 'listed_files': metric['denominator'], 'correct_files': metric['numerator'],
                 'micro_accuracy': metric['estimate'], 'macro_accuracy': summary['macro_accuracy'],
                 'unit_accuracy_minimum': spread.get('minimum'), 'unit_accuracy_maximum': spread.get('maximum'),
                 'bootstrap_replicates': bs['replicates'], 'bootstrap_seed': bs['seed']}
        for level in ('micro', 'macro'):
            name = level + '_accuracy_interval'
            interval = bs[name] or {}
            entry.update({level + '_ci95_lower': interval.get('lower'), level + '_ci95_upper': interval.get('upper'),
                          level + '_ci95_unavailable_reason': '' if interval else bs.get(name + '_reason', bs.get('reason', 'unavailable'))})
        accuracy_summary.append(entry)
    summary_fields = ['dataset', 'independent_unit', 'units', 'eligible_accuracy_units', 'listed_files', 'correct_files',
                      'micro_accuracy', 'macro_accuracy', 'unit_accuracy_minimum', 'unit_accuracy_maximum',
                      'bootstrap_replicates', 'bootstrap_seed', 'micro_ci95_lower', 'micro_ci95_upper',
                      'micro_ci95_unavailable_reason', 'macro_ci95_lower', 'macro_ci95_upper', 'macro_ci95_unavailable_reason']
    files['accuracy_summary.csv'] = csv_text(accuracy_summary, summary_fields)
    overview = []
    intervals = []
    for summary in report['datasets'].values():
        spread = summary['unit_accuracy_range']
        overview.append([summary['label'], summary['independent_unit'], summary['units'], summary['records'],
                         ratio(summary['metrics']['listed_accuracy']), percent(summary['macro_accuracy']),
                         'undefined' if spread is None else f'{percent(spread["minimum"])}–{percent(spread["maximum"])}'])
        bs = summary['cluster_bootstrap']
        for metric in ('micro_accuracy_interval', 'macro_accuracy_interval'):
            interval = bs[metric]
            intervals.append([summary['label'], metric, bs['eligible_units'], bs['replicates'], bs['seed'],
                              f'{percent(interval["lower"])}–{percent(interval["upper"])}' if interval else
                              'not reported: ' + bs.get(metric + '_reason', bs.get('reason', 'unavailable'))])
    sections = ['# Version-stamped publication tables',
                f'Evaluated commit: `{report["evaluation"]["commit"]}`; freeze: {report["evaluation"]["freeze"]}; role: {report["evaluation"]["evaluation"]}.',
                '## Accuracy and independent units',
                markdown_table(['Dataset', 'Unit', 'Units', 'Records', 'Micro listed accuracy', 'Macro unit accuracy', 'Unit range'], overview),
                '## Optional cluster bootstrap intervals',
                markdown_table(['Dataset', 'Estimand', 'Eligible units', 'Replicates', 'Seed', '95% interval'], intervals),
                'Intervals resample whole independent units and are conditional on the selected units. Degenerate empirical intervals are suppressed. Zero observed errors do not establish a zero population error rate.',
                '## Per-unit accuracy', markdown_table(['Dataset', 'Unit', 'Listed files', 'Correct files', 'Accuracy'],
                    [[r['dataset'], r['unit'], r['listed_files'], r['correct_files'], percent(r['accuracy'])] for r in accuracy_rows]),
                '## Complete outcome accounting', blocks.get('attribution_table', '')]
    for level in ('unit', 'kind'):
        fields = ['dataset', level, 'role', 'outcome', 'count', 'stratum_denominator', 'proportion']
        sections += [f'## Counts by {level}', markdown_table(fields, [[r[f] for f in fields] for r in count_rows(report, level)])]
    files['publication_tables.md'] = '\n\n'.join(sections) + '\n'
    inputs = {Path(source['path']).resolve() for source in report['sources']}
    if report.get('metadata_source'):
        inputs.add(Path(report['metadata_source']['path']).resolve())
    if any((out / name).resolve() in inputs for name in [*files, 'output_manifest.json']):
        raise ValueError('Publication output would overwrite a source input')
    for name, text in files.items():
        atomic_text(out / name, text)
    manifest = {name: {'bytes': len(text.encode()), 'sha256': hashlib.sha256(text.encode()).hexdigest()}
                for name, text in files.items()}
    atomic_text(out / 'output_manifest.json', json.dumps(manifest, indent=2) + '\n')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--real', nargs='*', default=[])
    parser.add_argument('--synthetic', nargs='*', default=[])
    parser.add_argument('--metadata', type=Path)
    parser.add_argument('--commit')
    parser.add_argument('--freeze')
    parser.add_argument('--evaluation', choices=('regression', 'held_out', 'development'))
    parser.add_argument('--out-dir', type=Path, required=True)
    parser.add_argument('--bootstrap', type=int, default=0)
    parser.add_argument('--seed', type=int, default=20261111)
    parser.add_argument('--eukaryotic-json', type=Path)
    parser.add_argument('--census-json', type=Path)
    parser.add_argument('--apply-manuscript', type=Path)
    for dataset in ('real', 'synthetic'):
        parser.add_argument(f'--expected-{dataset}-units', type=int)
        parser.add_argument(f'--expected-{dataset}-records', type=int)
    args = parser.parse_args(argv)
    try:
        metadata = json.loads(args.metadata.read_text(encoding='utf-8')) if args.metadata else {}
        if not isinstance(metadata, dict):
            raise ValueError('Metadata must be an object')
        for key in ('datasets', 'units', 'files'):
            if key in metadata and not isinstance(metadata[key], dict):
                raise ValueError(f'Metadata {key} must be an object')
        if any(not isinstance(value, dict) for value in metadata.get('datasets', {}).values()):
            raise ValueError('Every metadata dataset specification must be an object')
        if metadata.get('source_commit') is not None:
            if 'commit' in metadata and metadata['commit'] != metadata['source_commit']:
                raise ValueError('Metadata commit and source_commit disagree')
            metadata.setdefault('commit', metadata['source_commit'])
        for key in ('commit', 'freeze', 'evaluation'):
            explicit = getattr(args, key)
            if explicit is not None:
                if key in metadata and metadata[key] != explicit:
                    raise ValueError(f'CLI and metadata disagree on {key}')
                metadata[key] = explicit
        metadata.setdefault('evaluation', 'regression')
        if not re.fullmatch(r'[0-9a-fA-F]{40}', str(metadata.get('commit', ''))):
            raise ValueError('A full 40-character evaluated commit is required')
        identifier(metadata.get('freeze'), 'freeze')
        if metadata['evaluation'] not in ('regression', 'held_out', 'development'):
            raise ValueError('Invalid evaluation role')
        if args.bootstrap < 0 or (args.bootstrap and args.bootstrap < 100):
            raise ValueError('Bootstrap replicates must be zero or at least 100')
        for dataset in ('real', 'synthetic'):
            for measure in ('units', 'records'):
                value = getattr(args, f'expected_{dataset}_{measure}')
                if value is not None:
                    specification = metadata.setdefault('datasets', {}).setdefault(dataset, {})
                    key = 'expected_' + measure
                    if key in specification and specification[key] != value:
                        raise ValueError(f'CLI and metadata disagree on {dataset} {key}')
                    specification[key] = value
        real, synthetic = input_paths(args.real, 'real'), input_paths(args.synthetic, 'synthetic')
        if not real and not synthetic and not args.eukaryotic_json and not args.census_json:
            raise ValueError('At least one scored or application/census input is required')
        records, sources, units = load_inputs(real, synthetic, metadata)
        report = aggregate(records, sources, units, metadata, args.bootstrap, args.seed)
        if args.metadata:
            data = args.metadata.read_bytes()
            report['metadata_source'] = {'path': str(args.metadata.resolve()), 'bytes': len(data),
                                         'sha256': hashlib.sha256(data).hexdigest()}
        blocks = attribution_blocks(report)
        for path, name, build in ((args.eukaryotic_json, 'eukaryotic_results', application_block),
                                  (args.census_json, 'census_results', census_block)):
            if path:
                data, provenance = source_file(path, metadata)
                if not isinstance(data, dict):
                    raise ValueError(f'{path}: application/census summary must be an object')
                if 'source' in data and not isinstance(data['source'], dict):
                    raise ValueError(f'{path}: embedded source metadata must be an object')
                source_commit = data.get('source', {}).get('commit')
                if source_commit and source_commit != metadata['commit']:
                    raise ValueError(f'{path}: embedded source commit differs from evaluated commit')
                provenance['dataset'] = name
                report['sources'].append(provenance)
                blocks[name] = build(data, metadata)
        input_set = {Path(p['path']).resolve() for p in report['sources']}
        if args.metadata:
            input_set.add(args.metadata.resolve())
        if args.apply_manuscript and args.apply_manuscript.resolve() in input_set:
            raise ValueError('Manuscript target must not replace a source input')
        manuscript = replace_blocks(args.apply_manuscript.read_text(encoding='utf-8'), blocks) if args.apply_manuscript else None
        write_outputs(args.out_dir, report, records, blocks)
        if manuscript is not None:
            atomic_text(args.apply_manuscript, manuscript)
    except (OSError, ValueError, TypeError, KeyError) as exc:
        parser.error(str(exc))
    print(json.dumps({'schema': SCHEMA, 'records': len(records),
                      'datasets': {k: {'units': v['units'], 'strata': v['strata'], 'listed_accuracy': v['metrics']['listed_accuracy']}
                                   for k, v in report['datasets'].items()}, 'output': str(args.out_dir)}))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
