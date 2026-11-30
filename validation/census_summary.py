#!/usr/bin/env python3
"""Account for every deposit, preferring the compact final scan record.

All candidates receive a row, including missing, failed and incomplete executions.
Legacy scan.json is accepted only with all nine legacy outputs; its execution
freshness is explicitly unverified. Flags are audit findings, not independently
confirmed errors by depositors. Usage: census_summary.py DIR ... --output census.json
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path
import sys

if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))

from assemblytrace.io_safety import atomic_write_text, validate_output_paths
from assemblytrace.summary import OUTPUTS, SUMMARY_NAME, validate_summary, validate_result_payload

BOUND = ('gff', 'vcf', 'bcf', 'bam', 'cram', 'sam', 'protein', 'agp', 'bed', 'paf', 'contig_table', 'fai')
FLAG = ('matches_no_version', 'inconsistent_with_every_version', 'conflicting_evidence')
LEGACY_OUTPUTS = tuple(name for name in OUTPUTS if name != SUMMARY_NAME)


def read_result(directory, audit='audit'):
    """Return a usable result plus provenance, or an explicit exclusion reason."""
    out = Path(directory) / audit
    execution_file = out.parent / 'run-status.json'
    provenance = {'result_file': None, 'execution_status': None, 'run_id': None, 'source': None}
    try:
        execution = json.loads(execution_file.read_text(encoding='utf-8')) if execution_file.is_file() else None
        if execution is not None:
            if execution.get('schema') != 'assemblytrace.scan-run.v1' or Path(execution.get('audit_dir', '')).resolve() != out.resolve():
                raise ValueError('invalid execution record or mismatched audit directory')
            provenance['execution_status'] = execution.get('execution_status')
            if execution.get('execution_status') != 'completed':
                return None, provenance, 'execution_' + str(execution.get('execution_status', 'unknown'))
        compact = out / SUMMARY_NAME
        if compact.is_file():
            result = json.loads(compact.read_text(encoding='utf-8'))
            errors = validate_summary(result, out, required_outputs=LEGACY_OUTPUTS)
            if errors:
                raise ValueError('; '.join(errors))
            if execution and execution.get('scan_run_id') != result['run_id']:
                raise ValueError('execution and compact scan run_id differ')
            provenance.update(result_file=str(compact), execution_status='completed' if execution else 'compact_outputs_present',
                              run_id=result['run_id'], source=result['source'])
            return result, provenance, None
        if execution is not None:
            raise ValueError('completed execution has no compact completion record')
        legacy = out / 'scan.json'
        if not legacy.is_file():
            return None, provenance, 'no scan'
        missing = [name for name in LEGACY_OUTPUTS if not (out / name).is_file() or (out / name).stat().st_size == 0]
        if missing:
            raise ValueError('missing legacy outputs: ' + ', '.join(missing))
        with legacy.open(encoding='utf-8') as handle:
            result = json.load(handle)
        if not isinstance(result, dict) or result.get('schema') != 'assemblytrace.project.v1' or validate_result_payload(result):
            raise ValueError('invalid legacy scan schema')
        provenance.update(result_file=str(legacy), execution_status='legacy_outputs_present',
                          run_id=result.get('run_id'), source=result.get('source'))
        return result, provenance, None
    except (OSError, ValueError, TypeError, KeyError, AttributeError) as exc:
        provenance['error'] = str(exc)
        return None, provenance, 'incomplete scan'


def summarize_deposits(directories, audit='audit'):
    rows, totals, seen = [], Counter(), set()
    for directory in directories:
        path = Path(directory).resolve()
        if path in seen:
            raise ValueError(f'Duplicate deposit directory: {path}')
        seen.add(path)
        row = {'deposit': path.name, 'directory': str(path), 'included': False}
        result, provenance, reason = read_result(path, audit)
        row.update(provenance)
        if reason:
            row['reason'] = reason
            totals['no_scan' if reason == 'no scan' else 'incomplete' if reason == 'incomplete scan' else reason] += 1
            rows.append(row)
            continue
        versions = result['graph']['versions']
        attributions = [x for x in result['attributions'] if x['kind'].split(':')[0] in BOUND]
        if not versions or not attributions:
            row['reason'] = 'no assembly' if not versions else 'no version-bound file'
            totals['excluded'] += 1
            rows.append(row)
            continue
        status_counts = Counter(x['attribution']['status'] for x in attributions)
        flagged = [{'file': x['relpath'], 'kind': x['kind'], 'status': x['attribution']['status'],
                    'closest': x['attribution'].get('closest')}
                   for x in attributions if x['attribution']['status'] in FLAG]
        integrity = [i for i in result['control'].get('integrity', []) if i.get('severity') in ('error', 'warning')]
        row.update(included=True, versions=len(versions), bound_files=len(attributions), status_counts=dict(status_counts),
                   flagged=flagged, integrity=integrity, verdict=result['verdict']['status'],
                   findings=result['verdict']['findings'][:30])
        totals['included'] += 1
        totals['with_flag'] += bool(flagged)
        totals['with_integrity_issue'] += bool(integrity)
        rows.append(row)
    return {'schema': 'assemblytrace.census-summary.v2', 'candidates': len(rows), 'totals': dict(totals), 'deposits': rows,
            'interpretation': 'Selected deposits; flagged files are audit findings. Legacy output completeness does not establish execution freshness.'}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('dirs', nargs='+')
    p.add_argument('--output', required=True)
    p.add_argument('--audit', default='audit')
    a = p.parse_args(argv)
    inputs = [Path(d) / a.audit / name for d in a.dirs for name in ('scan.json', SUMMARY_NAME)]
    inputs += [(Path(d) / a.audit).parent / 'run-status.json' for d in a.dirs]
    try:
        validate_output_paths(inputs, [Path(a.output)])
        result = summarize_deposits(a.dirs, a.audit)
        atomic_write_text(Path(a.output), json.dumps(result, indent=1) + '\n')
    except (OSError, ValueError) as exc:
        p.error(str(exc))
    print(json.dumps(result['totals']))


if __name__ == '__main__':
    main()
