#!/usr/bin/env python3
"""Replay existing attribution inputs in isolated copies, retaining every truth row.

No input generation is performed. Original projects and truth files are hashed
before and after execution; scan caches are written only in fresh staged copies.
Default synthetic replay requires all ten original cases. An explicitly selected
subset is labelled as such in evaluation-manifest.json, never as a full cohort.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import uuid

ROOT = Path(__file__).resolve().parents[1]
if __package__ in (None, ''):
    sys.path.insert(0, str(ROOT))
    sys.path.insert(0, str(ROOT / 'src'))

from assemblytrace.io_safety import atomic_write_text
from validation import attribution_real, scan_runner, synthetic_attribution

SCHEMA = 'assemblytrace.attribution-replay.v1'


def _now():
    return datetime.now(timezone.utc).isoformat()


def file_identity(path):
    path = Path(path)
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    info = path.stat()
    return {'bytes': info.st_size, 'sha256': digest.hexdigest(), 'mtime_ns': info.st_mtime_ns}


def project_identity(project):
    """Hash the benchmark inputs, excluding expendable scanner caches."""
    rows = {}
    for path in sorted(Path(project).rglob('*')):
        relative = path.relative_to(project)
        if '.assemblytrace' in relative.parts:
            continue
        if path.is_symlink():
            raise ValueError(f'Symlinked benchmark input cannot be replayed with unchanged path semantics: {path}')
        if path.is_file():
            rows[relative.as_posix()] = file_identity(path)
        elif not path.is_dir():
            raise ValueError(f'Unsupported non-regular benchmark input: {path}')
    return rows


def scoring_source_identity(root):
    paths = list((root / 'src' / 'assemblytrace').glob('*.py'))
    paths += [root / 'validation' / name for name in (
        'replay_attribution.py', 'scan_runner.py', 'attribution_real.py', 'synthetic_attribution.py')]
    return {p.relative_to(root).as_posix(): {'bytes': p.stat().st_size,
            'sha256': file_identity(p)['sha256']} for p in sorted(paths)}


def _relative_identifier(value):
    path = PurePosixPath(value)
    if (not value or value != value.strip() or '\\' in value or str(path) != value
            or path.is_absolute() or '..' in path.parts or value == '.'
            or re.match(r'^[A-Za-z]:', value)):
        raise ValueError(f'Expected a canonical relative benchmark path: {value!r}')
    return path


def discover_units(input_root, dataset, *, label=None, seed=None, cases=None):
    if not input_root.is_dir():
        raise ValueError(f'Input unit directory does not exist: {input_root}')
    if dataset == 'real':
        if not label or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', label):
            raise ValueError('Real replay requires a filename-safe --label')
        if seed is not None or cases is not None:
            raise ValueError('--seed and --cases apply only to synthetic replay')
        candidates = [('project', input_root)]
    else:
        if seed is None or seed < 0 or label is not None:
            raise ValueError('Synthetic replay requires a nonnegative --seed and no --label')
        selected = list(synthetic_attribution.CASES) if cases is None else cases
        if not selected or len(selected) != len(set(selected)) or set(selected) - set(synthetic_attribution.CASES):
            raise ValueError('--cases must contain distinct known synthetic case names')
        candidates = [(case, input_root / f'{case}_s{seed}') for case in selected]
    units = []
    for case, directory in candidates:
        project, truth_path = directory / 'project', directory / 'truth.tsv'
        if not project.is_dir() or not truth_path.is_file():
            raise ValueError(f'Missing required case/project or truth.tsv: {directory}')
        if project.is_symlink() or truth_path.is_symlink():
            raise ValueError(f'Symlinked benchmark unit cannot be staged unchanged: {directory}')
        truth_identity = file_identity(truth_path)
        truth = attribution_real.load_truth(truth_path)
        if file_identity(truth_path) != truth_identity:
            raise ValueError(f'Benchmark truth changed while it was being read: {truth_path}')
        if not truth:
            raise ValueError(f'Empty benchmark truth: {truth_path}')
        for relative, made_from in truth.items():
            _relative_identifier(relative)
            if not (project / relative).is_file():
                raise ValueError(f'Truth artefact is absent from project: {project / relative}')
            if made_from not in ('withheld', 'mixed'):
                _relative_identifier(made_from)
                if not (project / made_from).is_file():
                    raise ValueError(f'Truth source version is absent: {project / made_from}')
            elif dataset == 'real' and made_from == 'mixed':
                raise ValueError('The real-project scoring protocol does not define mixed truth')
        units.append({'case': case, 'directory': directory, 'project': project,
                      'truth_path': truth_path, 'truth': truth,
                      'project_files': project_identity(project), 'truth_file': truth_identity})
    return units


def _write_manifest(path, manifest):
    atomic_write_text(path, json.dumps(manifest, indent=2, allow_nan=False) + '\n')


def replay(input_root, out, *, dataset, source_root, python, label=None, seed=None,
           cases=None, threads=4, timeout_seconds=25200):
    input_root, out, source_root = Path(input_root).resolve(), Path(out).resolve(), Path(source_root).resolve()
    if dataset not in ('real', 'synthetic'):
        raise ValueError('dataset must be real or synthetic')
    if source_root != ROOT:
        raise ValueError('--source-root must identify the checkout containing this replay/scoring implementation')
    if threads < 1 or not math.isfinite(timeout_seconds) or timeout_seconds <= 0:
        raise ValueError('threads and timeout_seconds must be positive and timeout must be finite')
    if out.exists():
        raise ValueError(f'Replay output must be a new directory: {out}')
    if out.is_relative_to(input_root) or input_root.is_relative_to(out):
        raise ValueError('Replay output and original input trees must not overlap')
    units = discover_units(input_root, dataset, label=label, seed=seed, cases=cases)
    source_files = scoring_source_identity(source_root)
    env = os.environ.copy()
    env['PYTHONPATH'] = str(source_root / 'src') + (os.pathsep + env['PYTHONPATH'] if env.get('PYTHONPATH') else '')
    child_environment = scan_runner.environment(python, env)
    out.mkdir(parents=True, exist_ok=False)
    manifest_path = out / 'evaluation-manifest.json'
    manifest = {'schema': SCHEMA, 'evaluation_id': str(uuid.uuid4()), 'evaluation_role': 'regression',
                'dataset': dataset, 'unit': label if dataset == 'real' else seed,
                'complete': False, 'execution_status': 'running', 'started_utc': _now(), 'finished_utc': None,
                'input_root': str(input_root), 'output_root': str(out), 'source_root': str(source_root),
                'source': child_environment['source'], 'source_files': source_files,
                'environment': child_environment, 'replay_python': sys.version,
                'parameters': {'threads': threads, 'timeout_seconds': timeout_seconds,
                               'cases': [u['case'] for u in units]},
                'full_synthetic_cohort': (set(u['case'] for u in units) == set(synthetic_attribution.CASES))
                                          if dataset == 'synthetic' else None,
                'expected_cases': len(units), 'expected_truth_rows': sum(len(u['truth']) for u in units),
                'completed_cases': 0, 'scored_rows': 0, 'original_inputs_unchanged': None,
                'runs': [{'case': u['case'], 'project': str(u['project']), 'truth': str(u['truth_path']),
                          'truth_rows': len(u['truth']), 'project_files': u['project_files'],
                          'truth_file': u['truth_file'], 'execution_status': 'not_started'} for u in units],
                'output': None, 'errors': []}
    _write_manifest(manifest_path, manifest)
    aggregate = []
    real_result = None
    exit_code = 1
    try:
        for unit, row in zip(units, manifest['runs']):
            stage = out / 'staged' / unit['case'] / 'project'
            shutil.copytree(unit['project'], stage, copy_function=shutil.copy2,
                            ignore=lambda directory, names: ['.assemblytrace'] if '.assemblytrace' in names else [])
            if project_identity(stage) != unit['project_files']:
                raise ValueError(f'Staged input differs in bytes or mtime: {unit["case"]}')
            run_dir = out / 'runs' / unit['case']
            command = [str(python), '-m', 'assemblytrace', 'scan', str(stage), '--out-dir', str(run_dir / 'audit'),
                       '--threads', str(threads)]
            row.update(staged_project=str(stage), run_dir=str(run_dir), execution_status='running')
            _write_manifest(manifest_path, manifest)
            execution = scan_runner.execute_scan(command, run_dir, stage, timeout_seconds=timeout_seconds,
                                                  env=env, child_environment=child_environment)
            row.update({key: execution.get(key) for key in (
                'execution_id', 'scan_run_id', 'execution_status', 'process_exit_code', 'audit_status',
                'wrapper_exit_code', 'elapsed_seconds', 'validation_errors')})
            if execution['execution_status'] != 'completed':
                exit_code = execution['wrapper_exit_code']
                raise ValueError(f'{unit["case"]}: scan execution {execution["execution_status"]}; cohort is incomplete')
            manifest['completed_cases'] += 1
            if (project_identity(unit['project']) != unit['project_files']
                    or file_identity(unit['truth_path']) != unit['truth_file']):
                manifest['original_inputs_unchanged'] = False
                raise ValueError(f'Original benchmark inputs changed during replay: {unit["case"]}')
            score_path = run_dir / 'scored.json'
            if dataset == 'real':
                attribution_real.main(['--scan', str(run_dir / 'audit'), '--truth', str(unit['truth_path']),
                                       '--label', label, '--output', str(score_path)])
                real_result = json.loads(score_path.read_text(encoding='utf-8'))
                rows = real_result['detail']
            else:
                scan = json.loads((run_dir / 'audit' / 'scan.json').read_text(encoding='utf-8'))
                rows = synthetic_attribution.score_result(scan, unit['truth'])
                rows = [{**item, 'case': unit['case']} for item in rows]
                atomic_write_text(score_path, json.dumps(rows, indent=1, allow_nan=False) + '\n')
                aggregate.extend(rows)
            if len(rows) != len(unit['truth']) or {item['file'] for item in rows} != set(unit['truth']):
                raise ValueError(f'Scoring changed the truth denominator: {unit["case"]}')
            row.update(scored_rows=len(rows), score_file=str(score_path), score_identity=file_identity(score_path))
            manifest['scored_rows'] += len(rows)
            _write_manifest(manifest_path, manifest)
            print(json.dumps({'case': unit['case'], 'execution_status': row['execution_status'],
                              'scored_rows': len(rows)}), flush=True)
        for unit in units:
            if (project_identity(unit['project']) != unit['project_files']
                    or file_identity(unit['truth_path']) != unit['truth_file']):
                manifest['original_inputs_unchanged'] = False
                raise ValueError(f'Original benchmark inputs changed during replay: {unit["case"]}')
        manifest['original_inputs_unchanged'] = True
        if scoring_source_identity(source_root) != source_files:
            raise ValueError('Application or scoring source files changed during replay')
        if manifest['scored_rows'] != manifest['expected_truth_rows']:
            raise ValueError('Replay did not account for the complete truth denominator')
        output = out / (f'real_{label}.json' if dataset == 'real' else f'synthetic_attribution_seed{seed}.json')
        atomic_write_text(output, json.dumps(real_result if dataset == 'real' else aggregate, allow_nan=False) + '\n')
        manifest.update(complete=True, execution_status='completed',
                        output={'path': str(output), **file_identity(output)})
        exit_code = 0
    except (OSError, ValueError, TypeError, KeyError, subprocess.SubprocessError) as exc:
        manifest['execution_status'] = 'failed'
        manifest['errors'].append(str(exc))
    except KeyboardInterrupt:
        manifest['execution_status'] = 'interrupted'
        manifest['errors'].append('Replay interrupted')
        exit_code = 130
    finally:
        if manifest['original_inputs_unchanged'] is None:
            try:
                manifest['original_inputs_unchanged'] = all(
                    project_identity(unit['project']) == unit['project_files']
                    and file_identity(unit['truth_path']) == unit['truth_file'] for unit in units)
            except (OSError, ValueError) as exc:
                manifest['errors'].append(f'Final original-input check could not complete: {exc}')
        manifest['finished_utc'] = _now()
        manifest['exit_code'] = exit_code
        _write_manifest(manifest_path, manifest)
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dataset', choices=('real', 'synthetic'), required=True)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--source-root', type=Path, required=True)
    parser.add_argument('--python', default=sys.executable)
    parser.add_argument('--label')
    parser.add_argument('--seed', type=int)
    parser.add_argument('--cases', help='Explicit synthetic subset; default requires all original cases')
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--timeout-seconds', type=float, default=25200)
    args = parser.parse_args(argv)
    try:
        manifest = replay(args.input, args.out, dataset=args.dataset, source_root=args.source_root, python=args.python,
                          label=args.label, seed=args.seed, cases=args.cases.split(',') if args.cases is not None else None,
                          threads=args.threads, timeout_seconds=args.timeout_seconds)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        print(f'replay_attribution: {exc}', file=sys.stderr)
        return 1
    print(json.dumps({key: manifest[key] for key in (
        'evaluation_id', 'complete', 'execution_status', 'expected_cases', 'completed_cases',
        'expected_truth_rows', 'scored_rows', 'errors', 'exit_code')}))
    return manifest['exit_code']


if __name__ == '__main__':
    raise SystemExit(main())
