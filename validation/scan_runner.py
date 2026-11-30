#!/usr/bin/env python3
"""Run one scan in a fresh directory and distinguish execution from audit outcome.

Example: python validation/scan_runner.py PROJECT --out NEW_RUN --timeout-seconds 25200
Exit 0 means complete execution, including audit verdict fail; 124 means timeout;
1 means failed/incomplete execution. Existing run directories are never reused.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
import uuid

if __package__ in (None, ''):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))

from assemblytrace.io_safety import atomic_write_text
from assemblytrace.summary import OUTPUTS, SUMMARY_NAME, validate_summary

RUN_SCHEMA = 'assemblytrace.scan-run.v1'


def _now():
    return datetime.now(timezone.utc).isoformat()


def environment(python, env):
    """Probe the actual child interpreter; do not disclose unrelated environment variables."""
    code = '''import json, platform, sys, importlib.metadata as m
import assemblytrace
from assemblytrace.summary import source_identity
dependencies = {}
for name in ('biopython', 'pysam', 'numpy'):
    try:
        dependencies[name] = m.version(name)
    except m.PackageNotFoundError:
        dependencies[name] = None
print(json.dumps({'python': sys.version, 'executable': sys.executable,
    'platform': platform.platform(), 'module_path': assemblytrace.__file__,
    'source': source_identity(), 'dependencies': dependencies}))
'''
    result = subprocess.run([str(python), '-c', code], env=env, capture_output=True, text=True, timeout=30)
    if result.returncode:
        raise ValueError('Child environment probe failed: ' + result.stderr.strip()[-2000:])
    return json.loads(result.stdout)


def _stop_process_group(process):
    """Terminate only the group/tree created for this scan, then reap its leader."""
    if os.name == 'nt':
        if process.poll() is None:
            subprocess.run(['taskkill', '/PID', str(process.pid), '/T', '/F'],
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=15, check=False)
            if process.poll() is None:
                process.kill()
    else:
        try:
            os.killpg(process.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
        try:
            process.wait(timeout=3)
        except subprocess.TimeoutExpired:
            pass
        # Descendants may outlive a leader that handled SIGTERM immediately.
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    process.wait(timeout=15)


def _cli_summary(path):
    """Read the final JSON line without loading an arbitrarily large child log."""
    with Path(path).open('rb') as handle:
        handle.seek(0, 2)
        handle.seek(max(0, handle.tell() - 65536))
        lines = handle.read().decode('utf-8', 'replace').strip().splitlines()
    if not lines:
        raise ValueError('scan stdout has no final CLI summary')
    value = json.loads(lines[-1])
    if not isinstance(value, dict):
        raise ValueError('final CLI summary is not an object')
    return value


def check_outputs(audit_dir, project, stdout_path, exit_code, expected_source=None):
    errors, summary = [], None
    try:
        summary = json.loads((Path(audit_dir) / SUMMARY_NAME).read_text(encoding='utf-8'))
        errors.extend(validate_summary(summary, audit_dir, project=project,
                                       required_outputs=[p for p in OUTPUTS if p != SUMMARY_NAME]))
        if not errors:
            final = _cli_summary(stdout_path)
            verdict = summary['verdict']['status']
            if final.get('status') != verdict:
                errors.append('CLI and compact audit verdicts differ')
            if final.get('versions') != len(summary['graph']['versions']):
                errors.append('CLI and compact version counts differ')
            if final.get('artefacts') != len(summary['attributions']):
                errors.append('CLI and compact attribution counts differ')
            if Path(final.get('out_dir', '')).resolve() != Path(audit_dir).resolve():
                errors.append('CLI output directory differs from this execution')
            expected_exit = 2 if verdict == 'fail' else 0
            if exit_code != expected_exit:
                errors.append(f'exit code {exit_code} inconsistent with audit verdict {verdict}')
            if expected_source and summary['source'].get('python_sources_sha256') != expected_source.get('python_sources_sha256'):
                errors.append('source identity changed between environment probe and completed scan')
    except (OSError, ValueError, TypeError, KeyError) as exc:
        errors.append(f'invalid or missing completion record: {exc}')
    return summary, errors


def execute_scan(command, run_dir, project, *, timeout_seconds, env=None, child_environment=None):
    """Execute a scan command. Exposed separately to test process outcomes independently of the scanner."""
    if timeout_seconds <= 0:
        raise ValueError('timeout_seconds must be positive')
    out = Path(run_dir).resolve()
    if out.is_relative_to(Path(project).resolve()):
        raise ValueError('Run directory must be outside the scanned project so execution logs cannot become scan inputs')
    out.mkdir(parents=True, exist_ok=False)
    audit = out / 'audit'
    stdout, stderr = out / 'scan.stdout.log', out / 'scan.stderr.log'
    status_path = out / 'run-status.json'
    record = {'schema': RUN_SCHEMA, 'execution_id': str(uuid.uuid4()), 'project': str(Path(project).resolve()),
              'audit_dir': str(audit), 'command': list(map(str, command)), 'started_utc': _now(),
              'finished_utc': None, 'timeout_seconds': timeout_seconds, 'elapsed_seconds': None,
              'environment': child_environment or {},
              'runner': {'path': str(Path(__file__).resolve()),
                         'sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},
              'scheduler': {k: os.environ[k] for k in ('SLURM_JOB_ID', 'SLURM_ARRAY_TASK_ID', 'SLURM_JOB_NAME',
                                                       'SLURM_CPUS_PER_TASK') if k in os.environ},
              'execution_status': 'running', 'process_exit_code': None, 'audit_status': None,
              'scan_run_id': None, 'validation_errors': [], 'wrapper_exit_code': None}
    atomic_write_text(status_path, json.dumps(record, indent=2) + '\n')
    started = time.monotonic()
    process = None
    execution = 'failed'
    handlers = {}
    def interrupted(signum, frame):
        raise KeyboardInterrupt
    try:
        try:
            for sig in (signal.SIGINT, signal.SIGTERM):
                handlers[sig] = signal.signal(sig, interrupted)
        except ValueError:          # library use outside the main thread has no signal handlers
            pass
        with stdout.open('wb') as so, stderr.open('wb') as se:
            kwargs = {'creationflags': subprocess.CREATE_NEW_PROCESS_GROUP} if os.name == 'nt' else {'start_new_session': True}
            process = subprocess.Popen(list(map(str, command)), stdout=so, stderr=se, env=env, **kwargs)
            record['process_id'] = process.pid
            atomic_write_text(status_path, json.dumps(record, indent=2) + '\n')
            try:
                process.wait(timeout=timeout_seconds)
                execution = 'finished'
            except subprocess.TimeoutExpired:
                execution = 'timeout'
                _stop_process_group(process)
    except KeyboardInterrupt:
        execution = 'interrupted'
        if process is not None:
            _stop_process_group(process)
    except (OSError, subprocess.SubprocessError) as exc:
        record['validation_errors'].append(f'process execution error: {exc}')
        if process is not None and process.poll() is None:
            _stop_process_group(process)
    finally:
        for sig, previous in handlers.items():
            signal.signal(sig, previous)
    record['process_exit_code'] = process.returncode if process is not None else None
    if execution == 'finished':
        summary, errors = check_outputs(audit, project, stdout, record['process_exit_code'],
                                        expected_source=(child_environment or {}).get('source'))
        record['validation_errors'].extend(errors)
        if not errors:
            execution = 'completed'
            record['audit_status'] = summary['verdict']['status']
            record['scan_run_id'] = summary['run_id']
            record['source'] = summary['source']
        else:
            execution = 'failed' if record['process_exit_code'] not in (0, 2) else 'incomplete'
    record['execution_status'] = execution
    record['finished_utc'] = _now()
    record['elapsed_seconds'] = time.monotonic() - started
    record['wrapper_exit_code'] = 0 if execution == 'completed' else 124 if execution == 'timeout' else 130 if execution == 'interrupted' else 1
    atomic_write_text(status_path, json.dumps(record, indent=2) + '\n')
    return record


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('project', type=Path)
    p.add_argument('--out', required=True, type=Path, help='New run directory; outputs are written under its audit/ child')
    p.add_argument('--timeout-seconds', type=float, default=25200)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--k', type=int, default=31)
    p.add_argument('--python', default=sys.executable)
    p.add_argument('--source-root', type=Path, help='Explicit source checkout to test using the child interpreter')
    p.add_argument('--full-hash', action='store_true')
    p.add_argument('--profile', action='store_true', help='Record child cProfile statistics in scan-profile.pstats')
    p.add_argument('--latest')
    a = p.parse_args(argv)
    env = os.environ.copy()
    if a.source_root:
        source = a.source_root.resolve() / 'src'
        if not (source / 'assemblytrace' / '__init__.py').is_file():
            p.error('--source-root does not contain src/assemblytrace')
        env['PYTHONPATH'] = str(source) + (os.pathsep + env['PYTHONPATH'] if env.get('PYTHONPATH') else '')
    command = [a.python, '-m', 'assemblytrace', 'scan', str(a.project.resolve()), '--out-dir', str(a.out.resolve() / 'audit'),
               '--threads', str(a.threads), '--k', str(a.k)]
    if a.full_hash:
        command.append('--full-hash')
    if a.latest:
        command.extend(['--latest', a.latest])
    if a.profile:
        # cProfile's command-line driver swallows SystemExit. Call cli_entry
        # directly so the profiled process preserves the scanner's exit code.
        profiled = ('import cProfile,sys\nfrom assemblytrace.cli import cli_entry\n'
                    'profiler=cProfile.Profile()\ntry:\n'
                    '    code=profiler.runcall(cli_entry,sys.argv[2:])\nfinally:\n'
                    '    profiler.dump_stats(sys.argv[1])\nraise SystemExit(code)\n')
        command = [a.python, '-c', profiled, str(a.out.resolve() / 'scan-profile.pstats')] + command[3:]
    try:
        child_env = environment(a.python, env)
        result = execute_scan(command, a.out, a.project, timeout_seconds=a.timeout_seconds, env=env, child_environment=child_env)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        print(f'scan_runner: {exc}', file=sys.stderr)
        return 1
    print(json.dumps({k: result[k] for k in ('execution_status', 'process_exit_code', 'audit_status',
                                            'scan_run_id', 'elapsed_seconds', 'wrapper_exit_code')}))
    return result['wrapper_exit_code']


if __name__ == '__main__':
    raise SystemExit(main())
