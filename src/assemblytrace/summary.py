"""Compact, versioned completion record for project scans.

An incomplete record replaces any earlier completion marker before exports
begin. The completed record is published after all full outputs. It contains no
sequence or event arrays, so census accounting need not parse a multi-gigabyte
scan.json.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import subprocess
import uuid
from datetime import datetime, timezone

SUMMARY_SCHEMA = 'assemblytrace.scan-summary.v1'
SUMMARY_NAME = 'scan-summary.json'
OUTPUTS = ('scan.json', 'report.html', 'attribution.tsv', 'events.tsv', 'inventory.tsv', 'claims.tsv',
           'prov.json', 'assemblytrace-ro-crate-metadata.json', 'assemblytrace.lock.json', SUMMARY_NAME)


def source_identity():
    from . import __version__
    package = Path(__file__).resolve().parent
    hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(package.glob('*.py'))}
    identity = {'version': __version__,
                'python_sources_sha256': hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest(),
                'commit': None, 'dirty': None}
    root = package.parent.parent
    if (root / '.git').exists():
        try:
            identity['commit'] = subprocess.check_output(
                ['git', '-C', str(root), 'rev-parse', 'HEAD'], text=True, stderr=subprocess.DEVNULL, timeout=5).strip()
            identity['dirty'] = bool(subprocess.check_output(
                ['git', '-C', str(root), 'status', '--porcelain', '--', 'src/assemblytrace'],
                text=True, stderr=subprocess.DEVNULL, timeout=5).strip())
        except (OSError, subprocess.SubprocessError):
            pass
    return identity


def incomplete_summary(project):
    """Identify an export attempt that must not be treated as a finished scan.

    Keep this marker on failure: deleting it would permit legacy readers to
    accept a mixture of old and new full outputs as a completed result.
    """
    return {'schema': SUMMARY_SCHEMA, 'complete': False,
            'scan_schema': 'assemblytrace.project.v1', 'run_id': str(uuid.uuid4()),
            'created_utc': datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
            'project': str(Path(project).resolve()), 'source': source_identity(),
            'outputs': []}


def compact_summary(result, out_dir, outputs):
    """Summarize a finished scan and record the sizes of its already-written files."""
    versions = [{k: v[k] for k in ('id', 'digest', 'content_class', 'files', 'parent', 'parent_relation', 'lineage_basis')
                 if k in v} for v in result['graph']['versions']]
    attributions = []
    for row in result['attributions']:
        attribution = row['attribution']
        attributions.append({'relpath': row['relpath'], 'file': row.get('file', row['relpath']), 'kind': row['kind'],
                             'attribution': {k: attribution[k] for k in (
                                 'status', 'best', 'log10_bayes_factor', 'basis', 'closest', 'evidence_counts',
                                 'content_class_attribution') if k in attribution}})
    verdict = dict(result['verdict'])
    verdict['findings_total'] = len(verdict.get('findings', []))
    verdict['findings'] = verdict.get('findings', [])[:30]
    out = Path(out_dir)
    manifest = [{'path': str(Path(p).relative_to(out)).replace('\\', '/'), 'bytes': Path(p).stat().st_size}
                for p in outputs]
    return {'schema': SUMMARY_SCHEMA, 'complete': True, 'scan_schema': result['schema'],
            'run_id': result['run_id'], 'created_utc': result['created_utc'], 'project': result['project'],
            'source': result['source'], 'outputs': manifest,
            'graph': {'versions': versions, 'latest': result['graph'].get('latest'),
                      'latest_status': result['graph'].get('latest_status')},
            'attributions': attributions, 'control': {'integrity': result['control'].get('integrity', [])},
            'verdict': verdict}


def validate_result_payload(summary):
    """Fields shared by full and compact results that census accounting consumes."""
    errors = []
    if not isinstance(summary, dict):
        return ['result must be an object']
    if not isinstance(summary.get('graph'), dict) or not isinstance(summary['graph'].get('versions'), list):
        errors.append('missing graph versions')
    if not isinstance(summary.get('attributions'), list) or any(
            not isinstance(row, dict) or not isinstance(row.get('attribution'), dict)
            or not isinstance(row.get('kind'), str) or not isinstance(row.get('relpath'), str)
            or not isinstance(row['attribution'].get('status'), str) for row in summary.get('attributions', [])):
        errors.append('invalid attribution rows')
    control = summary.get('control')
    if not isinstance(control, dict) or not isinstance(control.get('integrity'), list) or any(
            not isinstance(item, dict) for item in control.get('integrity', [])):
        errors.append('missing integrity results')
    if not isinstance(summary.get('verdict'), dict) or summary['verdict'].get('status') not in ('pass', 'review', 'fail') \
            or not isinstance(summary['verdict'].get('findings'), list):
        errors.append('invalid audit verdict')
    return errors


def validate_summary(summary, audit_dir, *, project=None, required_outputs=()):
    """Validate the compact schema and existing outputs; return diagnostic errors."""
    if not isinstance(summary, dict) or summary.get('schema') != SUMMARY_SCHEMA:
        return ['missing or unsupported compact summary schema']
    if summary.get('complete') is not True:
        return ['compact summary does not mark completion']
    errors = validate_result_payload(summary)
    if summary.get('scan_schema') != 'assemblytrace.project.v1':
        errors.append('unsupported full scan schema')
    try:
        uuid.UUID(summary.get('run_id', ''))
    except (ValueError, TypeError, AttributeError):
        errors.append('invalid scan run_id')
    source = summary.get('source')
    if not isinstance(source, dict) or not isinstance(source.get('version'), str) or not re.fullmatch(
            r'[0-9a-f]{64}', str(source.get('python_sources_sha256', ''))):
        errors.append('missing or invalid source identity')
    if not isinstance(summary.get('project'), str) or (project is not None and
            Path(summary['project']).resolve() != Path(project).resolve()):
        errors.append('project path does not match this execution')
    entries = summary.get('outputs')
    if not isinstance(entries, list):
        return errors + ['missing output manifest']
    root, names = Path(audit_dir).resolve(), set()
    for entry in entries:
        if not isinstance(entry, dict) or not isinstance(entry.get('path'), str):
            errors.append('invalid output manifest entry'); continue
        relative = Path(entry['path'])
        target = root / relative
        if relative.is_absolute() or '..' in relative.parts or not target.resolve().is_relative_to(root):
            errors.append(f'output escapes audit directory: {relative}'); continue
        if entry['path'] in names:
            errors.append(f'duplicate output manifest entry: {relative}')
        names.add(entry['path'])
        try:
            if not target.is_file() or target.stat().st_size <= 0 or target.stat().st_size != entry.get('bytes'):
                errors.append(f'missing, empty or wrong-size output: {relative}')
        except OSError as exc:
            errors.append(f'unreadable output {relative}: {exc}')
    if set(required_outputs) - names:
        errors.append('required outputs absent from manifest: ' + ', '.join(sorted(set(required_outputs) - names)))
    return errors
