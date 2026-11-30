"""Explicit, checksum-based provenance with a strict unknown/conflict distinction."""
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import subprocess
from .core import _sha256, _fingerprint
from .io_safety import atomic_write_text, validate_output_paths


_SCHEMA = 'assemblytrace.provenance.v1'
_METHODS = {'snapshot_only', 'captured_execution'}
_HASH = re.compile(r'[0-9a-fA-F]{64}\Z')
_LIMITATIONS = ('Manifest statements are not authenticated. Hash matches show local '
                'consistency. They do not prove command input binding, artifact generation '
                'from the nominated assembly, or scientific validity.')


def _record(path):
    p = Path(path).resolve(strict=True)
    if not p.is_file():
        raise ValueError(f'Not a file: {p}')
    return {'path': str(p), 'sha256': _sha256(p), 'size_bytes': p.stat().st_size}


def _validate_command(command, *, required=False):
    if command is None and not required:
        return
    if (not isinstance(command, (list, tuple)) or not command or
            not all(isinstance(x, str) and '\0' not in x for x in command) or not command[0]):
        raise ValueError('Provenance manifest command must be a nonempty argv of strings')


def _validate_manifest(data):
    """Validate v1 before indexing fields or using paths supplied by a manifest."""
    if not isinstance(data, dict):
        raise ValueError('Provenance manifest must be a JSON object')
    if data.get('schema') != _SCHEMA:
        raise ValueError('Unsupported provenance schema')
    if not isinstance(data.get('method'), str) or data['method'] not in _METHODS:
        raise ValueError('Unsupported provenance manifest method')
    for field in ('created_utc', 'limitations'):
        if not isinstance(data.get(field), str) or not data[field]:
            raise ValueError(f'Provenance manifest {field} must be a nonempty string')
    if not isinstance(data.get('assembly_fingerprint'), str) or not _HASH.fullmatch(data['assembly_fingerprint']):
        raise ValueError('Provenance manifest assembly_fingerprint must be a SHA-256 string')
    if 'command' not in data:
        raise ValueError('Provenance manifest command is required (null for a snapshot)')
    _validate_command(data['command'], required=data['method'] == 'captured_execution')
    if data.get('input_binding', 'not_verified') != 'not_verified':
        raise ValueError('Provenance manifest input_binding must be not_verified; authenticated binding is unsupported')

    def record(item, name):
        if not isinstance(item, dict):
            raise ValueError(f'Provenance manifest {name} must be an object')
        if not isinstance(item.get('path'), str) or not item['path'] or '\0' in item['path']:
            raise ValueError(f'Provenance manifest {name}.path must be a nonempty path string')
        if not isinstance(item.get('sha256'), str) or not _HASH.fullmatch(item['sha256']):
            raise ValueError(f'Provenance manifest {name}.sha256 must be a SHA-256 string')
        if type(item.get('size_bytes')) is not int or item['size_bytes'] < 0:
            raise ValueError(f'Provenance manifest {name}.size_bytes must be a nonnegative integer')

    record(data.get('assembly'), 'assembly')
    if not isinstance(data.get('artifacts'), list):
        raise ValueError('Provenance manifest artifacts must be an array')
    for index, item in enumerate(data['artifacts']):
        record(item, f'artifacts[{index}]')


def _manifest_data(assembly, artifacts, *, method, command):
    if not isinstance(method, str) or method not in _METHODS:
        raise ValueError('Unsupported provenance manifest method')
    _validate_command(command, required=method == 'captured_execution')
    assembly_record = _record(assembly)
    fingerprint = _fingerprint(assembly)['fingerprint']
    if _record(assembly) != assembly_record:
        raise RuntimeError('Assembly changed while recording provenance')
    data = {
        'schema': _SCHEMA,
        'created_utc': datetime.now(timezone.utc).isoformat(),
        'method': method,
        'assembly': assembly_record,
        'assembly_fingerprint': fingerprint,
        'artifacts': [_record(x) for x in artifacts],
        'command': list(command) if command is not None else None,
        'input_binding': 'not_verified',
        'limitations': _LIMITATIONS,
    }
    _validate_manifest(data)
    return data


def _publish(data, assembly, artifacts, output):
    # Include canonical recorded inputs in case a nominated symlink changed.
    protected = [Path(assembly), *(Path(x) for x in artifacts),
                 Path(data['assembly']['path']),
                 *(Path(x['path']) for x in data['artifacts'])]
    validate_output_paths(protected, [Path(output)])
    atomic_write_text(Path(output), json.dumps(data, indent=2, ensure_ascii=False) + '\n')


def capture_manifest(assembly, artifacts, output, *, method='snapshot_only', command=None):
    """Create checksum evidence; manifest claims are not authenticated."""
    artifacts = list(artifacts)
    validate_output_paths([Path(assembly), *(Path(x) for x in artifacts)], [Path(output)])
    data = _manifest_data(assembly, artifacts, method=method, command=command)
    _publish(data, assembly, artifacts, output)
    return data


def capture_run(assembly, command, artifacts, output, *, cwd=None):
    """Execute argv and record input/output bytes, without claiming input binding.

    A command can ignore or modify the supplied assembly. Alias checks cannot
    sandbox that process; the nominated assembly is checked again after it runs.
    A success manifest is published once, only after all checks have completed.
    """
    _validate_command(command, required=True)
    working_dir = Path(cwd).resolve(strict=True) if cwd is not None else Path.cwd()
    if not working_dir.is_dir():
        raise ValueError('cwd must be a directory')

    def under_workdir(value):
        path = Path(value)
        # Keep nominated symlinks so post-execution checks observe retargeting.
        return path if path.is_absolute() else working_dir / path

    assembly_path = under_workdir(assembly)
    artifact_paths = [under_workdir(x) for x in artifacts]
    output_path = under_workdir(output)
    validate_output_paths([assembly_path], [*artifact_paths, output_path])
    pre = _record(assembly_path)
    previous = {str(x): _sha256(x) for x in artifact_paths if x.is_file()}
    proc = subprocess.run(list(command), cwd=working_dir, shell=False, check=False)
    post = _record(assembly_path)
    if pre != post:
        raise RuntimeError('Assembly changed during QC execution; provenance not recorded')
    # A command may have created links that did not exist during the first check.
    validate_output_paths([assembly_path, Path(pre['path'])], [*artifact_paths, output_path])
    if proc.returncode:
        raise RuntimeError(f'QC command failed with exit code {proc.returncode}; no success attestation created')
    for path in artifact_paths:
        if not path.is_file():
            raise RuntimeError(f'QC artifact was not generated: {path}')
        if str(path) in previous and previous[str(path)] == _sha256(path):
            raise RuntimeError(f'QC artifact unchanged from before execution; cannot attest generation: {path}')
    result = _manifest_data(assembly_path, artifact_paths,
                            method='captured_execution', command=command)
    result['limitations'] = ('Successful command execution and output changes do not establish that '
                             'the command consumed the nominated assembly; not proof of input binding '
                             'or biological validity. Manifest statements are not authenticated.')
    _publish(result, assembly_path, artifact_paths, output_path)
    return result


def resolve_manifest(manifest, assembly=None):
    data = json.loads(Path(manifest).read_text(encoding='utf-8'))
    _validate_manifest(data)

    def verify(item, override=None):
        p = Path(override) if override is not None else Path(item['path'])
        result = {'path': str(p), 'recorded_path': item['path'],
                  'recorded_sha256': item['sha256'],
                  'recorded_size_bytes': item['size_bytes']}
        if not p.is_file():
            return {**result, 'status': 'unknown', 'reason': 'file_missing',
                    'observed_sha256': None}
        observed = _sha256(p)
        match = observed == item['sha256'].lower()
        return {**result, 'observed_sha256': observed,
                'status': 'hash_verified' if match else 'conflict',
                'reason': 'sha256_matches_manifest' if match else 'sha256_mismatch'}

    return {
        'provenance_method': data['method'],
        'relationship': ('unverified_generation' if data['method'] == 'snapshot_only'
                         else 'execution_captured_input_binding_unverified'),
        # Legacy manifests without this field remain explicitly unverified.
        'input_binding': 'not_verified',
        'assembly': verify(data['assembly'], assembly),
        'artifacts': [verify(x) for x in data['artifacts']],
        'limitations': _LIMITATIONS,
    }
