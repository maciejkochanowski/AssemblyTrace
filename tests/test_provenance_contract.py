"""A manifest is editable checksum evidence, never authenticated input binding."""
import json

import pytest

from assemblytrace.provenance import capture_manifest, resolve_manifest


def fixture_manifest(tmp_path):
    assembly = tmp_path / 'assembly.fa'
    assembly.write_text('>a\nACGT\n')
    manifest = tmp_path / 'manifest.json'
    data = capture_manifest(assembly, [], manifest)
    return assembly, manifest, data


@pytest.mark.parametrize('mutate', [
    lambda d: d.update(method='invented_method'),
    lambda d: d.update(artifacts={}),
    lambda d: d.update(assembly=[]),
    lambda d: d['assembly'].pop('sha256'),
    lambda d: d['assembly'].update(sha256='xyz'),
    lambda d: d['assembly'].update(path=123),
    lambda d: d['assembly'].update(size_bytes=-1),
    lambda d: d['assembly'].update(size_bytes=True),
    lambda d: d.update(command='shell command'),
    lambda d: d.update(method='captured_execution', command=None),
    lambda d: d.update(created_utc=123),
    lambda d: d.update(assembly_fingerprint=[]),
    lambda d: d.update(input_binding='verified_input_binding'),
    lambda d: d.pop('artifacts'),
])
def test_manifest_malformed_fields_raise_controlled_value_error(tmp_path, mutate):
    _, manifest, data = fixture_manifest(tmp_path)
    mutate(data)
    manifest.write_text(json.dumps(data))
    with pytest.raises(ValueError, match='manifest|[Pp]rovenance|[Uu]nsupported'):
        resolve_manifest(manifest)


@pytest.mark.parametrize('payload', [[], None, 42, 'not an object'])
def test_manifest_top_level_must_be_object(tmp_path, payload):
    manifest = tmp_path / 'manifest.json'
    manifest.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match='manifest|[Pp]rovenance'):
        resolve_manifest(manifest)


def test_legacy_capture_missing_binding_remains_unverified(tmp_path):
    _, manifest, data = fixture_manifest(tmp_path)
    data.update(method='captured_execution', command=['tool'])
    data.pop('input_binding', None)
    manifest.write_text(json.dumps(data))
    result = resolve_manifest(manifest)
    assert result['input_binding'] == 'not_verified'
    assert result['relationship'] == 'execution_captured_input_binding_unverified'
    assert 'not authenticated' in result['limitations'].lower()


def test_resolution_exposes_recorded_identity_with_assembly_override(tmp_path):
    assembly, manifest, data = fixture_manifest(tmp_path)
    moved = tmp_path / 'moved.fa'
    assembly.rename(moved)
    result = resolve_manifest(manifest, moved)
    assert result['assembly']['status'] == 'hash_verified'
    assert result['assembly']['path'] == str(moved)
    assert result['assembly']['recorded_path'] == data['assembly']['path']
    assert result['assembly']['recorded_sha256'] == data['assembly']['sha256']
    assert result['assembly']['observed_sha256'] == data['assembly']['sha256']
    assert result['input_binding'] == 'not_verified'


def test_missing_file_still_exposes_recorded_identity(tmp_path):
    assembly, manifest, data = fixture_manifest(tmp_path)
    assembly.unlink()
    result = resolve_manifest(manifest)
    assert result['assembly']['status'] == 'unknown'
    assert result['assembly']['recorded_sha256'] == data['assembly']['sha256']
    assert result['assembly']['recorded_path'] == data['assembly']['path']


def test_capture_rejects_unknown_method_before_writing(tmp_path):
    assembly, _, _ = fixture_manifest(tmp_path)
    output = tmp_path / 'other.json'
    with pytest.raises(ValueError, match='method'):
        capture_manifest(assembly, [], output, method='invented_method')
    assert not output.exists()
