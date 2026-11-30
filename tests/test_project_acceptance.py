"""Acceptance runner gates, immutable inputs, and real CLI corruption controls."""
import importlib.util
import json
import os
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('project_acceptance', ROOT / 'validation/validate_project_acceptance.py')
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


def inputs(tmp_path):
    source = tmp_path / 'originals'; source.mkdir()
    contents = {'polished': '>original_header\nACGTACGT\n>second\nAAAACCCC\n',
                'KO1': '>renamed\nACGTACGT\n>other\nAAAACCCC\n',
                'later': '>renamed\nACGTACGT\n>changed\nAAAACCCA\n',
                'ko1_busco': '{"results":{"Complete BUSCOs":99}}\n',
                'annotation_busco': '99\tComplete BUSCOs (C)\n'}
    artifacts = []
    for key, text in contents.items():
        path = source / (key + ('.json' if key == 'ko1_busco' else '.fa' if key in ('polished', 'KO1', 'later') else '.txt'))
        path.write_text(text)
        artifacts.append({'id': key, 'role': 'test_fixture', 'version': key,
                          'path': str(path), 'sha256': runner.sha256(path), 'size_bytes': path.stat().st_size})
    manifest = {'schema': 'assemblytrace.project_inputs.v1', 'artifacts': artifacts,
                'expected_pairs': {'polished_vs_KO1': {'shared_sequence_copies': 2, 'unmatched_a': 0, 'unmatched_b': 0, 'sequence_multisets_equal': True},
                                   'KO1_vs_later': {'shared_sequence_copies': 1, 'unmatched_a': 1, 'unmatched_b': 1, 'sequence_multisets_equal': False}},
                'missing_materials': ['Complete annotation FAA', 'Original QUAST']}
    path = tmp_path / 'project_inputs.json'; runner.dump(path, manifest)
    return path, manifest


def test_hash_gate_blocks_comparison_and_preserves_evidence(tmp_path):
    path, manifest = inputs(tmp_path)
    manifest['artifacts'][0]['sha256'] = '0' * 64
    runner.dump(path, manifest)
    out = tmp_path / 'failed_gate'
    assert runner.run(path, out) == 2
    report = json.loads((out / 'acceptance.json').read_text())
    assert report['status'] == 'not_reproduced'
    assert report['commands'] == []
    assert report['expectations_met'] is False


def test_fresh_directory_required(tmp_path):
    path, _ = inputs(tmp_path)
    out = tmp_path / 'existing'; out.mkdir(); (out / 'keep').write_text('old evidence')
    with pytest.raises(ValueError, match='must be new'):
        runner.run(path, out)
    assert (out / 'keep').read_text() == 'old evidence'


def test_project_runner_controls_and_independent_counts(tmp_path):
    path, manifest = inputs(tmp_path)
    original_hashes = {x['path']: runner.sha256(x['path']) for x in manifest['artifacts']}
    out = tmp_path / 'acceptance'
    assert runner.run(path, out) == 0
    result = json.loads((out / 'acceptance.json').read_text())
    assert result['status'] == 'completed' and result['expectations_met']
    bycase = {x['case']: x for x in result['cases']}
    assert bycase['control_header_equivalence']['observed']['sequence_equivalent']
    assert not bycase['control_same_length_non_equivalence']['observed']['sequence_equivalent']
    assert bycase['control_missing_report']['observed']['status'] == 'fail'
    assert bycase['control_unlisted_report_coverage']['observed']['manifest_coverage'] == 'not_listed'
    if hasattr(os, 'wait4'):
        assert all(x['resource_method'] == 'os.wait4 per child (Linux KiB)' and x['max_rss_kib'] > 0 for x in result['commands'])
    else:
        assert all(x['resource_method'] == 'not measured on this platform' for x in result['commands'])
    assert all(runner.sha256(p) == h for p, h in original_hashes.items())
    assert result['missing_materials'] == manifest['missing_materials']


def test_header_copy_publishes_complete_file_atomically(tmp_path, monkeypatch):
    source = tmp_path / 'original.fa'; source.write_text('>one\nACGT\n>two\nAAAACCCC\n')
    dest = tmp_path / 'headers.fa'
    replace = runner.os.replace
    calls = []
    def checked_replace(temporary, final):
        assert Path(final) == dest and not dest.exists()
        text = Path(temporary).read_text()
        assert text == '>audit_header_1\nACGT\n>audit_header_2\nAAAACCCC\n'
        calls.append((temporary, final))
        replace(temporary, final)
    monkeypatch.setattr(runner.os, 'replace', checked_replace)
    counts = runner.write_header_copy(source, dest)
    assert counts == {'records': 2, 'bases': 12}
    assert len(calls) == 1 and dest.is_file()
