"""Report bundles protect all nominated inputs and recover from write errors."""
import hashlib
import json
import os
from pathlib import Path
import pytest
import assemblytrace.release as release
from assemblytrace.provenance import capture_manifest


def put(root, name, text):
    p = root / name
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding='utf-8')
    return p


def test_report_bundle_identifies_one_run(tmp_path):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    result = release.audit_release(fa)
    out = tmp_path / 'reports'
    release.write_reports(result, out)
    saved = json.loads((out / 'audit.json').read_text())
    assert saved['run_id'] and saved['created_utc']
    for name in ('issues.tsv', 'report.html'):
        text = (out / name).read_text()
        assert saved['run_id'] in text and saved['created_utc'] in text


@pytest.mark.parametrize('alias', ['direct', 'symlink', 'hardlink'])
def test_reports_reject_explicit_input_alias(tmp_path, alias):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    out = tmp_path / 'reports'
    out.mkdir()
    target = out / 'audit.json'
    if alias == 'direct':
        fa.rename(target)
        fa = target
    else:
        try:
            target.symlink_to(fa) if alias == 'symlink' else os.link(fa, target)
        except OSError as exc:
            pytest.skip(f'{alias} unsupported: {exc}')
    before = fa.read_bytes()
    with pytest.raises(ValueError, match='input|Input|alias|overlap'):
        release.write_reports(release.audit_release(fa), out)
    assert fa.read_bytes() == before


@pytest.mark.parametrize('source', ['checksums', 'manifest', 'malformed_manifest', 'malformed_checksums'])
def test_reports_protect_indirect_inputs_even_if_inventory_invalid(tmp_path, source):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    out = tmp_path / 'reports'
    target = put(out, 'report.html', 'input to preserve')
    if 'checksums' in source:
        digest = hashlib.md5(target.read_bytes()).hexdigest()
        text = f'{digest}  reports/report.html\n'
        if source == 'malformed_checksums':
            # Both earlier and later valid references must survive parser failure.
            text = 'broken record\n' + text + 'another broken record\n'
        inventory = put(tmp_path, 'MD5SUMS.txt', text)
        kwargs = {'checksums': inventory}
    else:
        inventory = tmp_path / 'manifest.json'
        capture_manifest(fa, [target], inventory)
        if source == 'malformed_manifest':
            data = json.loads(inventory.read_text())
            data['method'] = 'unknown'
            inventory.write_text(json.dumps(data))
        kwargs = {'manifest': inventory}
    before = target.read_bytes()
    result = release.audit_release(fa, **kwargs)
    assert str(target.absolute()) in result['input_paths']
    with pytest.raises(ValueError, match='input|Input|alias|overlap'):
        release.write_reports(result, out)
    assert target.read_bytes() == before


def test_report_bundle_rolls_back_after_replace_failure(tmp_path, monkeypatch):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    out = tmp_path / 'reports'
    old = {name: put(out, name, 'old ' + name).read_bytes() for name in ('audit.json', 'issues.tsv', 'report.html')}
    original = os.replace
    calls = 0
    def fail_once(src, dst):
        nonlocal calls
        calls += 1
        if calls == 2:
            raise OSError('injected replace error')
        return original(src, dst)
    monkeypatch.setattr(os, 'replace', fail_once)
    with pytest.raises(OSError, match='injected'):
        release.write_reports(release.audit_release(fa), out)
    assert {name: (out / name).read_bytes() for name in old} == old


def test_failed_new_bundle_leaves_no_success_report(tmp_path, monkeypatch):
    fa = put(tmp_path, 'a.fa', '>c\nACGT\n')
    out = tmp_path / 'reports'
    original = os.replace
    calls = 0
    def fail_once(src, dst):
        nonlocal calls
        calls += 1
        if calls == 2:
            raise OSError('injected replace error')
        return original(src, dst)
    monkeypatch.setattr(os, 'replace', fail_once)
    with pytest.raises(OSError):
        release.write_reports(release.audit_release(fa), out)
    assert not any((out / x).exists() for x in ('audit.json', 'issues.tsv', 'report.html'))
