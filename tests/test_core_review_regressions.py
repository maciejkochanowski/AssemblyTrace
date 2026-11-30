"""Regressions from independent release integrity review."""
import os
import pytest
from assemblytrace.release import audit_release, write_reports


@pytest.mark.parametrize('content', ['', '##gff-version 3\n'])
def test_empty_gff_is_parsed_but_not_evaluated(tmp_path, content):
    assembly=tmp_path/'a.fa'; assembly.write_text('>c\nACGT\n')
    gff=tmp_path/'empty.gff3'; gff.write_text(content)
    report=audit_release(assembly,gff=gff)
    for label in ('annotation','gff'):
        component=report['components'][label]
        assert component['present'] and component['parsed']
        assert not component['evaluated']
        assert component['checks']==[]
        assert component['reason']=='no_annotation_features'
    assert 'ANNOTATION_NOT_EVALUATED' in {i['code'] for i in report['issues']}
    assert report['status']=='review'


def test_failed_bundle_restoration_preserves_recoverable_old_bytes(tmp_path,monkeypatch):
    assembly=tmp_path/'a.fa';assembly.write_text('>c\nACGT\n')
    out=tmp_path/'out';out.mkdir()
    original_bytes=b'original audit to recover'
    for name in ('audit.json','issues.tsv','report.html'):
        (out/name).write_bytes(original_bytes if name=='audit.json' else b'older companion')
    original=os.replace
    calls=0
    def failing_replace(src,dst):
        nonlocal calls
        calls+=1
        if calls in (2,3):raise OSError('injected publish or restoration failure')
        return original(src,dst)
    monkeypatch.setattr(os,'replace',failing_replace)
    with pytest.raises(OSError,match='rollback') as exc:
        write_reports(audit_release(assembly),out)
    backups=[p for p in out.rglob('*') if p.is_file() and p.read_bytes()==original_bytes]
    assert backups,'Restoration failure must not destroy the only copy of the old report'
    assert any(str(p.parent) in str(exc.value) for p in backups),'Error must locate recovery files'
