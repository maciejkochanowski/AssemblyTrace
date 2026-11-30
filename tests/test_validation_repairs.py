"""Adversarial inputs must never be promoted to concordant evidence."""
from array import array
import pytest
from assemblytrace.annotation import audit_annotation

def annotation(tmp_path, rows, nt='ATGAAATAA', protein='MK'):
    fa=tmp_path/'ref.fa';fa.write_text('>c\n'+nt+'\n')
    g=tmp_path/'a.gff';g.write_text('\n'.join(rows)+'\n')
    aa=tmp_path/'a.faa';aa.write_text('>p\n'+protein+'\n')
    return audit_annotation(fa,g,faa=aa)

@pytest.mark.parametrize('reverse',[False,True])
def test_gene_cds_id_collision(tmp_path,reverse):
    rows=['c\t.\tgene\t1\t9\t.\t+\t.\tID=x',
          'c\t.\tCDS\t1\t9\t.\t+\t0\tID=x;protein_id=p']
    r=annotation(tmp_path,rows[::-1] if reverse else rows)
    assert any(x['code']=='DUPLICATE_FEATURE_ID' for x in r['issues'])
    assert r['proteins']['matched']==0

@pytest.mark.parametrize('attr',['start_range=.,1','end_range=9,.'])
def test_partial_range_not_promoted_to_complete_match(tmp_path,attr):
    r=annotation(tmp_path,['c\t.\tCDS\t1\t9\t.\t+\t0\tID=x;protein_id=p;'+attr])
    assert r['proteins']['matched']==0
    assert r['proteins']['not_evaluable']==1

def test_nonzero_initial_phase_is_incomplete(tmp_path):
    r=annotation(tmp_path,['c\t.\tCDS\t1\t10\t.\t+\t1\tID=x;protein_id=p'],nt='AATGAAATAA')
    assert r['proteins']['matched']==0
    assert r['proteins']['not_evaluable']==1

def test_inconsistent_later_phase_cannot_match_protein(tmp_path):
    r=annotation(tmp_path,['c\t.\tgene\t1\t9\t.\t+\t.\tID=g',
        'c\t.\tCDS\t1\t3\t.\t+\t0\tID=x;Parent=g;protein_id=p',
        'c\t.\tCDS\t4\t9\t.\t+\t1\tID=x;Parent=g;protein_id=p'])
    assert r['errors']>0
    assert r['proteins']['matched']==0

def test_valid_multipart_cds_retained(tmp_path):
    r=annotation(tmp_path,['c\t.\tgene\t1\t9\t.\t+\t.\tID=g',
        'c\t.\tCDS\t1\t3\t.\t+\t0\tID=x;Parent=g;protein_id=p',
        'c\t.\tCDS\t4\t9\t.\t+\t0\tID=x;Parent=g;protein_id=p'])
    assert r['errors']==0 and r['proteins']['matched']==1

