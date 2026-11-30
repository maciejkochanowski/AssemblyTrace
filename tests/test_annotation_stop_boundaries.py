"""Literal protein expectations catch over-normalization on either side."""
import pytest
from Bio.Seq import Seq
from assemblytrace.annotation import audit_annotation
from assemblytrace.release import audit_release


def files(tmp_path, nt, protein, strand='+', multipart=False, table=11, attrs=''):
    fa, gff, faa = (tmp_path/n for n in ('a.fa','a.gff3','a.faa'))
    if multipart:
        nt=nt[:4]+'CCC'+nt[4:]
        segments=[(1,4,0),(8,len(nt),2)]
    else: segments=[(1,len(nt),0)]
    if strand=='-':
        nt=str(Seq(nt).reverse_complement())
        segments=[(len(nt)-end+1,len(nt)-start+1,phase) for start,end,phase in segments]
    fa.write_text('>ctg\n'+nt+'\n')
    rows=[f'ctg\t.\tgene\t1\t{len(nt)}\t.\t{strand}\t.\tID=g']
    rows += [f'ctg\t.\tCDS\t{s}\t{e}\t.\t{strand}\t{p}\tID=c;Parent=g;protein_id=prot;transl_table={table}{attrs}' for s,e,p in segments]
    gff.write_text('##gff-version 3\n'+'\n'.join(rows)+'\n')
    faa.write_text('>prot\n'+protein+'\n')
    return fa,gff,faa


@pytest.mark.parametrize('strand',['+','-'])
@pytest.mark.parametrize('multipart',[False,True])
@pytest.mark.parametrize('nt,aa,counts',[
 ('ATGAAATAA','MK',(1,0,0)),('ATGAAATAA','MK*',(1,0,0)),
 ('ATGTAATAA','M',(0,1,0)),('ATGTAATAATAA','M',(0,1,0)),
 ('ATGTAA','M**',(0,1,0)),('ATGTAA','M***',(0,1,0)),
 ('ATGTAATAA','M**',(0,0,1)),('ATGTAATAATAA','M***',(0,0,1)),
 ('ATGTAAAAATAA','M*K',(0,0,1)),('ATGTAAAAATAA','MK',(0,1,0)),
])
def test_stop_boundaries(tmp_path,nt,aa,counts,strand,multipart):
    fa,gff,faa=files(tmp_path,nt,aa,strand,multipart)
    r=audit_annotation(fa,gff,faa=faa); p=r['proteins']
    assert (p['matched'],p['mismatched'],p['not_evaluable'])==counts,r
    assert sum(counts)==1
    if counts[2]: assert p['not_evaluable_reasons']['unexpected_internal_stop']==1
    if counts[1]: assert 'PROTEIN_SEQUENCE_MISMATCH' in {i['code'] for i in r['issues']}


@pytest.mark.parametrize('strand',['+','-'])
@pytest.mark.parametrize('nt,aa,table', [('ATGAAATAA','MK',1),('ATGTGATAA','MW',4),('GTGAAATAA','MK',11)])
def test_supported_codes_and_starts(tmp_path,nt,aa,table,strand):
    fa,gff,faa=files(tmp_path,nt,aa,strand,True,table)
    assert audit_annotation(fa,gff,faa=faa)['proteins']['matched']==1


def test_release_mismatch_and_partial_review(tmp_path):
    fa,gff,faa=files(tmp_path,'ATGTAATAA','M')
    assert audit_release(fa,gff=gff,faa=faa)['status']=='fail'
    fa,gff,faa=files(tmp_path,'ATGAAATAA','MK',attrs=';partial=true')
    assert audit_release(fa,gff=gff,faa=faa)['status']=='review'
