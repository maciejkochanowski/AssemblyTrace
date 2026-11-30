"""Independent checker must reject literal counterexamples without auditor helpers."""
import gzip
import pytest
from validation import recovery_artifact_audit as recovery
from validation import validate_refseq_full_v060 as refseq
from assemblytrace import annotation


@pytest.mark.parametrize('compressed',[False,True])
@pytest.mark.parametrize('nt,aa,table,state',[
 ('ATGAAATAA','MK',11,'PASS'),('ATGAAATAA','MK*',11,'PASS'),
 ('ATGAAATAA','MK**',11,'FAIL'),('ATGTAATAA','M',11,'NOT_EVALUABLE'),
 ('ATGTGATAA','MW',11,'NOT_EVALUABLE'),('ATGTGATAA','MW',4,'PASS')])
def test_oracle_literal_expectations(tmp_path,nt,aa,table,state,compressed):
    contents=['>ctg\n'+nt+'\n',f'ctg\t.\tCDS\t1\t{len(nt)}\t.\t+\t0\tID=c;protein_id=p;transl_table={table}\n','>p\n'+aa+'\n']
    paths=[]
    for name,content in zip(('a.fa','a.gff3','a.faa'),contents):
        p=tmp_path/(name+('.gz' if compressed else ''))
        p.write_bytes(gzip.compress(content.encode()) if compressed else content.encode()); paths.append(p)
    inv=recovery.independent_inventory(*paths)
    assert inv['protein_states']=={state:1}
    counts=refseq.independent_oracle(*paths)
    assert counts['matched']==int(state=='PASS')
    assert counts['mismatched']==int(state=='FAIL')
    assert counts['not_evaluable']==int(state=='NOT_EVALUABLE')
    assert counts['groups']==1


def test_oracle_is_independent_of_production_parser_and_normalizer(tmp_path,monkeypatch):
    def forbidden(*args,**kwargs): raise RuntimeError('production helper called')
    monkeypatch.setattr(annotation,'parse_gff',forbidden)
    monkeypatch.setattr(annotation,'_without_terminal_stop',forbidden)
    monkeypatch.setattr(refseq,'parse_gff',forbidden,raising=False)
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]/'validation/external_20261008/fixtures/RefSeq_NC_000913.3_thrL'
    paths=[root/n for n in ('NC_000913.3_thrL.fasta','original.gff3','NC_000913.3_thrL.faa')]
    assert recovery.independent_inventory(*paths)['protein_states']=={'PASS':1}
    assert refseq.independent_oracle(*paths)['matched']==1
