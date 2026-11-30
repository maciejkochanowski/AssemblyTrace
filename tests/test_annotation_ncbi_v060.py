"""NCBI transl_table, start codon and non-evaluable biological exceptions."""
from assemblytrace.annotation import audit_annotation


def run(tmp_path, nt, protein, table=11, attrs=''):
    fa=tmp_path/'ref.fa';fa.write_text('>ctg\n'+nt+'\n')
    gff=tmp_path/'a.gff3'
    gff.write_text('##gff-version 3\n'+f'ctg\tRefSeq\tgene\t1\t{len(nt)}\t.\t+\t.\tID=gene1\n'
                   +f'ctg\tRefSeq\tCDS\t1\t{len(nt)}\t.\t+\t0\tID=cds1;Parent=gene1;protein_id=NP1;transl_table={table}'+attrs+'\n')
    faa=tmp_path/'a.faa';faa.write_text('>NP1\n'+protein+'\n')
    return audit_annotation(fa,gff,faa=faa)


def test_alternative_bacterial_start_is_methionine(tmp_path):
    r=run(tmp_path,'GTGAAATAA','MK',11)
    assert r['errors']==0 and r['proteins']['matched']==1,r


def test_table_4_reassigns_tga_to_tryptophan(tmp_path):
    r=run(tmp_path,'ATGTGATAA','MW',4)
    assert r['errors']==0 and r['proteins']['matched']==1,r


def test_wrong_table_fails_to_match(tmp_path):
    r=run(tmp_path,'ATGTGATAA','MW',11)
    assert r['proteins']['mismatched']==1 and r['errors']==1


def test_translation_exception_is_not_a_false_mismatch(tmp_path):
    r=run(tmp_path,'ATGTGATAA','MW',11,';transl_except=(pos:4..6%2Caa:Trp)')
    assert r['errors']==0 and r['proteins']['not_evaluable']==1
    assert r['proteins']['not_evaluable_reasons']['translation_exception_or_pseudogene']==1


def test_unsupported_table_is_explicit_not_evaluable(tmp_path):
    r=run(tmp_path,'ATGAAATAA','MK',999)
    assert r['errors']==0 and r['proteins']['not_evaluable']==1
    assert r['proteins']['not_evaluable_reasons']['unsupported_translation_table']==1


def test_release_audit_flags_partial_protein_evaluation(tmp_path):
    from assemblytrace.release import audit_release
    fa=tmp_path/'ref.fa';fa.write_text('>ctg\nATGTGATAA\n')
    gff=tmp_path/'ref.gff3';gff.write_text('##gff-version 3\nctg\t.\tgene\t1\t9\t.\t+\t.\tID=g1\n'
        'ctg\t.\tCDS\t1\t9\t.\t+\t0\tID=c1;Parent=g1;protein_id=p1;transl_table=11;transl_except=(pos:4..6%2Caa:Trp)\n')
    faa=tmp_path/'ref.faa';faa.write_text('>p1\nMW\n')
    r=audit_release(fa,gff=gff,faa=faa)
    assert r['status']=='review' and r['issue_counts']['error']==0
    assert 'PROTEIN_CONCORDANCE_PARTIAL' in {x['code'] for x in r['issues']}
