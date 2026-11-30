"""Regression: GFF3 comma separators are parsed *before* percent-decoding.

In GFF3, %2C is a literal comma in an identifier, not a multi-parent separator.
"""
from assemblytrace.annotation import audit_annotation, parse_gff


def test_percent_encoded_comma_is_not_parent_separator(tmp_path):
    fasta = tmp_path / 'ref.fa'
    fasta.write_text('>ctg\nATGAAATAA\n')
    gff = tmp_path / 'genes.gff3'
    gff.write_text('##gff-version 3\n'
                   'ctg\t.\tgene\t1\t9\t.\t+\t.\tID=gene%2C1\n'
                   'ctg\t.\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=gene%2C1;protein_id=P1\n')
    records = parse_gff(gff)
    assert records[1]['parents'] == ['gene,1']
    result = audit_annotation(fasta, gff)
    assert not [x for x in result['issues'] if x['code'] == 'MISSING_PARENT']


def test_multiple_parents_with_encoded_comma(tmp_path):
    fasta = tmp_path / 'ref.fa'
    fasta.write_text('>ctg\nATGAAATAA\n')
    gff = tmp_path / 'genes.gff3'
    gff.write_text('##gff-version 3\n'
                   'ctg\t.\tgene\t1\t9\t.\t+\t.\tID=gene%2C1\n'
                   'ctg\t.\tgene\t1\t9\t.\t+\t.\tID=gene2\n'
                   'ctg\t.\tCDS\t1\t9\t.\t+\t0\tID=cds1;Parent=gene%2C1,gene2;protein_id=P1\n')
    records = parse_gff(gff)
    assert records[2]['parents'] == ['gene,1', 'gene2']
    result = audit_annotation(fasta, gff)
    assert result['errors'] == 0, result['issues']
