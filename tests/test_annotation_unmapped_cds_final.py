"""Real yeast pseudogene CDS records must not disappear from FAA accounting."""
import pytest

from assemblytrace.annotation import audit_annotation


@pytest.mark.parametrize('identifier', ['ID=pseudo_cds;', ''])
def test_unmapped_multipart_cds_is_one_explicit_exclusion(tmp_path, identifier):
    # Removing missing-protein_id accounting would incorrectly report all evaluated.
    fasta = tmp_path / 'ref.fna'
    fasta.write_text('>c\nATGAAATAAATGAAATAA\n')
    faa = tmp_path / 'ref.faa'
    faa.write_text('>p\nMK\n')
    gff = tmp_path / 'ref.gff3'
    gff.write_text(
        'c\t.\tgene\t1\t9\t.\t+\t.\tID=g\n'
        'c\t.\tCDS\t1\t9\t.\t+\t0\tID=good;Parent=g;protein_id=p\n'
        'c\t.\tpseudogene\t10\t18\t.\t+\t.\tID=pg;pseudo=true\n'
        f'c\t.\tCDS\t10\t13\t.\t+\t0\t{identifier}Parent=pg;pseudo=true\n'
        f'c\t.\tCDS\t14\t18\t.\t+\t2\t{identifier}Parent=pg;pseudo=true\n')
    result = audit_annotation(fasta, gff, faa=faa)
    assert result['errors'] == 0
    assert result['proteins']['matched'] == 1
    assert result['proteins']['not_evaluable'] == 1
    assert result['proteins']['not_evaluable_reasons']['missing_protein_id'] == 1
    assert result['proteins']['status'] == 'partially_evaluated'


def test_anonymous_unmapped_cds_rows_are_not_silently_lost(tmp_path):
    # Without IDs or parents, two rows cannot safely be inferred to be one feature.
    fasta = tmp_path / 'ref.fna'
    fasta.write_text('>c\nATGAAATAAATGAAATAA\n')
    faa = tmp_path / 'ref.faa'
    faa.write_text('')
    gff = tmp_path / 'ref.gff3'
    gff.write_text('c\t.\tCDS\t1\t9\t.\t+\t0\t.\n'
                   'c\t.\tCDS\t10\t18\t.\t+\t0\t.\n')
    result = audit_annotation(fasta, gff, faa=faa)
    assert result['proteins']['not_evaluable'] == 2
    assert result['proteins']['not_evaluable_reasons']['missing_protein_id'] == 2
    assert result['proteins']['status'] == 'not_evaluable'
