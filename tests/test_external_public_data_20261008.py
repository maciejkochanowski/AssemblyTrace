"""Public-data integration regression tests (not a population sensitivity estimate)."""
import json
from pathlib import Path
from assemblytrace.annotation import audit_annotation

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT / 'validation' / 'external_20261008' / 'fixtures'




def test_refseq_thrl_real_sequence_and_perturbations():
    base=FIX/'RefSeq_NC_000913.3_thrL'
    faa=base/'NC_000913.3_thrL.faa'
    fa=base/'NC_000913.3_thrL.fasta'
    r=audit_annotation(fa,base/'original.gff3',faa=faa)
    assert r['errors']==0 and r['proteins']['matched']==1
    for case, expected in [
        ('missing_parent','MISSING_PARENT'),
        ('unknown_contig','UNKNOWN_CONTIG'),
        ('out_of_bounds','INVALID_COORDINATES'),
        ('strand_mismatch','PARENT_STRAND_MISMATCH')]:
        out=audit_annotation(fa,base/f'{case}.gff3',faa=faa)
        assert expected in {issue['code'] for issue in out['issues']}
