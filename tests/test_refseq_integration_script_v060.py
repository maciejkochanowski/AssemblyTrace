"""Offline contract for the full RefSeq validation script using real thrL data."""
import gzip
from pathlib import Path
from validation.validate_refseq_full_v060 import independent_oracle
from assemblytrace.annotation import audit_annotation


def test_refseq_independent_oracle_and_assemblytrace_agree_on_real_thrl(tmp_path):
    root=Path(__file__).resolve().parents[1]/'validation/external_20261008/fixtures/RefSeq_NC_000913.3_thrL'
    paths=[]
    for name in ('NC_000913.3_thrL.fasta','original.gff3','NC_000913.3_thrL.faa'):
        source=root/name
        dest=tmp_path/(name+'.gz')
        with gzip.open(dest,'wt') as out:out.write(source.read_text())
        paths.append(dest)
    fa,gff,faa=paths
    tool=audit_annotation(fa,gff,faa=faa)
    independent=independent_oracle(fa,gff,faa)
    assert tool['proteins']['matched']==independent['matched']==1
    assert tool['errors']==independent.get('mismatched',0)==0
