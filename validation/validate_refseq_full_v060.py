"""Full public NCBI RefSeq GFF3/FASTA/FAA integration and independent oracle.

Run explicitly with network access (not part of fast unit suite):
python validation/validate_refseq_full_v060.py --out validation/results/refseq_full_v060.json

NCBI files are fetched only from the official FTP release directory and checked
against the sha256 digests observed in the prior independently executed audit.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
from assemblytrace.annotation import audit_annotation

BASE='https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/'
PREFIX='GCF_000005845.2_ASM584v2_'
FILES={
 'genomic.fna.gz':'a96d3cfa58c88d477013c768f90a11d2386d42a70d566abfb6d9013dcbd24255',
 'genomic.gff.gz':'afdf03dc1d06e423d874ee29d9e0df14f5d32baf893f4da9f93aa721eb5f495e',
 'protein.faa.gz':'283c91ff66d0597f2488fd1c00ad40f8d0a0b37a92f981b6148d75fa4a934896',
}


def fetch(cache):
    cache.mkdir(parents=True,exist_ok=True)
    paths={}
    for short,expected in FILES.items():
        path=cache/(PREFIX+short)
        if not path.is_file():
            with urlopen(BASE+path.name,timeout=120) as response, path.open('wb') as out:
                while block:=response.read(1024*1024):out.write(block)
        digest=hashlib.sha256()
        with path.open('rb') as fh:
            for block in iter(lambda:fh.read(1024*1024),b''):
                digest.update(block)
        actual=digest.hexdigest()
        if actual!=expected:raise RuntimeError(f'SHA256 mismatch for {short}: {actual} != {expected}')
        paths[short]=path
    return paths


def independent_oracle(fasta,gff,faa):
    try:
        from .refseq_oracle import independent_inventory
    except ImportError:
        from refseq_oracle import independent_inventory
    inventory = independent_inventory(fasta,gff,faa)
    states = inventory['protein_states']
    return {'matched': states.get('PASS',0), 'mismatched': states.get('FAIL',0),
            'not_evaluable': states.get('NOT_EVALUABLE',0), 'groups': inventory['groups'],
            'exclusion_reasons': inventory['exclusion_reasons']}


def main():
    p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,default=Path('validation/cache/refseq'))
    p.add_argument('--out',type=Path,default=Path('validation/results/refseq_full_v060.json'))
    args=p.parse_args();files=fetch(args.cache)
    result=audit_annotation(files['genomic.fna.gz'],files['genomic.gff.gz'],faa=files['protein.faa.gz'])
    oracle=independent_oracle(files['genomic.fna.gz'],files['genomic.gff.gz'],files['protein.faa.gz'])
    summary={'source':BASE,'sha256':FILES,'tool':result,'independent_biopython_oracle':oracle,
             'comparison':{'tool_matches_oracle':result['proteins']['matched']==oracle.get('matched',0),
                           'tool_mismatches_oracle':result['proteins']['mismatched']==oracle.get('mismatched',0)}}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(summary,indent=2))
    print(json.dumps({'features':result['features'],'proteins':result['proteins'],'oracle':oracle,
                      'comparison':summary['comparison']},indent=2))
    if result['errors'] or not all(summary['comparison'].values()):raise SystemExit(1)

if __name__=='__main__':main()
