"""Select two homologous medaka POA/consensus examples without changing bases."""
from Bio import SeqIO
from pathlib import Path
import argparse

def main():
    p=argparse.ArgumentParser();p.add_argument('--poa',required=True);p.add_argument('--consensus',required=True);p.add_argument('--out-dir',required=True)
    a=p.parse_args();out=Path(a.out_dir);out.mkdir(parents=True,exist_ok=True)
    for source,name in [(a.poa,'medaka_poa.fa'),(a.consensus,'medaka_consensus.fa')]:
        records=[]
        for rec in SeqIO.parse(source,'fasta'):
            if '112964_113020' in rec.id:
                label='hap1' if '_hap1_' in rec.id else 'hap2'
                records.append((label,str(rec.seq)))
        if sorted(x[0] for x in records)!=['hap1','hap2']:raise ValueError('Missing expected haplotypes')
        (out/name).write_text(''.join(f'>{label}\n{seq}\n' for label,seq in sorted(records)))

if __name__=='__main__':main()
