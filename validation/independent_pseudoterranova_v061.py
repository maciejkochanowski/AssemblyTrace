"""Independent Biopython check of the real Pseudoterranova FASTA inputs.

No AssemblyTrace imports. This is a content check, not variant truth.
"""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
from Bio import SeqIO


def analyze(path):
    counts=Counter(); total=0; num=0; order=hashlib.sha256()
    with Path(path).open('rt') as f:
        for record in SeqIO.parse(f,'fasta'):
            seq=str(record.seq).upper()
            digest=hashlib.blake2b(seq.encode(),digest_size=32).hexdigest()
            counts[digest]+=1
            num+=1;total+=len(seq)
            order.update(f'{digest}\n'.encode())
    return counts,{'file':str(path),'contigs':num,'total_bp':total,'ordered_sequence_digest':order.hexdigest()}


def run(files):
    observed={}
    for label,path in files.items():
        observed[label]=analyze(path)
    pairwise={}
    for a,b in [('polished','KO1'),('KO1','later')]:
        x,y=observed[a][0],observed[b][0]
        shared=sum((x&y).values())
        pairwise[f'{a}_vs_{b}']={'shared_sequence_copies':shared,
                                'unmatched_a':sum((x-y).values()),
                                'unmatched_b':sum((y-x).values()),
                                'sequence_multisets_equal':x==y,
                                'sequence_order_equal':observed[a][1]['ordered_sequence_digest']==observed[b][1]['ordered_sequence_digest']}
    return {'method':'Biopython FASTA parser; BLAKE2b-256 per sequence; Counter intersection; SHA256 ordered sequence digest; independent of AssemblyTrace',
            'files':{k:v[1] for k,v in observed.items()},'pairs':pairwise}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--polished',required=True);p.add_argument('--ko1',required=True);p.add_argument('--later',required=True);p.add_argument('--output',required=True)
    a=p.parse_args();res=run({'polished':a.polished,'KO1':a.ko1,'later':a.later})
    Path(a.output).write_text(json.dumps(res,indent=2)+'\n')
    print(json.dumps(res['pairs'],indent=2))
