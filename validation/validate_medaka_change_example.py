"""Compare authentic public medaka test POA/consensus sequences with Biopython.

The supplied input FASTA files are excerpts from medaka test fixtures. They
are not an independent biological truth set. Multiple optimal alignments
are reported, not silently reduced to a unique indel position.
"""
from Bio import SeqIO, Align
from assemblytrace.change import parse_cs_paf
from pathlib import Path
import argparse, json, hashlib


def cs_from_alignment(a,ref,query):
    coords=a.coordinates;tokens=[]
    for j in range(len(coords[0])-1):
        x0,x1=int(coords[0,j]),int(coords[0,j+1]);y0,y1=int(coords[1,j]),int(coords[1,j+1])
        dr=x1-x0;dq=y1-y0
        if dr and dq:
            for x,y in zip(ref[x0:x1],query[y0:y1]):
                if x==y:
                    if tokens and tokens[-1].startswith(':'):tokens[-1]=':'+str(int(tokens[-1][1:])+1)
                    else:tokens.append(':1')
                else:tokens.append('*'+x.lower()+y.lower())
        elif dr:tokens.append('-'+ref[x0:x1].lower())
        elif dq:tokens.append('+'+query[y0:y1].lower())
    return ''.join(tokens)


def main():
    p=argparse.ArgumentParser();p.add_argument('--before',required=True);p.add_argument('--after',required=True);p.add_argument('--output',required=True)
    a=p.parse_args()
    before={r.id:str(r.seq).upper() for r in SeqIO.parse(a.before,'fasta')}
    after={r.id:str(r.seq).upper() for r in SeqIO.parse(a.after,'fasta')}
    aligner=Align.PairwiseAligner(mode='global',match_score=2,mismatch_score=-3,open_gap_score=-5,extend_gap_score=-1)
    rows=[];paf=[]
    for name in sorted(set(before)&set(after)):
        b=before[name];q=after[name]
        aln=aligner.align(b,q)
        cs=cs_from_alignment(aln[0],b,q)
        paf.append(f'{name}\t{len(q)}\t0\t{len(q)}\t+\t{name}\t{len(b)}\t0\t{len(b)}\t{min(len(q),len(b))}\t{max(len(q),len(b))}\t60\tcs:Z:{cs}')
        rows.append({'name':name,'before_length':len(b),'after_length':len(q),'optimal_alignments':len(aln),'cs_representative':cs})
    out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True)
    paf_path=out.with_suffix('.paf');paf_path.write_text('\n'.join(paf)+'\n')
    result=parse_cs_paf(paf_path,before=a.before,after=a.after)
    for v in result['variants']:
        assert v['sequence_verification']=='both_fastas'
    assert not result['unresolved'],result['unresolved']
    summary={'source':'nanoporetech/medaka medaka/test/data/tandem/truth/decompose/{poa,consensus}.fasta',
             'source_git_blobs':{'poa':'c173708421521a1a99534f7beb9f840bc19b3422',
                                 'consensus':'bd0d2c1f7748bd34c86daa713ee5f6d675e4fe92'},
             'local_subset_sha256':{str(Path(a.before).name):hashlib.sha256(Path(a.before).read_bytes()).hexdigest(),
                                    str(Path(a.after).name):hashlib.sha256(Path(a.after).read_bytes()).hexdigest()},
             'independent_biopython_alignments':rows,'assemblytrace_variants':result['variants'],
             'unresolved':result['unresolved'],
             'scope':'Real medaka test pipeline output; representative alignment only. No unique indel coordinates in repeat contexts; not a biological truth set.'}
    out.write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({'records':len(rows),'optimal_alignment_counts':[x['optimal_alignments'] for x in rows],
                      'variants':result['variants']},indent=2))

if __name__=='__main__':main()
