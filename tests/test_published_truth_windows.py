"""Published biological windows, aligned independently by Bouras et al. (2024)."""
from pathlib import Path
from validation.validate_published_truth_windows import independent_events, aligned_cs
from assemblytrace.change import parse_cs_paf


def test_published_windows_32_events(tmp_path):
    source=Path(__file__).resolve().parents[1]/'validation/published_truth/ont_errors_aligned.tsv'
    b=[];a=[];p=[];truth=[]
    for i,line in enumerate(source.read_text().splitlines(),1):
        sample,x,y=line.split('\t')
        name=f'w{i}'
        before=x.replace('-','');after=y.replace('-','')
        b.append(f'>{name}\n{before}\n');a.append(f'>{name}\n{after}\n')
        p.append(f'{name}\t{len(after)}\t0\t{len(after)}\t+\t{name}\t{len(before)}\t0\t{len(before)}\t{min(len(before),len(after))}\t{max(len(before),len(after))}\t60\tcs:Z:{aligned_cs(x,y)}\n')
        truth.extend((name,k,r,alt) for k,r,alt in independent_events(x,y))
    old=tmp_path/'old.fa';new=tmp_path/'new.fa';paf=tmp_path/'variants.paf'
    old.write_text(''.join(b));new.write_text(''.join(a));paf.write_text(''.join(p))
    result=parse_cs_paf(paf,before=old,after=new)
    called=[(v['contig'],v['type'],v['ref'],v['alt']) for v in result['variants']]
    assert sorted(called)==sorted(truth)
    assert len(truth)==32
    assert sum(max(len(r),len(a)) for _,_,r,a in truth)==37
    assert result['unresolved']==[]
