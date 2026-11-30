"""Pin reference inputs, validate FASTQ pairing and align retained read prefixes.

Run from the project root. Requires minimap2 at --minimap2 and pysam.
This is computational evidence validation, not a polishing experiment.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import time
import urllib.request
import pysam

ROOT = Path('validation/continuation_20261014')
READS = ROOT / 'real_reads'
COMMIT = '08dab620bffa104d1e3f827f6d4e8461766ad908'
BASE = f'https://raw.githubusercontent.com/gbouras13/depth_vs_polishing_analysis/{COMMIT}'
SAMPLES = {'lari': 'ATCC_35221_Campylobacter_lari',
           'jejuni': 'ATCC_33560_Campylobacter_jejuni'}

def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''): h.update(block)
    return h.hexdigest()

def fastq(path):
    with gzip.open(path, 'rt') as f:
        while True:
            name = f.readline()
            if not name: return
            seq, plus, qual = (f.readline().rstrip('\n') for _ in range(3))
            if not name.startswith('@') or not plus.startswith('+') or len(seq) != len(qual):
                raise ValueError(f'Invalid FASTQ: {path}')
            yield name.split()[0].removesuffix('/1').removesuffix('/2'), len(seq)

def main():
    global ROOT, READS
    ap=argparse.ArgumentParser(); ap.add_argument('--minimap2', default='tools/minimap2-2.30/minimap2')
    ap.add_argument('--reads-dir',type=Path,default=READS)
    ap.add_argument('--out',type=Path,required=True,help='New output directory; existing evidence is never overwritten')
    args=ap.parse_args();ROOT=args.out;READS=args.reads_dir
    ROOT.mkdir(parents=True,exist_ok=False)
    out=ROOT/'alignments'; out.mkdir()
    provenance={'source_commit':COMMIT, 'minimap2_version':subprocess.check_output([args.minimap2,'--version'],text=True).strip(),
                'pysam_version':pysam.__version__, 'sources':[], 'fastq_checks':[], 'alignments':[]}
    expected={x['sample']:x for x in json.loads(Path('validation/results_v050/whole_genome_bouras_summary.json').read_text())['genomes']}
    for label,sample in SAMPLES.items():
        for folder,key in [('ont_assemblies','sha256_ont_gzip'),('reference_assemblies','sha256_curated_gzip')]:
            dest=out/f'{label}_{folder}.fasta.gz';url=f'{BASE}/{folder}/{sample}.fasta.gz'
            if not dest.exists():
                with urllib.request.urlopen(url,timeout=60) as f: dest.write_bytes(f.read())
            if sha(dest)!=expected[sample][key]:raise ValueError(f'Reference checksum mismatch: {dest}')
            provenance['sources'].append(dict(path=str(dest),url=url,sha256=sha(dest)))
        errors=out/f'{label}.errors';url=f'{BASE}/ont_assemblies/{sample}.errors'
        if not errors.exists():
            with urllib.request.urlopen(url,timeout=60) as f:errors.write_bytes(f.read())
        provenance['sources'].append(dict(path=str(errors),url=url,sha256=sha(errors)))
        ref=out/f'{label}_draft.fa'
        with gzip.open(out/f'{label}_ont_assemblies.fasta.gz','rt') as f:ref.write_text(f.read())
        pysam.faidx(str(ref))
        for tech in ['ont','illumina']:
            mates=[READS/f'{label}_{tech}_{m}.fastq.gz' for m in ([1] if tech=='ont' else [1,2])]
            ids=[]
            for path in mates:
                original=json.loads(path.with_suffix('.json').read_text())
                if sha(path)!=original['sha256']:raise ValueError(f'FASTQ checksum changed: {path}')
                records=list(fastq(path)); ids.append([r[0] for r in records])
                counts={'records':len(records),'bases':sum(r[1] for r in records)}
                if any(counts[k]!=original[k] for k in counts):raise ValueError(f'FASTQ count mismatch: {path}')
                provenance['fastq_checks'].append(dict(path=str(path),**counts,sha256=sha(path)))
            if len(ids)==2 and ids[0]!=ids[1]:raise ValueError(f'Mate IDs/order differ: {label}')
            if len(ids[0])!=len(set(ids[0])):raise ValueError(f'Duplicate read IDs: {label} {tech}')

    def align(task):
        label,tech=task;ref=out/f'{label}_draft.fa';sam=out/f'{label}_{tech}.sam';bam=out/f'{label}_{tech}.bam'
        inputs=[READS/f'{label}_{tech}_{m}.fastq.gz' for m in ([1] if tech=='ont' else [1,2])]
        cmd=[args.minimap2,'-ax','map-ont' if tech=='ont' else 'sr','-t','2',str(ref),*map(str,inputs)]
        start=time.monotonic()
        with sam.open('w') as dst,(out/f'{label}_{tech}_minimap2.log').open('w') as log:
            subprocess.run(cmd,stdout=dst,stderr=log,check=True)
        pysam.sort('-@','2','-o',str(bam),str(sam));pysam.index(str(bam))
        cram=out/f'{label}_{tech}.cram'
        with pysam.AlignmentFile(str(bam),'rb') as src, pysam.AlignmentFile(str(cram),'wc',header=src.header,
                reference_filename=str(ref),format_options=[b'version=3.0']) as dst:
            for r in src:dst.write(r)
        pysam.index(str(cram))
        pysam.quickcheck(str(bam),str(cram))
        counts={'records':0,'primary_mapped':0,'primary_mapq20':0,'secondary':0,'supplementary':0,'unmapped':0}
        with pysam.AlignmentFile(str(bam),'rb') as src:
            for r in src:
                counts['records']+=1
                if r.is_secondary:counts['secondary']+=1
                if r.is_supplementary:counts['supplementary']+=1
                if r.is_unmapped:counts['unmapped']+=1
                if not (r.is_unmapped or r.is_secondary or r.is_supplementary):
                    counts['primary_mapped']+=1
                    counts['primary_mapq20']+=int(20<=r.mapping_quality<255)
        result=dict(sample=label,technology=tech,command=cmd,seconds=round(time.monotonic()-start,2),counts=counts,
                    hashes={str(p):sha(p) for p in [ref,sam,bam,cram]})
        print(json.dumps({k:v for k,v in result.items() if k!='hashes'}),flush=True)
        return result
    # Keep pysam samtools dispatch and file codecs sequential. Their shared
    # process state is not assumed safe across simultaneous dispatch calls.
    provenance['alignments']=[align((x,y)) for x in SAMPLES for y in ['ont','illumina']]
    (ROOT/'alignment_manifest.json').write_text(json.dumps(provenance,indent=2)+'\n')

if __name__=='__main__':main()
