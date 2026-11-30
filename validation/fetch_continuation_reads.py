"""Fetch deterministic complete-record prefixes, not random or full-run samples."""
import concurrent.futures,gzip,hashlib,json,pathlib,urllib.request,time
ROOT=pathlib.Path('validation/continuation_20261014/real_reads');ROOT.mkdir(parents=True,exist_ok=True)
RUNS={'lari_ont':'SRR27638396','lari_illumina':'SRR26899115','jejuni_ont':'SRR27638397','jejuni_illumina':'SRR26899120'}
EXPECTED=json.loads(pathlib.Path(__file__).with_name('continuation_prefix_sha256.json').read_text())
def verify_prefix(path):
 h=hashlib.sha256()
 with gzip.open(path,'rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 if h.hexdigest()!=EXPECTED[path.name]:raise ValueError(f'Uncompressed FASTQ prefix checksum mismatch: {path}')
 return h.hexdigest()
def fetch(label,acc):
 u=f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={acc}&result=read_run&fields=run_accession,fastq_ftp,fastq_bytes,fastq_md5&format=json'
 meta=json.load(urllib.request.urlopen(u,timeout=90))[0]
 (ROOT/f'{label}_ena.json').write_text(json.dumps(meta,indent=2))
 rows=[]
 for i,url in enumerate(meta['fastq_ftp'].split(';'),1):
  p=ROOT/f'{label}_{i}.fastq.gz'; manifest=p.with_suffix('.json')
  if p.exists() and manifest.exists():
   verify_prefix(p);rows.append(json.loads(manifest.read_text()));continue
  n=bases=0;start=time.time()
  with urllib.request.urlopen('https://'+url,timeout=90) as response,gzip.GzipFile(fileobj=response) as src, gzip.open(str(p)+'.part','wb') as out:
   while True:
    rec=[src.readline() for _ in range(4)]
    if not rec[0]:break
    if not rec[0].startswith(b'@') or not rec[2].startswith(b'+') or len(rec[1].strip())!=len(rec[3].strip()):raise ValueError('Invalid FASTQ')
    out.write(b''.join(rec));n+=1;bases+=len(rec[1].strip())
    if ('ont' in label and bases>=100_000_000) or ('illumina' in label and n>=200_000):break
  pathlib.Path(str(p)+'.part').replace(p)
  row=dict(label=label,accession=acc,mate=i,records=n,bases=bases,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),source='https://'+url,selection='First complete records until 100M bases (ONT) or 200000 records per mate (Illumina); not random; full source MD5 not verified',seconds=round(time.time()-start,1))
  row['uncompressed_sha256']=verify_prefix(p)
  manifest.write_text(json.dumps(row,indent=2));rows.append(row);print(json.dumps(row),flush=True)
 return rows
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
  rows=list(pool.map(lambda p:fetch(*p),RUNS.items()))
 (ROOT/'manifest.json').write_text(json.dumps(rows,indent=2))
