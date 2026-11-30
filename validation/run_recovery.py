"""Reproduce the recovered validation with logs and explicit exit codes."""
import datetime, hashlib, importlib.metadata, json, pathlib, platform, subprocess, sys

ROOT=pathlib.Path(__file__).resolve().parents[1]
OUT=ROOT/'validation/recovery_20261014'

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    commands=[
      ('medaka_fetch',[sys.executable,'validation/fetch_public_medaka.py']),
      ('tests_final',[sys.executable,'-m','pytest','-q']),
      ('refseq_final',[sys.executable,'validation/validate_refseq_full_v060.py','--out','validation/recovery_20261014/refseq_final.json']),
      ('artifact_audit',[sys.executable,'validation/recovery_artifact_audit.py']),
      ('cram_basic',[sys.executable,'validation/validate_cram_pysam.py']),
    ]
    manifest={'started_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
      'python':sys.version,'platform':platform.platform(),
      'versions':{p:importlib.metadata.version(p) for p in ['assemblytrace','biopython','pysam','pytest']},
      'executions':[]}
    for label,argv in commands:
        with (OUT/(label+'.log')).open('w') as log:
            proc=subprocess.run(argv,cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
        manifest['executions'].append({'name':label,'argv':argv,'returncode':proc.returncode})
        (OUT/'execution_manifest.json').write_text(json.dumps(manifest,indent=2))
        print(label,proc.returncode,flush=True)
        if proc.returncode:raise SystemExit(proc.returncode)
    files=[*ROOT.glob('src/assemblytrace/*.py'),*ROOT.glob('tests/*.py'),
           *ROOT.glob('validation/cache/refseq/*'),*ROOT.glob('validation/external/*')]
    manifest['input_and_code_sha256']={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files if p.is_file()}
    manifest['completed_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
    (OUT/'execution_manifest.json').write_text(json.dumps(manifest,indent=2))

if __name__=='__main__':main()
