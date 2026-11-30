"""Build and validate wheel, minimal runtime, and sdist in separate environments."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile

PROJECT=Path(__file__).resolve().parents[1]

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True)
    args=ap.parse_args();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    environment=os.environ.copy();environment.pop('PYTHONPATH',None)
    executions=[]
    def run(name,argv,cwd=out):
        with (out/(name+'.log')).open('w') as log:
            r=subprocess.run(list(map(str,argv)),cwd=cwd,env=environment,stdout=log,stderr=subprocess.STDOUT)
        executions.append(dict(name=name,command=list(map(str,argv)),cwd=str(cwd),returncode=r.returncode))
        (out/'executions.json').write_text(json.dumps(executions,indent=2))
        print(name,r.returncode,flush=True)
        if r.returncode:raise SystemExit(r.returncode)
    wheel=PROJECT/'dist/assemblytrace-1.0.0-py3-none-any.whl'
    sdist=PROJECT/'dist/assemblytrace-1.0.0.tar.gz'
    for label,artifact,extras in [('minimal',wheel,''),('wheel',wheel,'[bam,validation,test]'),('sdist',sdist,'[bam,validation,test]')]:
        env=out/label
        if env.exists():raise SystemExit(f'Refusing to reuse non-clean environment: {env}')
        run(label+'_venv',[sys.executable,'-m','venv',env])
        py=env/'bin/python'
        run(label+'_install',[py,'-m','pip','install',str(artifact)+extras])
        run(label+'_dependencies',[py,'-m','pip','check'])
        code=('import assemblytrace,sys;from pathlib import Path; '
              'print(assemblytrace.__version__,assemblytrace.__file__); '
              'assert assemblytrace.__version__=="1.0.0"; '
              'assert Path(assemblytrace.__file__).resolve().is_relative_to(Path(sys.prefix).resolve())')
        run(label+'_import',[py,'-c',code])
        run(label+'_cli',[py,'-m','assemblytrace','identity',PROJECT/'examples/assembly_before.fa',
                          PROJECT/'examples/assembly_after.fa','--output',out/(label+'_identity.json')])
        if label=='wheel':
            run('wheel_full_tests',[py,'-m','pytest','-q'],PROJECT)
        else:
            unpacked=out/'source';unpacked.mkdir()
            with tarfile.open(sdist) as archive:archive.extractall(unpacked,filter='data')
            run('sdist_distributed_tests',[py,'-m','pytest','-q'],unpacked/'assemblytrace-1.0.0')

if __name__=='__main__':main()
