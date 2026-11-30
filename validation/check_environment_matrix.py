"""Validate supplied release artifacts in real, independent Python environments.

Example: python validation/check_environment_matrix.py --wheel dist/package.whl \
  --sdist dist/package.tar.gz --environment py310=/tmp/py310/bin/python \
  --environment py312-minimal=/tmp/minimal/bin/python --tests tests --out /tmp/check

Environment names ending in ``-minimal`` install only runtime and test extras;
``-lower`` uses the exact declared lower dependency versions on CPython 3.10.
Other environments install the current bam, validation, and test dependencies.
The supplied interpreters must be independent virtual environments. They may have
preinstalled dependencies, but must not already contain assemblytrace.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import time

LOWER = ["biopython==1.81", "pysam==0.22.0", "scipy==1.10.0",
         "requests==2.28.0", "edlib==1.3.9", "pytest==8.0.0", "coverage==7.0.0"]


def parse_environment(value):
    name, separator, executable = value.partition("=")
    if not separator or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name):
        raise argparse.ArgumentTypeError("environment must be a safe name=python-path")
    python = Path(executable).absolute()
    if not python.is_file():
        raise argparse.ArgumentTypeError(f"Python executable does not exist: {python}")
    return name, python


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def safe_extract(archive, destination):
    """Reject archive links and traversal before writing any member (Python 3.10)."""
    destination = Path(destination).resolve()
    with tarfile.open(archive) as source:
        for member in source.getmembers():
            target = (destination / member.name).resolve()
            if not target.is_relative_to(destination) or not (member.isfile() or member.isdir()):
                raise ValueError(f"Unsafe sdist member: {member.name}")
        source.extractall(destination)


def outside_source(path, source):
    if Path(path).resolve().is_relative_to(Path(source).resolve()):
        raise ValueError(f"Output/test execution must be outside source tree: {path}")


def copy_test_bundle(source_root, destination):
    destination.mkdir()
    for name in ("tests", "validation", "examples"):
        source = source_root / name
        if source.exists():
            shutil.copytree(source, destination / name,
                            ignore=shutil.ignore_patterns("__pycache__", ".pytest_cache", "cache"))
    return destination


PROBE = r'''
import importlib.metadata as metadata, importlib.util, json, platform, sys
from pathlib import Path
import assemblytrace
from Bio.Align import PairwiseAligner
assert platform.python_implementation() == 'CPython'
assert Path(assemblytrace.__file__).resolve().is_relative_to(Path(sys.prefix).resolve())
assert 'site-packages' in str(Path(assemblytrace.__file__).resolve())
assert PairwiseAligner().score('ACGT', 'ACGT') == 4
minimal = sys.argv[2] == 'minimal'
if minimal:
    assert importlib.util.find_spec('pysam') is None, 'minimal environment contains pysam'
else:
    import scipy.linalg, edlib, pysam, requests
    assert scipy.linalg.det([[1., 0.], [0., 2.]]) == 2
    assert edlib.align('ACGT','ACGT')['editDistance'] == 0
    assert pysam.__version__
report = dict(executable=sys.executable, base_executable=sys._base_executable,
              prefix=sys.prefix, python=sys.version, implementation=platform.python_implementation(),
              platform=platform.platform(), machine=platform.machine(),
              package_file=assemblytrace.__file__, package_version=metadata.version('assemblytrace'),
              dependencies={x.metadata['Name']: x.version for x in metadata.distributions()},
              native_imports='passed', minimal_without_pysam=minimal)
Path(sys.argv[1]).write_text(json.dumps(report, indent=2)+'\n')
print(json.dumps(report, indent=2))
'''

SMOKE = r'''
import json, sys
from pathlib import Path
from assemblytrace.core import load
from assemblytrace.sparsediff import diff_sequences, liftover
root, work = map(Path, sys.argv[1:3]); work.mkdir()
a = load(root / 'examples/assembly_before.fa'); b = load(root / 'examples/assembly_after.fa')
report = {}
for c in a:
    if c in b:
        d = diff_sequences(a[c], b[c], contig=c)
        report[c] = {'events': len(d['events']), 'unresolved': d['unresolved'] is not None}
(work / 'smoke.json').write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps(report, indent=2))
'''


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--wheel', type=Path, required=True)
    parser.add_argument('--sdist', type=Path)
    parser.add_argument('--environment', action='append', type=parse_environment, required=True)
    parser.add_argument('--tests', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args(argv)
    source_root = args.tests.resolve().parent
    if not args.tests.is_dir() or args.tests.name != 'tests':
        parser.error('--tests must name the project tests directory')
    if len({name for name, _ in args.environment}) != len(args.environment):
        parser.error('environment names must be unique')
    out = args.out.resolve()
    outside_source(out, source_root)
    if out.exists():
        parser.error('--out must be a new directory')
    out.mkdir(parents=True)
    artifacts = {key: {'path': str(path.resolve()), 'sha256': sha256(path)}
                 for key, path in [('wheel', args.wheel), ('sdist', args.sdist)] if path}
    report = {'started_utc': datetime.now(timezone.utc).isoformat(), 'artifacts': artifacts,
              'source_tests': str(args.tests.resolve()), 'executions': [], 'environments': {}, 'status': 'running'}
    environment = os.environ.copy()
    for key in ('PYTHONPATH', 'PYTHONHOME', 'PYTEST_ADDOPTS', 'PYTEST_PLUGINS'):
        environment.pop(key, None)
    environment['PYTHONNOUSERSITE'] = '1'
    environment['PIP_DISABLE_PIP_VERSION_CHECK'] = '1'

    def save():
        (out / 'matrix.json').write_text(json.dumps(report, indent=2) + '\n')

    def run(name, command, cwd, fail=True):
        started = time.monotonic()
        with (out / (name + '.log')).open('w') as log:
            result = subprocess.run([str(x) for x in command], cwd=cwd, env=environment,
                                    stdout=log, stderr=subprocess.STDOUT)
        report['executions'].append({'name': name, 'command': [str(x) for x in command],
                                     'cwd': str(cwd), 'returncode': result.returncode,
                                     'seconds': time.monotonic() - started, 'log': name + '.log'})
        save()
        print(name, result.returncode, flush=True)
        if fail and result.returncode:
            raise RuntimeError(f'{name} failed; see {out / (name + ".log")}')
        return result.returncode

    try:
        bundle = copy_test_bundle(source_root, out / 'project-tests')
        for name, python in args.environment:
            work = out / name
            work.mkdir()
            minimal = name.endswith('-minimal')
            # Existing editable or release installs would invalidate a clean-install claim.
            run(name + '_clean', [python, '-c', "import importlib.util,sys; assert sys.prefix != sys.base_prefix; assert importlib.util.find_spec('assemblytrace') is None"], work)
            install = [python, '-m', 'pip', 'install', '--upgrade']
            if name.endswith('-lower'):
                constraints = work / 'constraints.txt'
                constraints.write_text('\n'.join(LOWER) + '\n')
                install += ['-c', constraints]
            extras = '[test]' if minimal else '[bam,validation,test]'
            run(name + '_install', install + [artifacts['wheel']['path'] + extras], work)
            run(name + '_pip_check', [python, '-m', 'pip', 'check'], work)
            run(name + '_probe', [python, '-c', PROBE, work / 'environment.json', 'minimal' if minimal else 'extended'], work)
            facts = json.loads((work / 'environment.json').read_text())
            if name.endswith('-lower') and not facts['python'].startswith('3.10.'):
                raise ValueError('Lower dependency versions must be checked on actual Python 3.10')
            report['environments'][name] = facts
            run(name + '_smoke', [python, '-c', SMOKE, bundle, work / 'smoke'], work)
            run(name + '_tests', [python, '-m', 'pytest', '-q', '--junitxml=' + str(work / 'pytest.xml'), 'tests'], bundle)
        if args.sdist:
            # A separate environment and unpacked distributed tests establish the sdist contract.
            candidate = next((py for name, py in args.environment if name == 'py312'), args.environment[0][1])
            env = out / 'sdist-environment'
            run('sdist_venv', [candidate, '-m', 'venv', env], out)
            python = env / ('Scripts/python.exe' if os.name == 'nt' else 'bin/python')
            run('sdist_install', [python, '-m', 'pip', 'install', artifacts['sdist']['path'] + '[bam,validation,test]'], out)
            run('sdist_pip_check', [python, '-m', 'pip', 'check'], out)
            run('sdist_probe', [python, '-c', PROBE, out / 'sdist-environment.json', 'extended'], out)
            unpacked = out / 'distributed-source'
            unpacked.mkdir()
            safe_extract(args.sdist, unpacked)
            roots = [x for x in unpacked.iterdir() if x.is_dir()]
            if len(roots) != 1 or not (roots[0] / 'tests').is_dir():
                raise ValueError('sdist must contain one source root with distributed tests')
            run('sdist_distributed_tests', [python, '-m', 'pytest', '-q', '--junitxml=' + str(out / 'sdist-pytest.xml'), 'tests'], roots[0])
        for artifact in artifacts.values():
            if sha256(artifact['path']) != artifact['sha256']:
                raise ValueError('Artifact changed during validation: ' + artifact['path'])
        report['status'] = 'passed'
    except Exception as error:
        report['status'] = 'failed'
        report['error'] = str(error)
    for artifact in artifacts.values():
        artifact['final_sha256'] = sha256(artifact['path'])
        artifact['unchanged'] = artifact['final_sha256'] == artifact['sha256']
        if not artifact['unchanged']:
            report['status'] = 'failed'
            report['error'] = 'Artifact changed during validation: ' + artifact['path']
    report['finished_utc'] = datetime.now(timezone.utc).isoformat()
    save()
    return 0 if report['status'] == 'passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
