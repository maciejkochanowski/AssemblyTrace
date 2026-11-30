"""Run the exact README quick start from a safely extracted sdist against an installed wheel.

Usage: python validation/check_sdist_readme.py --sdist dist/package.tar.gz \
    --wheel dist/package.whl --python /path/to/clean/venv/bin/python --out /new/directory
The selected interpreter must already have the supplied wheel installed. No source
or extra fixture is copied into the extracted archive before running its README.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import traceback
import zipfile

try:
    from .check_environment_matrix import safe_extract
    from .run_release_acceptance import dump, environment_probe, sha256, verify_installed, verify_wheel
except ImportError:
    from check_environment_matrix import safe_extract
    from run_release_acceptance import dump, environment_probe, sha256, verify_installed, verify_wheel


def quick_start(readme):
    blocks = re.findall(r'```bash\r?\n(.*?)\r?\n```', readme, flags=re.S)
    matches = [block for block in blocks if 'assemblytrace_demo=' in block]
    if len(matches) != 1:
        raise ValueError('README must contain exactly one assemblytrace_demo bash block')
    return matches[0]


def check_source_versions(root, expected):
    """Check every source-distribution version declaration, including citation."""
    patterns = {
        'CITATION.cff': r"(?m)^version:\s*['\"]?([^'\"\s]+)",
        'pyproject.toml': r'(?m)^version\s*=\s*[\"\']([^\"\']+)',
        'PKG-INFO': r'(?m)^Version: (.+)$',
        'src/assemblytrace/__init__.py': r'(?m)^__version__\s*=\s*[\"\']([^\"\']+)',
    }
    checks = []
    for name, pattern in patterns.items():
        values = re.findall(pattern, (Path(root)/name).read_text())
        checks.append({'file': name, 'expected': expected, 'observed': values,
                       'status': 'PASS' if values == [expected] else 'FAIL'})
    return checks


def check_outputs(root):
    checks = []
    def read(name):
        return json.loads((root / name).read_text())
    def equal(name, actual, expected):
        checks.append({'check': name, 'expected': expected, 'observed': actual,
                       'status': 'PASS' if actual == expected else 'FAIL'})
    identity = read('identity.json')
    equal('identity.sequence_equivalent', identity['sequence_equivalent'], False)
    annotation = read('annotation.json')
    equal('annotation.errors', annotation['errors'], 0)
    equal('annotation.matched_protein', annotation['proteins']['matched'], 1)
    for name in ('changes.json', 'paf_changes.json'):
        result = read(name)
        equal(name + '.events', len(result['variants']), 1)
        variant = result['variants'][0]
        equal(name + '.variant', {k: variant[k] for k in ('contig', 'type', 'ref_pos', 'ref', 'alt')},
              dict(contig='ctgA', type='SNV', ref_pos=5, ref='A', alt='G'))
        equal(name + '.CDS_overlap', variant['overlapping_CDS'], 1)
    equal('paf.validation', read('paf_changes.json')['sequence_validation'], 'both_fastas')
    normalized = read('normalized.json')['variants'][0]
    equal('normalized.original_anchor', normalized['original_ref_pos'], 6)
    equal('normalized.left_anchor', normalized['ref_pos'], 2)
    evidence = read('evidence.json')['evidence']['illumina'][0]
    equal('evidence.counts', {k: evidence[k] for k in ('alt_reads', 'ref_reads', 'other_reads')},
          dict(alt_reads=2, ref_reads=1, other_reads=0))
    equal('evidence.authentication', evidence['status'], 'observed_reference_not_authenticated')
    resolved = read('resolved.json')
    equal('resolved.assembly', resolved['assembly']['status'], 'hash_verified')
    equal('resolved.artifact', resolved['artifacts'][0]['status'], 'hash_verified')
    for name in ('snapshot.json', 'run.json'):
        equal(name + '.binding', read(name)['input_binding'], 'not_verified')
    equal('capture.method', read('run.json')['method'], 'captured_execution')
    audit = read('audit/audit.json')
    equal('audit.local_consistency', audit['local_consistency_status'], 'pass')
    equal('audit.overall', audit['status'], 'review')
    equal('audit.quast_coverage', audit['components']['quast']['manifest_coverage']['status'], 'hash_verified')
    equal('audit.busco_coverage', audit['components']['busco']['manifest_coverage']['status'], 'not_listed')
    for name in ('issues.tsv', 'report.html'):
        text = (root / 'audit' / name).read_text()
        equal(name + '.run_id', audit['run_id'] in text, True)
        equal(name + '.created_utc', audit['created_utc'] in text, True)
    return checks


def run(sdist, wheel, python, out):
    out = Path(out).absolute()
    out.mkdir(parents=True, exist_ok=False)
    source = out / 'source'
    source.mkdir()
    report = {'status': 'FAIL', 'started_utc': datetime.now(timezone.utc).isoformat(), 'checks': []}
    inputs_before, code_before = {}, {}
    try:
        wheel, sdist = Path(wheel).resolve(), Path(sdist).resolve()
        with zipfile.ZipFile(wheel) as archive:
            metadata = [name for name in archive.namelist() if name.endswith('.dist-info/METADATA')]
            if len(metadata) != 1:
                raise ValueError('Wheel must have exactly one METADATA file')
            versions = re.findall(r'^Version: (.+)$', archive.read(metadata[0]).decode(), flags=re.M)
        if len(versions) != 1:
            raise ValueError('Wheel must declare one version')
        info = verify_wheel({'wheel': str(wheel), 'sha256': sha256(wheel), 'version': versions[0]}, wheel.parent)
        environment, _ = environment_probe(str(python), out)
        verify_installed(info, environment)
        report.update(wheel=info, sdist={'path': str(sdist), 'sha256': sha256(sdist)}, environment=environment)
        safe_extract(sdist, source)
        roots = [p.parent for p in source.glob('*/README.md')]
        if len(roots) != 1:
            raise ValueError('sdist must contain one top-level README')
        root = roots[0]
        report['extracted_source'] = str(root)
        report['metadata_checks'] = check_source_versions(root, info['version'])
        if any(c['status'] != 'PASS' for c in report['metadata_checks']):
            raise ValueError(f"Source, citation and installed/wheel versions must all be {info['version']}")
        inputs_before = {str(p): sha256(p) for p in (root / 'examples').rglob('*') if p.is_file()}
        code_before = {str(p): sha256(p) for p in Path(environment['package_root']).rglob('*.py')}
        block = quick_start((root / 'README.md').read_text())
        report['documented_cli_commands'] = len(re.findall(r'^assemblytrace\s', block, flags=re.M))
        script = out / 'readme_quick_start.sh'
        script.write_text('set -euo pipefail\n' + block + '\n'
                          + "printf '%s\\n' \"$assemblytrace_demo\" > " + shlex.quote(str(out / 'demo_path.txt')) + '\n')
        env = os.environ.copy()
        for key in ('PYTHONPATH', 'PYTHONHOME', 'BASH_ENV', 'ENV'):
            env.pop(key, None)
        env['PYTHONNOUSERSITE'] = '1'
        env['PATH'] = str(Path(python).absolute().parent) + os.pathsep + env.get('PATH', '')
        (out / 'tmp').mkdir()
        env['TMPDIR'] = str(out / 'tmp')
        argv = ['bash', '--noprofile', '--norc', str(script)]
        result = subprocess.run(argv, cwd=root, env=env, text=True, capture_output=True)
        (out / 'readme.stdout.log').write_text(result.stdout)
        (out / 'readme.stderr.log').write_text(result.stderr)
        report['execution'] = {'argv': argv, 'cwd': str(root), 'exit_code': result.returncode,
                               'python_bin_directory': str(Path(python).absolute().parent)}
        if result.returncode:
            raise RuntimeError(f'Unmodified README quick start exited {result.returncode}; see readme.stderr.log')
        demo = Path((out / 'demo_path.txt').read_text().strip())
        report['demo_outputs'] = str(demo)
        report['checks'] = check_outputs(demo)
        report['status'] = 'PASS' if all(c['status'] == 'PASS' for c in report['checks']) else 'FAIL'
    except Exception as error:
        report['error'] = type(error).__name__ + ': ' + str(error)
        (out / 'failure.log').write_text(traceback.format_exc())
    finally:
        if inputs_before:
            unchanged = all(Path(p).is_file() and sha256(Path(p)) == value for p, value in inputs_before.items())
            report['inputs_unchanged'] = unchanged
            if not unchanged:
                report['status'] = 'FAIL'
        if code_before:
            unchanged = all(Path(p).is_file() and sha256(Path(p)) == value for p, value in code_before.items())
            report['installed_code_unchanged'] = unchanged
            if not unchanged:
                report['status'] = 'FAIL'
        report['finished_utc'] = datetime.now(timezone.utc).isoformat()
        dump(out / 'readme_acceptance.json', report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sdist', type=Path, required=True)
    parser.add_argument('--wheel', type=Path, required=True)
    parser.add_argument('--python', default=sys.executable)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = run(args.sdist, args.wheel, args.python, args.out)
    print(json.dumps({'status': result['status'], 'out': str(args.out), 'checks': len(result['checks'])}))
    return 0 if result['status'] == 'PASS' else 1


if __name__ == '__main__':
    raise SystemExit(main())
