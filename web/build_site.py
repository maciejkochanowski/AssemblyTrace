"""Assemble the static site for GitHub Pages: the page in web/, the AssemblyTrace wheel and examples/.

    python -m build --wheel --outdir dist
    python web/build_site.py --wheel dist/assemblytrace-*.whl --out _site

The page reads wheel.json to find the wheel, so it works for any version, and
examples/index.json to find the example files (a static host lists no folders).
"""
import argparse
import glob
import hashlib
import json
import shutil
import sys
import zipfile
from pathlib import Path

WEB = Path(__file__).resolve().parent
ROOT = WEB.parent
PAGE_FILES = ('index.html', 'style.css', 'app.js', 'worker.js', 'engine.js', 'runner.py', 'favicon.svg')


def wheel_version(wheel: Path) -> str:
    with zipfile.ZipFile(wheel) as z:
        meta = next(n for n in z.namelist() if n.endswith('.dist-info/METADATA'))
        for line in z.read(meta).decode('utf-8').splitlines():
            if line.startswith('Version:'):
                return line.split(':', 1)[1].strip()
    raise ValueError(f'{wheel}: no Version in METADATA')


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--wheel', required=True, help='the built assemblytrace wheel (a glob is accepted)')
    p.add_argument('--out', required=True, help='site directory to (re)create')
    p.add_argument('--examples', default=str(ROOT / 'examples'), help='example project to bundle')
    args = p.parse_args(argv)

    wheels = sorted(glob.glob(args.wheel)) or [args.wheel]
    if len(wheels) != 1 or not Path(wheels[0]).is_file() or not wheels[0].endswith('-py3-none-any.whl'):
        p.error(f'expected exactly one pure-Python wheel, got {wheels}')
    wheel = Path(wheels[0])

    out = Path(args.out)
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    for name in PAGE_FILES:
        shutil.copy2(WEB / name, out / name)
    shutil.copy2(wheel, out / wheel.name)
    data = wheel.read_bytes()
    manifest = {'wheel': wheel.name, 'version': wheel_version(wheel),
                'sha256': hashlib.sha256(data).hexdigest(), 'bytes': len(data)}
    (out / 'wheel.json').write_text(json.dumps(manifest, indent=1) + '\n', encoding='utf-8')

    examples = sorted(f for f in Path(args.examples).iterdir() if f.is_file() and not f.name.startswith('.'))
    (out / 'examples').mkdir()
    for f in examples:
        shutil.copy2(f, out / 'examples' / f.name)
    (out / 'examples' / 'index.json').write_text(
        json.dumps({'files': [f.name for f in examples]}, indent=1) + '\n', encoding='utf-8')
    (out / '.nojekyll').write_text('', encoding='utf-8')     # serve files as they are
    print(f'site in {out}: AssemblyTrace {manifest["version"]} ({wheel.name}), {len(examples)} example files')
    return 0


if __name__ == '__main__':
    sys.exit(main())
