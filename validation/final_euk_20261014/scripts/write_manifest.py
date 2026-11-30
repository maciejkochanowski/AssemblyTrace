#!/usr/bin/env python3
"""Record the final validation inputs, outputs and source hashes."""
import datetime
import difflib
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform

ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parents[1]


def main():
    before = ROOT / 'results' / 'annotation_before.py'
    after = ROOT / 'results' / 'annotation_after.py'
    current = PROJECT / 'src' / 'assemblytrace' / 'annotation.py'
    after.write_bytes(current.read_bytes())
    (ROOT / 'results' / 'annotation_fix.diff').write_text(''.join(difflib.unified_diff(
        before.read_text().splitlines(keepends=True), after.read_text().splitlines(keepends=True),
        fromfile='annotation_before.py', tofile='src/assemblytrace/annotation.py')))
    files = sorted(p for p in ROOT.rglob('*') if p.is_file() and p.name != 'validation_manifest.json'
                   and '__pycache__' not in p.parts)
    files += [current, PROJECT / 'tests' / 'test_annotation_unmapped_cds_final.py']
    manifest = {
        'created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'python': platform.python_version(),
        'packages': {name: importlib.metadata.version(name) for name in ('assemblytrace', 'biopython', 'pytest')},
        'scope': 'full yeast annotation validation; no human usability study',
        'files': [{'path_from_project': str(p.relative_to(PROJECT)), 'bytes': p.stat().st_size,
                   'sha256': hashlib.sha256(p.read_bytes()).hexdigest()} for p in files],
    }
    (ROOT / 'validation_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(f"Recorded {len(files)} files and runtime versions")


if __name__ == '__main__':
    main()
