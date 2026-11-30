#!/usr/bin/env python3
"""Download census deposits, check their checksums and unpack archives (validation protocol, 4.9).

Each record goes to DIR/<id>/project/; zip and tar archives are unpacked beside themselves (into a folder
named after the archive) and kept; .bz2 files are decompressed. A record whose file fails its checksum is
marked and left out of the census.

usage: census_fetch.py --candidates census_candidates.json --out DIR --first 0 --last 39
"""
from __future__ import annotations

import argparse
import bz2
import hashlib
import json
import shutil
import tarfile
import urllib.request
import zipfile
from pathlib import Path


def fetch(url, dest, checksum):
    dest.parent.mkdir(parents=True, exist_ok=True)
    algo, _, want = (checksum or 'md5:').partition(':')
    h = hashlib.new(algo or 'md5')
    req = urllib.request.Request(url, headers={'User-Agent': 'assemblytrace-census'})
    with urllib.request.urlopen(req, timeout=600) as r, open(dest, 'wb') as fh:
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            h.update(b); fh.write(b)
    return not want or h.hexdigest() == want


def unpack(path):
    name = path.name
    target = path.parent / (name.split('.')[0] + '_unpacked')
    try:
        if name.lower().endswith('.zip'):
            with zipfile.ZipFile(path) as z:
                z.extractall(target)
        elif name.lower().endswith(('.tar', '.tar.gz', '.tgz')):
            with tarfile.open(path) as t:
                t.extractall(target, filter='data')
        elif name.lower().endswith('.bz2'):
            with bz2.open(path) as src, open(path.with_suffix(''), 'wb') as dst:
                shutil.copyfileobj(src, dst)
        else:
            return None
    except Exception as e:                               # an archive that does not open is reported, not fatal
        return f'unpack failed: {e}'
    return 'unpacked'


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--candidates', required=True); p.add_argument('--out', required=True)
    p.add_argument('--first', type=int, default=0); p.add_argument('--last', type=int, default=10 ** 9)
    a = p.parse_args(argv)
    cands = json.loads(Path(a.candidates).read_text())['candidates'][a.first:a.last + 1]
    for c in cands:
        d = Path(a.out) / str(c['id'])
        if (d / 'fetched.json').exists():
            continue
        status = {'id': c['id'], 'files': []}
        for f in c['files']:
            dest = d / 'project' / f['key']
            try:
                ok = fetch(f['url'], dest, f.get('checksum'))
            except Exception as e:
                status['files'].append({'key': f['key'], 'error': str(e)}); continue
            u = unpack(dest) if ok else None
            status['files'].append({'key': f['key'], 'checksum_ok': ok, 'unpack': u})
        status['complete'] = all(x.get('checksum_ok') for x in status['files'])
        (d / 'fetched.json').write_text(json.dumps(status) + '\n')
        print(c['id'], 'complete' if status['complete'] else 'INCOMPLETE', flush=True)


if __name__ == '__main__':
    main()
