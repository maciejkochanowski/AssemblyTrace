#!/usr/bin/env python3
"""Fetch unmodified NCBI R64 files and verify published compressed-file MD5s."""
import concurrent.futures
import datetime
import hashlib
import json
from pathlib import Path
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / 'raw'
BASE = 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/'
PREFIX = 'GCF_000146045.2_R64'
NAMES = [PREFIX + suffix for suffix in (
    '_genomic.fna.gz', '_genomic.gff.gz', '_protein.faa.gz',
    '_assembly_report.txt', '_assembly_stats.txt')]


def fetch(name):
    url = BASE + name
    with urllib.request.urlopen(url, timeout=120) as response:
        content = response.read()
        metadata = {
            'filename': name, 'url': url,
            'retrieved_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
            'last_modified': response.headers.get('Last-Modified'),
            'bytes': len(content),
            'md5': hashlib.md5(content).hexdigest(),
            'sha256': hashlib.sha256(content).hexdigest(),
        }
    (RAW / name).write_bytes(content)
    return metadata


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    checksum_metadata = fetch('md5checksums.txt')
    checksums = {}
    for line in (RAW / 'md5checksums.txt').read_text().splitlines():
        checksum, filename = line.split(maxsplit=1)
        checksums[filename.removeprefix('./')] = checksum
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        downloaded = list(pool.map(fetch, NAMES))
    for item in downloaded:
        item['published_md5'] = checksums[item['filename']]
        item['published_md5_matches'] = item['md5'] == item['published_md5']
        if not item['published_md5_matches']:
            raise ValueError(f"NCBI MD5 mismatch: {item['filename']}")
    manifest = {'assembly': 'GCF_000146045.2', 'organism': 'Saccharomyces cerevisiae S288C',
                'assembly_name': 'R64', 'source_directory': BASE,
                'files': [checksum_metadata] + downloaded}
    (ROOT / 'download_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(json.dumps(manifest, indent=2))


if __name__ == '__main__':
    main()
