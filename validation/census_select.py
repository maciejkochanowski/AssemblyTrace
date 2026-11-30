#!/usr/bin/env python3
"""Public genome deposits for the census (validation protocol, 4.9): selection by fixed queries.

Zenodo is searched with fixed queries on one date; a record is a candidate when it is public, holds at least
one nucleotide FASTA and at least one file made from an assembly (GFF/GTF, VCF/BCF, BAM/CRAM, protein FASTA,
AGP, BED, PAF; plain or compressed, or inside a zip/tar archive whose name suggests it), and all its files
together are at most --max-gb. The raw API responses are kept with the list, so the selection can be redone.

usage: census_select.py --out DIR [--max-gb 5]
"""
from __future__ import annotations

import argparse
import json
import re
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

QUERIES = ['genome assembly gff', 'genome assembly annotation', 'genome assembly vcf', 'genome assembly bam',
           'genome assembly proteins', 'polished genome assembly', 'draft genome assembly', 'chromosome-level genome assembly']
FASTA = re.compile(r'\.(fa|fasta|fna|fas|fsa|scaffolds?\.fa|contigs?\.fa)(\.gz|\.bz2)?$', re.I)
PROTEIN = re.compile(r'(prot|pep|aa|faa)[^/]*\.(fa|fasta|faa|pep)(\.gz)?$|\.(faa|pep)(\.gz)?$', re.I)
BOUND = re.compile(r'\.(gff3?|gtf|vcf|bcf|bam|cram|agp|bed|paf)(\.gz|\.bz2)?$', re.I)
ARCHIVE = re.compile(r'\.(zip|tar|tar\.gz|tgz)$', re.I)


def get(q, page):
    url = 'https://zenodo.org/api/records?' + urllib.parse.urlencode({'q': q, 'size': 25, 'page': page})
    req = urllib.request.Request(url, headers={'User-Agent': 'assemblytrace-census'})
    return json.load(urllib.request.urlopen(req, timeout=120))


def classify(files):
    fa = [f for f in files if FASTA.search(f['key']) and not PROTEIN.search(f['key'])]
    bound = [f for f in files if BOUND.search(f['key']) or PROTEIN.search(f['key'])]
    arch = [f for f in files if ARCHIVE.search(f['key'])]
    return fa, bound, arch


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--out', required=True); p.add_argument('--max-gb', type=float, default=5.0)
    a = p.parse_args(argv)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    raw, seen, cands = [], set(), []
    for q in QUERIES:
        for page in range(1, 41):
            try:
                d = get(q, page)
            except Exception as e:
                raw.append({'query': q, 'page': page, 'error': str(e)}); break
            hits = d['hits']['hits']
            raw.append({'query': q, 'page': page, 'total': d['hits']['total'], 'ids': [h['id'] for h in hits]})
            if not hits:
                break
            for h in hits:
                if h['id'] in seen:
                    continue
                seen.add(h['id'])
                files = [{'key': f['key'], 'size': f['size'], 'checksum': f.get('checksum'),
                          'url': f['links'].get('self')} for f in h.get('files', [])]
                if h.get('metadata', {}).get('access_right', 'open') != 'open' or not files:
                    continue
                fa, bound, arch = classify(files)
                total = sum(f['size'] for f in files)
                if (fa or arch) and (bound or arch) and (fa or bound) and total <= a.max_gb * 1e9:
                    cands.append({'id': h['id'], 'doi': h.get('doi'), 'title': h['metadata'].get('title'),
                                  'total_bytes': total, 'n_fasta': len(fa), 'n_bound': len(bound), 'n_archive': len(arch),
                                  'files': files})
            time.sleep(1.0)
    cands.sort(key=lambda c: c['total_bytes'])
    stamp = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    (out / 'census_raw.json').write_text(json.dumps({'date': stamp, 'queries': QUERIES, 'responses': raw}) + '\n')
    (out / 'census_candidates.json').write_text(json.dumps({'date': stamp, 'max_gb': a.max_gb, 'records_seen': len(seen),
                                                            'candidates': cands}, indent=1) + '\n')
    print(stamp, 'records seen', len(seen), 'candidates', len(cands), 'GB', round(sum(c['total_bytes'] for c in cands) / 1e9, 1))


if __name__ == '__main__':
    main()
