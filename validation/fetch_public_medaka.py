"""Fetch optional external ONT fixtures from their original licensor.

The files are intentionally not redistributed in AssemblyTrace's MIT release:
Medaka is distributed under Oxford Nanopore Technologies Public License 1.0.
Review upstream terms before use. Fetching does not confer a new licence.
"""
import argparse
import hashlib
from pathlib import Path
from urllib.request import urlopen

FILES={
    'ont_real_medaka.fastq.gz':(
        'medaka/test/data/bc_model_scrape_minknow.fastq.gz',
        '95329ece8b5d6d0ec69d971801ee68eed74aced3'),
    'medaka_to_ref.bam':(
        'medaka/test/data/tandem/truth/decompose/medaka_to_ref.bam',
        '60b62057cf55d0ce7403d6241984c8143466cb74'),
}
BASE='https://raw.githubusercontent.com/nanoporetech/medaka/master/'


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out-dir',type=Path,default=Path('validation/external'))
    args=p.parse_args();args.out_dir.mkdir(parents=True,exist_ok=True)
    for name,(upstream,expected_git_sha) in FILES.items():
        dest=args.out_dir/name
        if not dest.exists():
            with urlopen(BASE+upstream,timeout=60) as response, dest.open('wb') as out:
                while chunk:=response.read(1024*1024):out.write(chunk)
        b=dest.read_bytes()
        git=hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
        if git!=expected_git_sha:
            dest.unlink(missing_ok=True)
            raise RuntimeError(f'Git blob hash mismatch for {name}: {git}')
        print(f'{name}\t{len(b)} bytes\tsha256:{hashlib.sha256(b).hexdigest()}\tgit:{git}')

if __name__=='__main__':main()
