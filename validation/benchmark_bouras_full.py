"""Whole-genome benchmark against curated published ONT assembly differences.

Downloads real complete assemblies from the pinned Bouras et al. (2024)
repository, discovers all changes WITHOUT reading the author .errors files,
then compares against the authors' curated differences. The discovery algorithm
is independent of AssemblyTrace's PAF parser. The output PAF is subsequently
parsed by AssemblyTrace as a second, conditional evaluation.

IMPORTANT: these are ONT-only versus curated genomes, not a measured single
polishing round; the curated genome is also the reference, not a third
orthogonal truth source. This is a research validation, not a clinical caller.
"""
from __future__ import annotations
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
from Bio import SeqIO
from Bio.Align import PairwiseAligner

COMMIT = '08dab620bffa104d1e3f827f6d4e8461766ad908'
REPO = 'https://raw.githubusercontent.com/gbouras13/depth_vs_polishing_analysis/' + COMMIT
SAMPLES = (
    'ATCC_10708_Salmonella_enterica', 'ATCC_14035_Vibrio_cholerae',
    'ATCC_17802_Vibrio_parahaemolyticus', 'ATCC_19119_Listeria_ivanovii',
    'ATCC_25922_Escherichia_coli', 'ATCC_33560_Campylobacter_jejuni',
    'ATCC_35221_Campylobacter_lari', 'ATCC_35897_Listeria_welshimeri',
    'ATCC_BAA-679_Listeria_monocytogenes',
)


# SHA256 of author files retrieved from COMMIT; the zero-event ninth pair has no file.
TRUTH_SHA256 = {'ATCC_10708_Salmonella_enterica': 'eaa4b448fcd386a79767a6fdb8f566d987723d06ee10e56987949a71994d16b5', 'ATCC_14035_Vibrio_cholerae': 'e5b6f70b3ccbacc60de45f79db855d8c1204205db6682f592d3de26666610f12', 'ATCC_17802_Vibrio_parahaemolyticus': 'a48ef7c9667c078d242a48692739c0c4297ff96737b9943b7155c17486c1c2da', 'ATCC_19119_Listeria_ivanovii': 'fecde6fba1b6968eb35202042918453489c2f560753235e2ae6095286a68c6ae', 'ATCC_25922_Escherichia_coli': '72fe06f439fc1fd44cae52757335152f39d7e1079265ce717caa5eb56798300e', 'ATCC_33560_Campylobacter_jejuni': '0fe85ab126a13ed6e6767757405e0c2d31b0fd481f4c926869f855386a7dec57', 'ATCC_35221_Campylobacter_lari': '56ff871b3fabc798e3875c76f706444922c6f08a065ebab33500728315fbd5f0', 'ATCC_35897_Listeria_welshimeri': '173cb12b540d4ca9ac0584a5851a6916f00a89189f237e5ae24d0f6fe283115e'}


def fetch(url: str, path: Path):
    if not path.exists():
        import requests
        resp = requests.get(url, timeout=90)
        resp.raise_for_status()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(resp.content)
    return path


def fasta(path):
    with gzip.open(path, 'rt') as f:
        result = {r.id: str(r.seq).upper() for r in SeqIO.parse(f, 'fasta')}
    if not result:
        raise ValueError(f'No FASTA sequences in {path}')
    return result


def align_small(old, new, i0, j0, aligner):
    if not old and not new:
        return []
    if not old:
        return [dict(type='INS', old_pos0=i0, new_pos0=j0, ref='', alt=new)]
    if not new:
        return [dict(type='DEL', old_pos0=i0, new_pos0=j0, ref=old, alt='')]
    a = aligner.align(old, new)[0]
    x, y = a.coordinates
    events = []
    for k in range(len(x) - 1):
        x0, x1, y0, y1 = map(int, (x[k], x[k + 1], y[k], y[k + 1]))
        if x1 > x0 and y1 > y0:
            for offset, (u, v) in enumerate(zip(old[x0:x1], new[y0:y1])):
                if u != v:
                    events.append(dict(type='SNV', old_pos0=i0 + x0 + offset,
                                       new_pos0=j0 + y0 + offset, ref=u, alt=v))
        elif x1 > x0:
            events.append(dict(type='DEL', old_pos0=i0 + x0,
                               new_pos0=j0 + y0, ref=old[x0:x1], alt=''))
        elif y1 > y0:
            events.append(dict(type='INS', old_pos0=i0 + x0,
                               new_pos0=j0 + y0, ref='', alt=new[y0:y1]))
    return events


def discover(old, new, aligner, anchor=32, maxlook=200):
    """Conservative linear scan, bounded search for next exact anchor.

    No match within maxlook -> fail closed (no huge DP or invented variants).
    This is designed for collinear, near-identical polished assemblies only.
    """
    i = j = 0
    n, m = len(old), len(new)
    events = []
    while i < n and j < m:
        if old[i] == new[j]:
            i += 1
            j += 1
            continue
        candidates = []
        for da in range(min(maxlook, n - i)):
            word = old[i + da:i + da + anchor]
            if len(word) < anchor:
                break
            p = new.find(word, j, min(m, j + maxlook + anchor))
            if p >= 0:
                db = p - j
                if db <= maxlook:
                    candidates.append((da + db, abs(da - db), da, db))
        if candidates:
            _, _, da, db = min(candidates)
            if da == db == 0:
                raise AssertionError('Unexpected zero-length mismatch')
        else:
            da, db = n - i, m - j
            if max(da, db) > maxlook:
                raise ValueError(f'No reliable anchor at positions {i},{j}; unresolved structural region')
        events.extend(align_small(old[i:i + da], new[j:j + db], i, j, aligner))
        i += da
        j += db
    if i < n or j < m:
        events.extend(align_small(old[i:], new[j:], i, j, aligner))
    return events


def author_truth(text, sample):
    rows = []
    for line in text.splitlines():
        match = re.match(r'^\s*(\S+)\s+(\d+)-(\d+):\s+([ACGTN-]+)\s*$', line)
        if match:
            rows.append((match[1], int(match[2]), match[4]))
    if len(rows) % 2:
        raise ValueError(f'Unpaired author-aligned error windows in {sample}')
    truth = []
    for i in range(0, len(rows), 2):
        contig, start, old = rows[i]
        contig2, _, new = rows[i + 1]
        if contig != contig2 or len(old) != len(new):
            raise ValueError(f'Inconsistent author-aligned windows in {sample}')
        j = 0
        pos = start - 1
        while j < len(old):
            x, y = old[j], new[j]
            if x == y:
                if x != '-':
                    pos += 1
                j += 1
            elif x != '-' and y != '-':
                truth.append(dict(sample=sample, contig=contig, type='SNV',
                                  old_pos0=pos, ref=x, alt=y))
                pos += 1
                j += 1
            else:
                k = j
                if x == '-':
                    while k < len(old) and old[k] == '-' and new[k] != '-':
                        k += 1
                    truth.append(dict(sample=sample, contig=contig, type='INS',
                                      old_pos0=pos, ref='', alt=new[j:k]))
                else:
                    while k < len(old) and new[k] == '-' and old[k] != '-':
                        k += 1
                    truth.append(dict(sample=sample, contig=contig, type='DEL',
                                      old_pos0=pos, ref=old[j:k], alt=''))
                    pos += k - j
                j = k
    return truth


def paf_line(name, old, new, events):
    i = j = 0
    tokens = []
    for event in sorted(events, key=lambda x: (x['old_pos0'], x['new_pos0'])):
        a, b = event['old_pos0'], event['new_pos0']
        if a < i or b < j or old[i:a] != new[j:b]:
            raise ValueError(f'Event chain fails to reconstruct {name} at {a}:{b}')
        if a > i:
            tokens.append(':' + str(a - i))
        if event['type'] == 'SNV':
            if old[a:a + 1] != event['ref'] or new[b:b + 1] != event['alt']:
                raise ValueError('SNV allele mismatch')
            tokens.append('*' + event['ref'].lower() + event['alt'].lower())
            i, j = a + 1, b + 1
        elif event['type'] == 'INS':
            if new[b:b + len(event['alt'])] != event['alt']:
                raise ValueError('INS allele mismatch')
            tokens.append('+' + event['alt'].lower())
            i, j = a, b + len(event['alt'])
        else:
            if old[a:a + len(event['ref'])] != event['ref']:
                raise ValueError('DEL allele mismatch')
            tokens.append('-' + event['ref'].lower())
            i, j = a + len(event['ref']), b
    if old[i:] != new[j:]:
        raise ValueError(f'Unaccounted differences after last event in {name}')
    if i < len(old):
        tokens.append(':' + str(len(old) - i))
    cs = ''.join(tokens)
    nmatch = sum(int(t[1:]) for t in tokens if t.startswith(':'))
    blocklen = nmatch + sum(1 for t in tokens if t.startswith('*')) + sum(len(t) - 1 for t in tokens if t[0] in '+-')
    return '\t'.join(map(str, [name, len(new), 0, len(new), '+', name,
                               len(old), 0, len(old), nmatch, blocklen, 60, 'cs:Z:' + cs]))


def run(data_dir, out, expected_manifest=None, download=False):
    args = argparse.Namespace(data_dir=Path(data_dir), out=Path(out))
    expected_manifest = Path(expected_manifest) if expected_manifest else Path(__file__).parent / "results_v050" / "whole_genome_bouras_summary.json"
    return _run(args, expected_manifest, download)


def _run(args, expected_manifest, download):
    args.data_dir.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)
    aligner = PairwiseAligner(mode='global', match_score=2, mismatch_score=-3,
                              open_gap_score=-5, extend_gap_score=-1)
    expected_manifest = json.loads(expected_manifest.read_text())
    expected_hashes = {x['sample']: x for x in expected_manifest['genomes']}
    all_truth = []
    all_observed = []
    paf = []
    summary = []
    before = []
    after = []
    unchanged_paf = []
    input_hashes = []
    for sample in SAMPLES:
        files = {}
        for folder in ('ont_assemblies', 'reference_assemblies'):
            path = args.data_dir / f'{folder}_{sample}.fasta.gz'
            files[folder] = fetch(f'{REPO}/{folder}/{sample}.fasta.gz', path) if download else path
        expected = expected_hashes[sample]
        for folder, key in [('ont_assemblies', 'sha256_ont_gzip'), ('reference_assemblies', 'sha256_curated_gzip')]:
            actual_sha = hashlib.sha256(files[folder].read_bytes()).hexdigest()
            input_hashes.append({'path':str(files[folder].resolve()),'sha256':actual_sha,'source':f'{REPO}/{folder}/{sample}.fasta.gz'})
            if actual_sha != expected[key]:
                raise ValueError(f'Source checksum mismatch: {sample} {folder}: {actual_sha}')
        old, new = fasta(files['ont_assemblies']), fasta(files['reference_assemblies'])
        if set(old) != set(new):
            raise ValueError(f'Different contig sets in {sample}: not suitable for collinear comparison')
        observed = []
        for contig in old:
            events = discover(old[contig], new[contig], aligner)
            for event in events:
                event.update(sample=sample, contig=contig)
            observed.extend(events)
            name = f'{sample}__{contig}'
            paf.append(paf_line(name, old[contig], new[contig], events))
            unchanged_paf.append(paf_line(name, old[contig], old[contig], []))
            before.append(f'>{name}\n{old[contig]}\n')
            after.append(f'>{name}\n{new[contig]}\n')
        err_path = args.data_dir / f'{sample}.errors'
        url = f'{REPO}/ont_assemblies/{sample}.errors'
        try:
            if download:
                fetch(url, err_path)
            if not err_path.exists() and expected['events'] == 0:
                truth = []
            else:
                truth_digest = hashlib.sha256(err_path.read_bytes()).hexdigest()
                if truth_digest != TRUTH_SHA256.get(sample):
                    raise ValueError(f'Author source checksum mismatch: {sample}: {truth_digest}')
                truth = author_truth(err_path.read_text(), sample)
                input_hashes.append({'path':str(err_path.resolve()),'sha256':hashlib.sha256(err_path.read_bytes()).hexdigest(),'source':url})
        except requests.HTTPError as exc:
            if exc.response is not None and exc.response.status_code == 404:
                truth = []  # Zero-error genome has no .errors file.
            else:
                raise
        all_observed.extend(observed)
        all_truth.extend(truth)
        summary.append({'sample': sample, 'contigs': len(old),
                        'bases': sum(map(len, old.values())), 'events': len(observed),
                        'changed_bases': sum(max(len(e['ref']), len(e['alt'])) for e in observed),
                        'types': dict(Counter(e['type'] for e in observed)),
                        'sha256_ont_gzip': hashlib.sha256(files['ont_assemblies'].read_bytes()).hexdigest(),
                        'sha256_curated_gzip': hashlib.sha256(files['reference_assemblies'].read_bytes()).hexdigest()})
    remaining = list(all_truth)
    fp = []
    matched = []
    for event in all_observed:
        candidates = [t for t in remaining if all(t[key] == event[key]
                      for key in ('sample', 'contig', 'type', 'ref', 'alt'))
                      and abs(t['old_pos0'] - event['old_pos0']) <= 50]
        if candidates:
            t = min(candidates, key=lambda z: abs(z['old_pos0'] - event['old_pos0']))
            matched.append({'sample': event['sample'], 'type': event['type'],
                            'position_delta': event['old_pos0'] - t['old_pos0']})
            remaining.remove(t)
        else:
            fp.append(event)
    result = {'study': 'Bouras et al. 2024, doi:10.1099/mgen.0.001254',
              'commit': COMMIT, 'genomes': len(SAMPLES),
              'contigs': sum(x['contigs'] for x in summary),
              'ont_bases': sum(x['bases'] for x in summary),
              'truth_events': len(all_truth), 'detected_events': len(all_observed),
              'tp': len(matched), 'fn': len(remaining), 'fp': len(fp),
              'changed_bases': sum(x['changed_bases'] for x in summary),
              'max_abs_position_delta': max((abs(x['position_delta']) for x in matched), default=None),
              'by_type': dict(Counter(x['type'] for x in matched)),
              'samples': summary, 'unmatched': remaining, 'extra': fp,
              'input_hashes': input_hashes, 'reconstructed_contigs': len(paf),
              'independent_events': all_observed,
              'scope': 'Complete ONT-only versus curated genome comparison; NOT a single-polisher or read-supported sensitivity estimate.'}
    (args.out / 'whole_genome_bouras_recomputed.json').write_text(json.dumps(result, indent=2) + '\n')
    (args.out / 'whole_genome_alignment.paf').write_text('\n'.join(paf) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k not in ('samples', 'unmatched', 'extra')}, indent=2))
    (args.out / 'whole_genome_before.fa').write_text(''.join(before))
    (args.out / 'whole_genome_after.fa').write_text(''.join(after))
    (args.out / 'whole_genome_no_change.paf').write_text('\n'.join(unchanged_paf)+'\n')
    if remaining or fp or len(matched) != 32 or result['changed_bases'] != 37 or result['contigs'] != 16 or result['max_abs_position_delta'] != 0:
        raise ValueError('Independent published truth comparison FAILED')
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data-dir', type=Path, default=Path('validation/external_bouras'))
    ap.add_argument('--out', type=Path, default=Path('validation/results_v050'))
    ap.add_argument('--expected-manifest', type=Path)
    ap.add_argument('--download', action='store_true', help='Retrieve missing files from the pinned dataset commit')
    args = ap.parse_args()
    run(args.data_dir, args.out, args.expected_manifest, args.download)


if __name__ == '__main__':
    main()
