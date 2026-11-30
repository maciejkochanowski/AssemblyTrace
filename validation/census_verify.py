#!/usr/bin/env python3
"""Independent check of every file the census scan flagged (validation protocol, 4.9).

Nothing here uses AssemblyTrace. Each flagged file is tested against every assembly FASTA of its deposit
with standard tools, and the flag is

  confirmed      every candidate was checked and the file fits none by the check below;
  not_confirmed  it fits one of them;
  unverifiable   no candidate fits and at least one candidate remains unknown, or no check applies.

GFF/GTF: every sequence name must be in the FASTA and every feature end within its length; where they are,
  gffread translates the models on that FASTA and the file fits when fewer than 5% of its proteins carry an
  in-frame stop (gffread keeps stops split by an intron, which some predictors write, so the bar is generous).
BED: as GFF for names and ends. AGP: the components in a FASTA with every component end within its length, or
  the objects in a FASTA with the lengths the AGP builds.
A file whose sequence names are in no FASTA of the deposit is further marked with the reason: public
  accessions (an annotation of a published reference, external_reference) or other names
  (sequences_not_deposited: the deposit lacks the assembly the file describes, or renamed it).
Protein FASTA: the deposit's GFF files are translated by gffread on each FASTA. At least ten identifiers
  must overlap and at least 90% of ALL query proteins must match (stop marks removed). A candidate fails
  only when known mismatches exceed 10% of the whole query; insufficient identifier coverage is unknown.
  Candidate outcomes are combined as an existential tri-state check: any fit, otherwise any unknown,
  otherwise all fail. Tool failure is unknown, including failure after a partial output was written.
VCF/BCF: sequence names in the FASTA and REF alleles equal to the FASTA (bcftools norm --check-ref e).
BAM/CRAM/SAM: @SQ names and lengths equal to the FASTA's for every name the header lists.

usage: census_verify.py --census census.json --deposits DIR --output verify.json
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import shutil
import subprocess
import tempfile
import zlib
from pathlib import Path

FA = re.compile(r'\.(fa|fasta|fna|fas|fsa)(\.gz)?$', re.I)
PROTOCOL_VERSION = '4.9-repair-20261111'
NUCLEOTIDE_ALPHABET = frozenset('ACGTURYSWKMBDHVN')
PROTEIN_ALPHABET = frozenset('ABCDEFGHIKLMNPQRSTVWXYZJOU*.')
PROTEIN_SPECIFIC = frozenset('EFILPQZJO')


def opener(p):
    return gzip.open(p, 'rt', encoding='utf-8') if str(p).lower().endswith('.gz') else open(p, encoding='utf-8')


def _inspect_fasta(path):
    """Stream the complete file, retaining structure and alphabet evidence only."""
    out, name, n = {}, None, 0
    alphabet, protein_residues = set(), 0
    with opener(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            if line.startswith('>'):
                if name is not None:
                    if not n:
                        raise ValueError(f'Empty FASTA record {name!r} in {path}')
                    out[name] = n
                names = line[1:].split()
                if not names or names[0] in out:
                    raise ValueError(f'Empty or duplicate FASTA identifier in {path}')
                name, n = names[0], 0
            else:
                if name is None:
                    raise ValueError(f'Sequence before FASTA header in {path}')
                sequence = line.strip()
                if not sequence.isascii():
                    raise ValueError(f'Non-ASCII sequence in FASTA record {name!r} in {path}')
                sequence = sequence.upper()
                n += len(sequence)
                alphabet.update(sequence)
                protein_residues += sum(sequence.count(c) for c in PROTEIN_SPECIFIC)
    if name is not None:
        if not n:
            raise ValueError(f'Empty FASTA record {name!r} in {path}')
        out[name] = n
    if not out:
        raise ValueError(f'No FASTA records in {path}')
    return out, alphabet, protein_residues


def fasta_index(path):
    return _inspect_fasta(path)[0]


def reference_candidate(path):
    """Classify a complete FASTA as nucleotide, clear protein, or unknown.

    Generic FASTA extensions do not establish molecule type. Protein exclusion
    requires valid FASTA structure, an amino-acid-only alphabet, and at least
    10% protein-specific residues drawn from two distinct residue letters.
    An incompatible explicitly nucleotide extension is unknown, never excluded.
    """
    try:
        idx, alphabet, protein_residues = _inspect_fasta(path)
    except (OSError, EOFError, ValueError, UnicodeError, zlib.error) as exc:
        return 'unknown', None, f'{type(exc).__name__}: {exc}'
    if alphabet <= NUCLEOTIDE_ALPHABET:
        return 'nucleotide', idx, 'valid complete FASTA with an IUPAC nucleotide alphabet'
    name = Path(path).name.lower().removesuffix('.gz')
    explicit_nucleotide = name.endswith(('.fna', '.fsa'))
    if (not explicit_nucleotide and alphabet <= PROTEIN_ALPHABET
            and len(alphabet & PROTEIN_SPECIFIC) >= 2
            and 10 * protein_residues >= sum(idx.values())):
        return 'protein', None, 'valid complete FASTA with substantial protein-specific residue evidence'
    detail = ', '.join(repr(c) for c in sorted(alphabet - NUCLEOTIDE_ALPHABET))
    return 'unknown', None, f'invalid or ambiguous nucleotide reference alphabet: {detail}'


def read_fasta(path):
    out, name, buf = {}, None, []
    with opener(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            if line.startswith('>'):
                if name is not None:
                    if not buf:
                        raise ValueError(f'Empty FASTA record {name!r} in {path}')
                    out[name] = ''.join(buf)
                names = line[1:].split()
                if not names or names[0] in out:
                    raise ValueError(f'Empty or duplicate FASTA identifier in {path}')
                name, buf = names[0], []
            else:
                if name is None:
                    raise ValueError(f'Sequence before FASTA header in {path}')
                buf.append(line.strip())
    if name is not None:
        if not buf:
            raise ValueError(f'Empty FASTA record {name!r} in {path}')
        out[name] = ''.join(buf)
    if not out:
        raise ValueError(f'No FASTA records in {path}')
    return out


def is_nucleotide(path):
    """Tri-state molecule classification; a failed read is not protein evidence."""
    classification, _, _ = reference_candidate(path)
    return {'nucleotide': True, 'protein': False, 'unknown': None}[classification]


def gff_fits(gff, idx):
    ends, missing = {}, set()
    with opener(gff) as fh:
        for line in fh:
            if line.startswith('##FASTA'):
                break
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 5 or not f[4].isdigit():
                continue
            ends[f[0]] = max(ends.get(f[0], 0), int(f[4]))
    if not ends:
        return None, 'no features'
    for s, e in ends.items():
        if s not in idx:
            missing.add(s)
    beyond = [s for s, e in ends.items() if s in idx and e > idx[s]]
    ok = not missing and not beyond
    return ok, f'{len(missing)} of {len(ends)} sequence names missing, {len(beyond)} with features past the end'


ACCESSION = re.compile(r'^(gi\||ref\||(NC|NZ|NW|NT|NG|AC|CP|CM)_?\d|GC[AF]_\d|[A-Z]{1,2}\d{5,6}(\.\d+)?$|[A-Z]{4,6}\d{8,10})')


def plain(path, td, name):
    """Stage tool inputs privately so generated indexes stay outside the deposit."""
    out = Path(td) / name
    if str(path).endswith('.gz'):
        with gzip.open(path, 'rb') as source, out.open('wb') as target:
            shutil.copyfileobj(source, target)
    else:
        try:
            out.symlink_to(Path(path).resolve())
        except (OSError, NotImplementedError):
            shutil.copyfile(path, out)
    return out


def check_verdict(outcomes):
    """A disjunction is false only when every candidate was checked and failed."""
    if any(value is True for value in outcomes):
        return 'not_confirmed'
    if not outcomes or any(value is None for value in outcomes):
        return 'unverifiable'
    return 'confirmed'


def gff_frames(gff, fa):
    """Share of the models gffread translates with an in-frame stop (a '.' or '*' before the last residue)."""
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / 'p.faa'
        run = subprocess.run(['gffread', '-g', str(plain(fa, td, 'g.fa')), '-y', str(out), str(plain(gff, td, 'a.gff'))],
                             capture_output=True, text=True)
        if run.returncode:
            return None, f'gffread failed (exit {run.returncode}): {run.stderr.strip()[-200:]}'
        if not out.exists():
            return None, 'gffread wrote no proteins'
        prots = [v.upper() for v in read_fasta(out).values()]
    prots = [p.rstrip('*.') for p in prots if len(p) > 30]
    if not prots:
        return None, 'no models to translate'
    bad = sum(('*' in p or '.' in p) for p in prots)
    return bad / len(prots) < 0.05, f'{bad} of {len(prots)} gffread proteins with an in-frame stop'


def bed_fits(bed, idx):
    ends = {}
    with opener(bed) as fh:
        for line in fh:
            if line.startswith(('#', 'track', 'browser')) or not line.strip():
                continue
            f = line.split('\t')
            if len(f) >= 3 and f[2].strip().isdigit():
                ends[f[0]] = max(ends.get(f[0], 0), int(f[2]))
    if not ends:
        return None, 'no intervals'
    missing = [x for x in ends if x not in idx]
    beyond = [x for x, e in ends.items() if x in idx and e > idx[x]]
    return not missing and not beyond, f'{len(missing)} of {len(ends)} sequence names missing, {len(beyond)} past the end'


def agp_fits(agp, idx, part=None):
    obj, comp = {}, {}
    with opener(agp) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if line.startswith('#') or len(f) < 9:
                continue
            obj[f[0]] = max(obj.get(f[0], 0), int(f[2]))
            if f[4] not in ('N', 'U'):
                comp[f[5]] = max(comp.get(f[5], 0), int(f[7]))
    if not obj:
        return None, 'no AGP lines'
    c_ok = bool(comp) and all(idx.get(c, -1) >= e for c, e in comp.items())
    o_ok = all(idx.get(o) == e for o, e in obj.items())
    cm = sum(c not in idx for c in comp)
    om = sum(o not in idx for o in obj)
    ok = c_ok if part == 'component' else o_ok if part == 'object' else c_ok or o_ok
    return ok, f'components: {cm} of {len(comp)} missing, fit {c_ok}; objects: {om} of {len(obj)} missing, fit {o_ok}'


def file_names(path, kind, part=None):
    """Sequence names a GFF, BED or AGP file refers to (AGP: objects, components, or both)."""
    names = set()
    with opener(path) as fh:
        for line in fh:
            if line.startswith('##FASTA'):
                break
            if line.startswith(('#', 'track', 'browser')) or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            if not (kind == 'agp' and part == 'component'):
                names.add(f[0])
            if kind == 'agp' and part != 'object' and len(f) > 5 and f[4] not in ('N', 'U'):
                names.add(f[5])
    return names


def reason(path, kind, idx, part=None):
    """Why a GFF, BED or AGP file fits no FASTA: its names are in none (external_reference when they are public
    accessions, else sequences_not_deposited) or they are there and the content differs."""
    names = file_names(path, kind, part)
    if any(n in i for i in idx.values() for n in names):
        return 'content'
    acc = sum(bool(ACCESSION.match(n)) for n in names)
    return 'external_reference' if names and acc >= 0.9 * len(names) else 'sequences_not_deposited'


def _protein_candidate(have, fa, gff):
    """One translated candidate, with bounds over the entire query protein set."""
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / 'p.faa'
        run = subprocess.run(['gffread', '-g', str(plain(fa, td, 'g.fa')), '-y', str(out),
                              str(plain(gff, td, 'a.gff'))], capture_output=True, text=True)
        if run.returncode:
            return None, f'gffread failed (exit {run.returncode}): {run.stderr.strip()[-200:]}'
        if not out.exists():
            return None, 'gffread wrote no proteins'
        made = {k: v.rstrip('*.').upper() for k, v in read_fasta(out).items()}
    common = have.keys() & made.keys()
    matches = sum(have[k] == made[k] for k in common)
    mismatches = len(common) - matches
    total = len(have)
    if len(common) >= 10 and 10 * matches >= 9 * total:
        fits = True
    elif 10 * mismatches > total:
        fits = False
    else:
        fits = None
    detail = (f'{matches}/{total} query proteins identical; {mismatches}/{total} known mismatches; '
              f'{len(common)}/{total} identifiers checked; '
              f'possible whole-query agreement {matches / total:.1%} to {(total - mismatches) / total:.1%}')
    return fits, detail


def protein_fits(prot, fastas, gffs, *, unavailable_fastas=None):
    fastas, gffs = list(fastas), list(gffs)
    try:
        have = {k: v.rstrip('*.').upper() for k, v in read_fasta(prot).items()}
    except (OSError, ValueError, UnicodeError) as exc:
        return None, f'query protein file could not be checked: {exc}'
    if any(not value for value in have.values()):
        return None, 'query protein file contains a sequence with no residues after stop removal'
    if unavailable_fastas is None:
        unavailable_fastas = {}
        for fa in fastas:
            try:
                fasta_index(fa)
            except (OSError, ValueError, UnicodeError) as exc:
                unavailable_fastas[fa] = str(exc)
    outcomes, details = [], []
    for fa in fastas:
        for g in gffs:
            try:
                if fa in unavailable_fastas:
                    fits, detail = None, f'FASTA could not be checked: {unavailable_fastas[fa]}'
                else:
                    fits, detail = _protein_candidate(have, fa, g)
            except (OSError, ValueError, UnicodeError, subprocess.SubprocessError) as exc:
                fits, detail = None, f'candidate check failed: {exc}'
            outcomes.append(fits)
            details.append(f'{g.name} on {fa.name}: {fits}; {detail}')
    if not outcomes:
        return None, 'no FASTA/GFF candidate pair to translate this protein file'
    verdict = check_verdict(outcomes)
    return {'not_confirmed': True, 'confirmed': False, 'unverifiable': None}[verdict], '; '.join(details)


def vcf_fits(vcf, fa):
    with tempfile.TemporaryDirectory() as td:
        fa_plain = plain(fa, td, 'g.fa')
        indexed = subprocess.run(['samtools', 'faidx', str(fa_plain)], capture_output=True, text=True)
        if indexed.returncode:
            return None, f'samtools faidx failed (exit {indexed.returncode})'
        r = subprocess.run(['bcftools', 'norm', '--check-ref', 'e', '-f', str(fa_plain), '-Ou', '-o', '/dev/null', str(vcf)],
                           capture_output=True, text=True)
    if r.returncode == 0:
        return True, 'REF alleles equal to the FASTA'
    detail = (r.stderr.strip().splitlines() or ['bcftools error'])[-1][:200]
    if 'Reference allele mismatch' in r.stderr:
        return False, detail
    return None, f'bcftools check unavailable (exit {r.returncode}): {detail}'


def bam_fits(bam, idx):
    r = subprocess.run(['samtools', 'view', '-H', str(bam)], capture_output=True, text=True)
    if r.returncode:
        return None, f'samtools header check failed (exit {r.returncode})'
    sq = dict((m.group(1), int(m.group(2))) for m in re.finditer(r'@SQ\tSN:(\S+)\tLN:(\d+)', r.stdout))
    if not sq:
        return None, 'no @SQ lines'
    bad = [s for s, n in sq.items() if idx.get(s) != n]
    return not bad, f'{len(bad)} of {len(sq)} @SQ names or lengths differ'


def main(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--census', required=True); p.add_argument('--deposits', required=True)
    p.add_argument('--output', required=True)
    a = p.parse_args(argv)
    census = json.loads(Path(a.census).read_text())
    rows = []
    for d in census['deposits']:
        if not d.get('included') or not (d.get('flagged') or d.get('integrity')):
            continue
        root = Path(a.deposits) / d['deposit'] / 'project'
        candidates = sorted(x for x in root.rglob('*')
                            if (x.is_file() or x.is_symlink()) and FA.search(x.name))
        gffs = sorted(x for x in root.rglob('*') if x.is_file() and re.search(r'\.(gff3?|gtf)(\.gz)?$', x.name, re.I))
        fastas, idx, unavailable_fastas, discovery = [], {}, {}, []
        for fa in candidates:
            classification, index, detail = reference_candidate(fa)
            discovery.append({'fasta': fa.relative_to(root).as_posix(),
                              'classification': classification, 'detail': detail})
            if classification == 'protein':
                continue
            fastas.append(fa)
            if classification == 'nucleotide':
                idx[fa] = index
            else:
                unavailable_fastas[fa] = detail
        for fl in d.get('flagged', []):
            f = root / fl['file'].split('#')[0]            # '#component': the part of an AGP flagged
            kind = fl['kind'].split(':')[0]
            results = []
            if kind == 'protein':
                results = [protein_fits(f, fastas, gffs, unavailable_fastas=unavailable_fastas) + ('',)]
            else:
                for fa in fastas:
                    try:
                        if fa in unavailable_fastas:
                            ok, text = None, f'FASTA could not be checked: {unavailable_fastas[fa]}'
                        elif kind == 'gff':
                            ok, text = gff_fits(f, idx[fa])
                            if ok:
                                ok, frames = gff_frames(f, fa)
                                text = f'{text}; {frames}'
                        elif kind == 'bed':
                            ok, text = bed_fits(f, idx[fa])
                        elif kind == 'agp':
                            part = fl['kind'].split(':')[1] if ':' in fl['kind'] else None
                            ok, text = agp_fits(f, idx[fa], part)
                        elif kind in ('vcf', 'bcf'):
                            ok, text = vcf_fits(f, fa)
                        elif kind in ('bam', 'cram', 'sam'):
                            ok, text = bam_fits(f, idx[fa])
                        else:
                            ok, text = None, f'no independent check for {kind}'
                    except Exception as exc:
                        ok, text = None, f'candidate check failed: {exc}'
                    results.append((ok, text, fa.relative_to(root).as_posix()))
            oks = [r[0] for r in results]
            verdict = check_verdict(oks)
            why = reason(f, kind, idx, fl['kind'].split(':')[1] if ':' in fl['kind'] else None) \
                if verdict == 'confirmed' and kind in ('gff', 'bed', 'agp') else None
            rows.append({'deposit': d['deposit'], 'file': fl['file'], 'kind': kind, 'tool_status': fl['status'],
                         'verification_protocol': PROTOCOL_VERSION,
                         'reference_discovery': discovery,
                         'verdict': verdict, 'reason': why,
                         'checks': [{'fits': o, 'detail': t, 'fasta': n} for o, t, n in results]})
    Path(a.output).write_text(json.dumps(rows, indent=1) + '\n')
    from collections import Counter
    print(json.dumps(Counter((r['kind'], r['verdict'], r['reason']) for r in rows).most_common()))


if __name__ == '__main__':
    main()
