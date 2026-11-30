"""Deterministic assembly identity, with multiplicity and strand invariance."""
from collections import Counter
from pathlib import Path
import gzip
import hashlib

_TRANS = str.maketrans('ACGTRYMKBDHVN', 'TGCAYRKMVHDBN')
_ALLOWED = set('ACGTURYSWKMBDHVN')            # the IUPAC nucleotide codes

def _open(path):
    path = Path(path)
    with path.open('rb') as fh:            # gzip and BGZF by content, whatever the extension
        compressed = fh.read(2) == b'\x1f\x8b'
    return gzip.open(path, 'rt', encoding='utf-8') if compressed else path.open('r', encoding='utf-8')

def _contigs(path):
    header = None
    seq = []
    with _open(path) as handle:
        for lineno, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    if not seq:
                        raise ValueError(f'Empty FASTA record: {header}')
                    yield header, ''.join(seq)
                header = line[1:].strip()
                if not header:
                    raise ValueError(f'Empty FASTA header at line {lineno}')
                seq = []
            else:
                if header is None:
                    raise ValueError(f'Sequence before FASTA header at line {lineno}')
                value = line.upper()
                if not set(value) <= _ALLOWED:
                    raise ValueError(f'Invalid DNA character at line {lineno}')
                seq.append(value)
        if header is not None:
            if not seq:
                raise ValueError(f'Empty FASTA record: {header}')
            yield header, ''.join(seq)

def _fingerprint(path):
    counts = Counter()
    lengths = []
    names = []
    for name, seq in _contigs(path):
        rev = seq.translate(_TRANS)[::-1]
        canonical = min(seq, rev)
        counts[hashlib.sha256(canonical.encode('ascii')).hexdigest()] += 1
        lengths.append(len(seq))
        names.append(name)
    if not lengths:
        raise ValueError('No FASTA records')
    digest = hashlib.sha256()
    for key, count in sorted(counts.items()):
        digest.update(f'{key}:{count}\n'.encode())
    return {'fingerprint': digest.hexdigest(), 'contigs': len(lengths), 'total_bp': sum(lengths), 'names': names, 'lengths': lengths}

def _sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()

def compare(path_a, path_b):
    a = _fingerprint(path_a)
    b = _fingerprint(path_b)
    sha_a = _sha256(path_a)
    sha_b = _sha256(path_b)
    return {
        'file_a': str(path_a), 'file_b': str(path_b),
        'sha256_a': sha_a, 'sha256_b': sha_b,
        'byte_identical': sha_a == sha_b,
        'sequence_equivalent': a['fingerprint'] == b['fingerprint'],
        'fingerprint_a': a['fingerprint'], 'fingerprint_b': b['fingerprint'],
        'contigs_a': a['contigs'], 'contigs_b': b['contigs'],
        'total_bp_a': a['total_bp'], 'total_bp_b': b['total_bp'],
        'names_identical_in_order': a['names'] == b['names'],
        'limitations': 'Sequence equivalence treats each linear DNA contig as interchangeable with its reverse complement, disregards record names/order, preserves multiplicity; it does not prove biological identity, circular rotation equivalence, or QC report provenance.'
    }


def load(path) -> dict:
    """FASTA indexed by unique first-word IDs for coordinate-based operations.

    Sequence identity functions deliberately retain records as a multiset;
    a coordinate lookup instead requires an unambiguous name for each record.
    """
    result = {}
    for header, sequence in _contigs(path):
        name = header.split()[0]
        if name in result:
            raise ValueError(f'Duplicate FASTA sequence identifier {name!r} in {path}; '
                             'coordinate operations require unique identifiers')
        result[name] = sequence.upper()
    return result
