"""Sequence-aware, multiplicity-preserving contig identity and mapping.

A unique sequence match is not necessarily a unique FASTA identifier match.
"""

from collections import Counter, defaultdict
import hashlib

from .core import _contigs, _TRANS, compare


def _orientation(seq, rc):
    if seq == rc:
        return 'palindromic'
    return 'canonical' if seq < rc else 'reverse_of_canonical'


def _relative_orientation(first, second):
    if first == 'palindromic' or second == 'palindromic':
        return 'palindromic_ambiguous'
    return 'forward' if first == second else 'reverse'


def identity_mapping(a, b):
    """Map exact canonical sequence groups; never force a repeated-contig pairing."""
    result = compare(a, b)
    groups = [defaultdict(list), defaultdict(list)]
    identifier_counts = [Counter(), Counter()]

    for side, path in enumerate((a, b)):
        for header, seq in _contigs(path):
            identifier_counts[side][header.split()[0]] += 1
            rc = seq.translate(_TRANS)[::-1]
            key = hashlib.sha256(min(seq, rc).encode('ascii')).hexdigest()
            groups[side][key].append((header, len(seq), _orientation(seq, rc)))

    dup_a = {name for name, count in identifier_counts[0].items() if count > 1}
    dup_b = {name for name, count in identifier_counts[1].items() if count > 1}
    result['duplicate_identifiers_a'] = sorted(dup_a)
    result['duplicate_identifiers_b'] = sorted(dup_b)
    result['groups'] = []
    sequence_mappings = []
    safe_mappings = []

    for key in sorted(set(groups[0]) | set(groups[1])):
        aa, bb = groups[0][key], groups[1][key]
        result['groups'].append({
            'sequence_sha256': key,
            'length_bp': (aa or bb)[0][1],
            'names_a': [record[0] for record in aa],
            'names_b': [record[0] for record in bb],
            'count_a': len(aa),
            'count_b': len(bb),
            'ambiguous': len(aa) > 1 or len(bb) > 1,
            'status': 'matched' if len(aa) == len(bb) else 'multiplicity_mismatch',
        })
        if len(aa) != 1 or len(bb) != 1:
            continue
        mapping = {
            'name_a': aa[0][0],
            'name_b': bb[0][0],
            'length_bp': aa[0][1],
            'orientation': _relative_orientation(aa[0][2], bb[0][2]),
        }
        sequence_mappings.append(mapping)
        if aa[0][0].split()[0] not in dup_a and bb[0][0].split()[0] not in dup_b:
            safe_mappings.append(mapping)

    result['sequence_level_one_to_one'] = sequence_mappings
    result['unique_one_to_one_mappings'] = safe_mappings
    result['limitations'] += (' Duplicate FASTA identifiers invalidate ID-based crosswalks; '
                              'sequence-level matches remain available but are not assigned '
                              'unique identifier mappings.')
    return result
