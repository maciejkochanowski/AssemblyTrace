"""GA4GH refget Sequence Collections (seqcol) digests and comparison.

Implements the approved GA4GH refget seqcol standard: refget sequence digests
(``SQ.`` + sha512t24u of the uppercase sequence), level-1 attribute digests
over RFC 8785 canonical JSON arrays, and the level-0 collection digest over
the inherent attributes ``names`` and ``sequences`` (lengths are derived from
the sequences and do not enter the collection digest; digests agree with the
GA4GH reference implementation, refget 0.12.0 with the gtars backend). The
comparison follows the specification's ``/comparison`` response: per-attribute
set relations and the ``a_and_b_same_order`` flag. Non-inherent attributes
(``sorted_sequences``, ``sorted_name_length_pairs``) are computed for
order-relaxed and name-relaxed compatibility statements.
"""
from __future__ import annotations

import base64
import hashlib
import json
from typing import Iterable

from .core import _contigs

INHERENT = ('names', 'sequences')            # lengths are implied by the sequences and are not inherent
LEVEL1 = ('lengths', 'names', 'sequences')


def sha512t24u(data: bytes) -> str:
    """GA4GH truncated digest: base64url of the first 24 bytes of SHA-512."""
    return base64.urlsafe_b64encode(hashlib.sha512(data).digest()[:24]).decode('ascii')


def canonical_json(value) -> bytes:
    """RFC 8785 canonical form for the simple arrays and objects used here."""
    return json.dumps(value, separators=(',', ':'), sort_keys=True,
                      ensure_ascii=False).encode('utf-8')


def sequence_digest(sequence: str) -> str:
    return 'SQ.' + sha512t24u(sequence.upper().encode('ascii'))


def _level2_from_records(records: Iterable[tuple[str, str]]) -> dict:
    names, lengths, sequences = [], [], []
    for header, seq in records:
        names.append(header.split()[0])
        lengths.append(len(seq))
        sequences.append(sequence_digest(seq))
    if not names:
        raise ValueError('No FASTA records')
    return {'names': names, 'lengths': lengths, 'sequences': sequences}


def level2(path) -> dict:
    """Canonical seqcol object (names, lengths, refget sequence digests)."""
    return _level2_from_records(_contigs(path))


def level1(obj: dict) -> dict:
    """Attribute digests, including the non-inherent helper attributes."""
    out = {key: sha512t24u(canonical_json(obj[key])) for key in LEVEL1}
    # spec 5.2: digest every canonical name-length pair, sort the digests, digest the array
    pairs = sorted(sha512t24u(canonical_json({'length': l, 'name': n})) for n, l in zip(obj['names'], obj['lengths']))
    out['sorted_name_length_pairs'] = sha512t24u(canonical_json(pairs))
    out['sorted_sequences'] = sha512t24u(canonical_json(sorted(obj['sequences'])))
    return out


def level0(obj: dict) -> str:
    """Top-level collection digest over the inherent attributes only."""
    l1 = level1(obj)
    return sha512t24u(canonical_json({key: l1[key] for key in INHERENT}))


def digest_fasta(path) -> dict:
    obj = level2(path)
    l1 = level1(obj)
    return {'seqcol_digest': level0(obj), 'level1': l1, 'level2': obj,
            'n_sequences': len(obj['names']), 'total_length': sum(obj['lengths'])}


def _same_order(va, vb):
    """Spec value of a_and_b_same_order: None with fewer than two shared elements or unbalanced duplicates."""
    from collections import Counter
    ca, cb = Counter(va), Counter(vb)
    shared = sum((ca & cb).values())
    if shared < 2:
        return None
    if any(ca[x] != cb[x] for x in ca if x in cb and (ca[x] > 1 or cb[x] > 1)):
        return None
    fa = [x for x in va if x in cb]
    fb = [x for x in vb if x in ca]
    return fa == fb


def compare(a: dict, b: dict) -> dict:
    """Comparison of two level-2 objects in the form of the seqcol specification (section 3.3).

    ``array_elements`` holds a_count, b_count, a_and_b_count (multiset overlap)
    and a_and_b_same_order per attribute; ``array_detail`` adds the a-only and
    b-only counts used to name the relation.
    """
    from collections import Counter
    spec = {'a_count': {}, 'b_count': {}, 'a_and_b_count': {}, 'a_and_b_same_order': {}}
    attrs = {}
    for key in LEVEL1 + ('sorted_name_length_pairs',):
        if key == 'sorted_name_length_pairs':
            va = sorted(zip(a['names'], a['lengths']))
            vb = sorted(zip(b['names'], b['lengths']))
        else:
            va, vb = list(a[key]), list(b[key])
        ca, cb = Counter(va), Counter(vb)
        both = sum((ca & cb).values())
        order = _same_order(va, vb)
        spec['a_count'][key] = len(va); spec['b_count'][key] = len(vb)
        spec['a_and_b_count'][key] = both; spec['a_and_b_same_order'][key] = order
        attrs[key] = {'a': len(va), 'b': len(vb), 'a_and_b': both,
                      'a_only': len(va) - both, 'b_only': len(vb) - both, 'a_and_b_same_order': order}
    la, lb = level1(a), level1(b)
    da, db = level0(a), level0(b)
    attributes = {'a_only': [k for k in la if k not in lb], 'b_only': [k for k in lb if k not in la],
                  'a_and_b': [k for k in la if k in lb]}
    relation = classify(a, b, attrs, da == db)
    return {'digests': {'a': da, 'b': db}, 'attributes': attributes,
            'array_elements': spec, 'array_detail': attrs, 'relation': relation}


def classify(a: dict, b: dict, attrs: dict, identical: bool) -> dict:
    """Name a compatibility relation from the comparison counts.

    identical: same digest.  renamed: same sequences in the same order under
    different names.  reordered: same sequence multiset, different order.
    renamed_reordered: both.  subset / superset: one collection's sequences are
    contained in the other's.  shared_coordinates: identical names and lengths
    but at least one sequence differs (polishing-like edits).  divergent:
    anything else.
    """
    seq = attrs['sequences']
    names_same = a['names'] == b['names']
    if identical:
        kind = 'identical'
    elif seq['a_only'] == 0 and seq['b_only'] == 0 and seq['a'] == seq['b']:
        if seq['a_and_b_same_order'] and not names_same:
            kind = 'renamed'
        elif names_same:
            kind = 'reordered' if not seq['a_and_b_same_order'] else 'identical_sequences_order_and_names'
        else:
            kind = 'renamed_reordered' if not seq['a_and_b_same_order'] else 'renamed'
    elif seq['a_only'] == 0 and seq['b_only'] > 0:
        kind = 'subset_of_b'
    elif seq['b_only'] == 0 and seq['a_only'] > 0:
        kind = 'superset_of_b'
    elif names_same and a['lengths'] == b['lengths']:
        kind = 'shared_coordinates_substitutions'
    elif names_same:
        kind = 'shared_names_length_changes'
    else:
        kind = 'divergent'
    shared_names = len(set(a['names']) & set(b['names']))
    return {'kind': kind, 'shared_names': shared_names,
            'shared_sequences': seq['a_and_b'],
            'changed_sequences': max(seq['a_only'], seq['b_only'])}
