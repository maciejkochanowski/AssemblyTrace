"""Regression tests for independently generated full-genome biological PAF."""
from collections import Counter
import hashlib
from pathlib import Path

from assemblytrace.change import parse_cs_paf

FIXTURE = Path(__file__).resolve().parents[1] / 'validation' / 'results_v050' / 'whole_genome_alignment.paf'
EXPECTED_SHA = 'b72d71e7836680322ddfd6d2b9020bd98eff62204a45a1c2a84a33c92c9ca6d1'


def test_full_genome_paf_integrity_and_lengths():
    assert hashlib.sha256(FIXTURE.read_bytes()).hexdigest() == EXPECTED_SHA
    rows = [x.split('\t') for x in FIXTURE.read_text().splitlines()]
    assert len(rows) == 16
    assert all(len(x) >= 13 and x[4] == '+' and x[11] == '60' for x in rows)
    assert all(int(x[9]) <= int(x[10]) for x in rows)


def test_full_genome_paf_event_extraction():
    report = parse_cs_paf(FIXTURE)
    assert not report['unresolved']
    assert len(report['variants']) == 32
    assert Counter(x['type'] for x in report['variants']) == Counter(SNV=17, INS=14, DEL=1)
    assert sum(max(len(x['ref']), len(x['alt'])) for x in report['variants']) == 37
