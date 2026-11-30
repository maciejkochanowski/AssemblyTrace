"""Scoring must keep the truth denominator and reject ambiguous joins."""
import json

import pytest

from validation import attribution_real as scorer


def version(vid, content=None):
    return {'id': vid, 'files': [f'{vid}.fa'], 'content_class': content}


def attribution(path='x.gff', best='v1', status='strong'):
    return {'relpath': path, 'attribution': {'status': status, 'best': best}}


def score(tmp_path, versions, rows, truth):
    scan = tmp_path / 'audit'
    scan.mkdir(exist_ok=True)
    (scan / 'scan.json').write_text(json.dumps({'graph': {'versions': versions}, 'attributions': rows}))
    truth_path = tmp_path / 'truth.tsv'
    truth_path.write_text(truth)
    output = tmp_path / 'result.json'
    scorer.main(['--scan', str(scan), '--truth', str(truth_path), '--output', str(output)])
    return json.loads(output.read_text())


def test_detail_contains_every_truth_row_including_not_scanned(tmp_path):
    result = score(tmp_path, [version('v1', 'A')], [attribution()], 'x.gff\tv1.fa\nmissing.bed\twithheld\n')
    assert result['files'] == len(result['detail']) == 2
    assert sum(result['results'].values()) == 2
    assert result['results'] == {'correct_confident': 1, 'not_scanned': 1}
    assert result['detail'][1] == {'file': 'missing.bed', 'made_from': 'withheld', 'status': 'not_scanned',
                                   'best': [], 'result': 'not_scanned', 'basis': None, 'capped_from': None}


@pytest.mark.parametrize('truth', ['x.gff\tv1.fa\nx.gff\tv1.fa\n', 'x.gff\tv1.fa\nx.gff\twithheld\n'])
def test_duplicate_truth_rows_are_not_silently_overwritten(tmp_path, truth):
    with pytest.raises(ValueError, match='duplicate truth artefact'):
        score(tmp_path, [version('v1')], [attribution()], truth)
    assert not (tmp_path / 'result.json').exists()


def test_duplicate_attribution_rows_are_rejected(tmp_path):
    with pytest.raises(ValueError, match='Duplicate attribution artefact'):
        score(tmp_path, [version('v1')], [attribution(), attribution(status='no_evidence', best=None)], 'x.gff\tv1.fa\n')


def test_unknown_truth_reference_is_rejected_even_without_an_attribution(tmp_path):
    with pytest.raises(ValueError, match='assembly absent from the version mapping'):
        score(tmp_path, [version('v1')], [], 'x.gff\tnonexistent.fa\n')


@pytest.mark.parametrize('best', ['missing', ['v1', 'missing'], ['v1', 'v1'], 1])
def test_invalid_best_ids_are_rejected(tmp_path, best):
    with pytest.raises(ValueError, match='best-version'):
        score(tmp_path, [version('v1')], [attribution(best=best)], 'x.gff\tv1.fa\n')


def test_missing_content_classes_are_not_equal_by_none_comparison(tmp_path):
    result = score(tmp_path, [version('v1'), version('v2')], [attribution(best='v2')], 'x.gff\tv1.fa\n')
    assert result['results'] == {'wrong_confident': 1}


def test_exact_version_remains_correct_without_a_content_class(tmp_path):
    result = score(tmp_path, [version('v1'), version('v2')], [attribution(best='v1')], 'x.gff\tv1.fa\n')
    assert result['results'] == {'correct_confident': 1}


@pytest.mark.parametrize('second_class,expected', [('A', 'correct_tied_identical'), ('B', 'undecided_covering_truth')])
def test_tied_candidates_use_known_content_identity(tmp_path, second_class, expected):
    result = score(tmp_path, [version('v1', 'A'), version('v2', second_class)],
                   [attribution(best=['v1', 'v2'], status='undecided')], 'x.gff\tv1.fa\n')
    assert result['results'] == {expected: 1}


@pytest.mark.parametrize('versions', [[version('v1'), version('v1')],
    [version('v1'), {'id': 'v2', 'files': ['v1.fa'], 'content_class': 'B'}]])
def test_ambiguous_version_mappings_are_rejected(tmp_path, versions):
    with pytest.raises(ValueError, match='duplicate version ID|Duplicate assembly file mapping'):
        score(tmp_path, versions, [attribution()], 'x.gff\tv1.fa\n')
