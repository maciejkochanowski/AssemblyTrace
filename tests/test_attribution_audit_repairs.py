"""Independent reference cases for evidence, copy counts and absent references."""
import csv
import io
import json
import math
import os
from pathlib import Path
import random
import subprocess
import sys

import pytest

from assemblytrace.attribute import Evidence, gff_evidence


def candidates(copies):
    return [{'id': f'a{i}', 'content_class': 'A'} for i in range(copies)] + [
        {'id': 'b', 'content_class': 'B'}]


@pytest.mark.parametrize('copies', [1, 2, 20])
def test_uninformative_evidence_does_not_choose_a_smaller_class(copies):
    versions = candidates(copies)
    evidence = Evidence(versions)
    evidence.add('sequences', {v['id'] for v in versions})
    result = evidence.summary()
    assert result['status'] == 'undecided'
    assert set(result['best']) == {v['id'] for v in versions}
    assert result['log10_bayes_factor'] == 0
    classes = result['content_class_attribution']
    assert classes['status'] == 'undecided'
    assert set(classes['best']) == {'A', 'B'}
    assert classes['posterior'] == pytest.approx({'A': 0.5, 'B': 0.5})
    assert classes['log10_bayes_factor'] == 0
    assert result['posterior']['b'] / result['posterior']['a0'] == pytest.approx(copies)


@pytest.mark.parametrize('copies', [1, 2, 20])
def test_version_bayes_factor_excludes_prior_odds_and_copy_counts(copies):
    evidence = Evidence(candidates(copies))
    evidence.add('sequences', {'b'})
    result = evidence.summary()
    # Independent scalar derivation: equal prior mass .5 for either content
    # class, item error .001 and whole-group error .01.
    misleading = 0.5 * 0.999 + 0.5 * 0.001
    like_b = 0.99 * 0.999 + 0.01 * misleading
    like_a = 0.99 * 0.001 + 0.01 * misleading
    expected_bf = like_b / like_a
    assert result['best'] == 'b'
    assert result['status'] == 'decisive'
    assert result['log10_bayes_factor'] == pytest.approx(math.log10(expected_bf), abs=0.0005)
    assert result['posterior']['b'] / result['posterior']['a0'] == pytest.approx(expected_bf * copies)
    assert result['content_class_attribution']['posterior']['B'] == pytest.approx(like_b / (like_a + like_b))


@pytest.mark.parametrize('copies', [2, 20])
def test_supported_content_class_can_be_resolved_while_version_is_not(copies):
    evidence = Evidence(candidates(copies))
    evidence.add('sequences', {f'a{i}' for i in range(copies)})
    result = evidence.summary()
    assert result['status'] == 'undecided'
    assert set(result['best']) == {f'a{i}' for i in range(copies)}
    assert result['log10_bayes_factor'] == 0
    classes = result['content_class_attribution']
    assert classes['best'] == 'A'
    assert classes['status'] == 'decisive'
    assert classes['posterior']['A'] > 0.99
    assert classes['log10_bayes_factor'] > 2


def test_multiple_evidence_groups_use_likelihood_ratios():
    evidence = Evidence(candidates(20))
    evidence.add('sequences', {'b'})
    evidence.add('digests', {'b'})
    result = evidence.summary()
    one_group = (0.99 * 0.999 + 0.005) / (0.99 * 0.001 + 0.005)
    assert result['log10_bayes_factor'] == pytest.approx(math.log10(one_group ** 2), abs=0.0005)
    assert result['posterior']['b'] / result['posterior']['a0'] == pytest.approx(one_group ** 2 * 20)


def test_header_can_distinguish_versions_of_identical_content():
    evidence = Evidence([{'id': 'a1', 'content_class': 'A'}, {'id': 'a2', 'content_class': 'A'}])
    evidence.add('header', {'a1'}, 0.001)
    result = evidence.summary()
    assert result['best'] == 'a1'
    assert result['status'] == 'substantial'  # header-only confidence is capped
    assert result['log10_bayes_factor'] > 2
    assert result['content_class_attribution']['best'] == 'A'
    assert result['content_class_attribution']['posterior'] == pytest.approx({'A': 1.0})


@pytest.mark.parametrize('copies', [1, 20])
def test_renamed_copies_do_not_hide_conflicting_groups(copies):
    evidence = Evidence(candidates(copies))
    evidence.add('header', {f'a{i}' for i in range(copies)}, 0.001)
    for _ in range(300):
        evidence.add('md_bases', {'b'})
    result = evidence.summary()
    assert result['status'] == 'conflicting_evidence'
    assert result['best'] is None
    assert result['content_class_attribution']['status'] == 'conflicting_evidence'
    assert result['groups']['header']['log10_bayes_factor'] > 2
    assert result['groups']['md_bases']['log10_bayes_factor'] > 1


def test_empty_candidate_set_returns_explicit_unavailable_evidence():
    evidence = Evidence([])
    evidence.add('header', set())
    result = evidence.summary()
    assert result['status'] == 'no_evidence'
    assert result['best'] is None
    assert result['reason'] == 'no_candidate_versions'
    assert result['posterior'] == {}
    result = gff_evidence(None, [], {'pairs': []}, evidence, lambda v: pytest.fail('No reference exists'), set())
    assert result['reason'] == 'no_candidate_versions'


def test_exports_separate_content_class_from_unresolved_version_ids():
    from assemblytrace.project import attribution_tsv
    from assemblytrace.report import _content_class_section
    versions = candidates(2)
    evidence = Evidence(versions)
    evidence.add('sequences', {'a0', 'a1'})
    row = {'relpath': 'subset.fa', 'kind': 'assembly_subset', 'attribution': evidence.summary()}
    result = {'graph': {'versions': versions}, 'attributions': [row]}
    exported = next(csv.DictReader(io.StringIO(attribution_tsv(result)), delimiter='\t'))
    assert exported['status'] == 'undecided'
    assert exported['content_class'] == 'A'
    assert exported['content_class_status'] == 'decisive'
    assert float(exported['content_class_log10_bayes_factor']) > 2
    html = ''.join(_content_class_section(versions, [row]))
    assert 'Content-class resolution' in html
    assert 'A: a0, a1' in html
    assert '<td>decisive</td>' in html


def scan_cli(project, output):
    env = dict(os.environ, PYTHONPATH=str(Path(__file__).resolve().parents[1] / 'src'))
    run = subprocess.run([sys.executable, '-m', 'assemblytrace', 'scan', str(project),
                          '--out-dir', str(output), '--quiet', '--threads', '1'],
                         capture_output=True, text=True, env=env, timeout=120)
    assert run.returncode in (0, 2), run.stderr
    assert 'Traceback' not in run.stderr
    return run, json.loads((output / 'scan.json').read_text())


def test_gff_without_fasta_produces_controlled_cli_report(tmp_path):
    project = tmp_path / 'project'
    project.mkdir()
    (project / 'models.gff3').write_text(
        '##gff-version 3\nc\tsynthetic\tCDS\t1\t9\t.\t+\t0\tID=cds1\n')
    run, result = scan_cli(project, tmp_path / 'audit')
    assert run.returncode == 2
    assert result['verdict']['status'] == 'fail'
    assert 'No assembly FASTA' in result['verdict']['summary']
    row = next(x for x in result['attributions'] if x['relpath'] == 'models.gff3')
    assert row['attribution']['reason'] == 'no_candidate_versions'
    assert row['attribution']['status'] == 'no_evidence'


def test_cli_shared_subset_stays_undecided_with_twenty_renamed_copies(tmp_path):
    rng = random.Random(20261111)
    shared = ''.join(rng.choice('ACGT') for _ in range(1000))
    other = ''.join(rng.choice('ACGT') for _ in range(1000))
    different = other[:500] + {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[other[500]] + other[501:]
    for copies in (1, 20):
        project = tmp_path / f'project_{copies}'
        project.mkdir()
        for i in range(copies):
            (project / f'A_{i}.fasta').write_text(f'>shared_A{i}\n{shared}\n>other_A{i}\n{other}\n')
        (project / 'B.fasta').write_text(f'>shared_B\n{shared}\n>other_B\n{different}\n')
        (project / 'subset.fasta').write_text(f'>subset\n{shared}\n')
        _, result = scan_cli(project, tmp_path / f'audit_{copies}')
        row = next(x for x in result['attributions'] if x['relpath'] == 'subset.fasta')
        attribution = row['attribution']
        assert len(result['graph']['versions']) == copies + 1
        assert attribution['status'] == 'undecided'
        assert len(attribution['best']) == copies + 1
        assert attribution['log10_bayes_factor'] == 0
        assert sorted(attribution['content_class_attribution']['posterior'].values()) == pytest.approx([0.5, 0.5])
        assert attribution['content_class_attribution']['status'] == 'undecided'
