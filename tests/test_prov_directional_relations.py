"""A PROV transition describes parent-to-child comparisons in either pair order."""
import json
import os
import random

import pytest

from assemblytrace import seqcol
from assemblytrace.project import run_project


def scan_transition(tmp_path, parent_text, child_text, parent_earlier):
    project, out = tmp_path / 'project', tmp_path / 'audit'
    project.mkdir()
    parent, child = project / 'parent.fa', project / 'child.fa'
    parent.write_text(parent_text)
    child.write_text(child_text)
    parent_time, child_time = (1000, 5000) if parent_earlier else (5000, 1000)
    os.utime(parent, (parent_time, parent_time))
    os.utime(child, (child_time, child_time))
    (project / 'run.sh').write_text('medaka_consensus -i reads.fq -d parent.fa -o child.fa\n')
    result = run_project(project, out, quiet=True)
    ids = {v['files'][0]: v['id'] for v in result['graph']['versions']}
    assert next(v for v in result['graph']['versions'] if v['id'] == ids['child.fa'])['parent'] == ids['parent.fa']
    prov = json.loads((out / 'prov.json').read_text())
    activity = prov['activity'][f'at:transition/{ids["parent.fa"]}_to_{ids["child.fa"]}']
    expected_relation = seqcol.compare(seqcol.level2(parent), seqcol.level2(child))['relation']['kind']
    assert activity['at:relation'] == expected_relation
    return activity


@pytest.mark.parametrize('parent_earlier', [False, True])
@pytest.mark.parametrize('parent_has_extra', [False, True])
def test_subset_superset_relation_follows_recorded_parent_direction(tmp_path, parent_has_extra, parent_earlier):
    rng = random.Random(814)
    sequence = ''.join(rng.choices('ACGT', k=1000))
    single = f'>ctg\n{sequence}\n'
    # Unique names with repeated content preserve a true multiplicity difference.
    doubled = single + f'>duplicate_copy\n{sequence}\n'
    parent, child = (doubled, single) if parent_has_extra else (single, doubled)
    activity = scan_transition(tmp_path, parent, child, parent_earlier)
    assert activity['at:relation'] == ('superset_of_b' if parent_has_extra else 'subset_of_b')


@pytest.mark.parametrize('parent_earlier', [False, True])
@pytest.mark.parametrize('operation', ['insert', 'delete'])
def test_indel_event_counts_keep_parent_direction(tmp_path, operation, parent_earlier):
    rng = random.Random(814)
    sequence = ''.join(rng.choices('ACGT', k=1000))
    child = sequence[:400] + 'A' + sequence[400:] if operation == 'insert' else sequence[:400] + sequence[401:]
    activity = scan_transition(tmp_path, f'>ctg\n{sequence}\n', f'>ctg\n{child}\n', parent_earlier)
    assert activity['at:events_by_type_INS'] == int(operation == 'insert')
    assert activity['at:events_by_type_DEL'] == int(operation == 'delete')
