"""Optional annotations enrich variants without replacing comparison evidence."""
import json

import pytest

from assemblytrace.cli import main


def write(root, name, content):
    path = root / name
    path.write_text(content, encoding='utf-8')
    return str(path)


@pytest.mark.parametrize(('before_text', 'after_text'), [
    ('>old\nAACCGT\n', '>renamed\nAACCGT\n'),
    ('>same\nAACCGT\n', '>same\nACGGTT\n'),
    ('>a\nAACCGT\n>b\nAACCGT\n', '>x\nAACCGT\n>y\nAACCGT\n'),
    ('>same\nAACCGT\n', '>same\nAATCGT\n'),
])
def test_changes_gff_preserves_base_metadata(tmp_path, capsys, before_text, after_text):
    before = write(tmp_path, 'before.fa', before_text)
    after = write(tmp_path, 'after.fa', after_text)
    gff = write(tmp_path, 'features.gff3', 'same\t.\tCDS\t1\t6\t.\t+\t0\tID=cds\n')
    assert main(['changes', before, after]) == 0
    base = json.loads(capsys.readouterr().out)
    assert main(['changes', before, after, '--gff', gff]) == 0
    annotated = json.loads(capsys.readouterr().out)
    assert {key: annotated[key] for key in base if key != 'variants'} == {
        key: value for key, value in base.items() if key != 'variants'}
    assert len(annotated['variants']) == len(base['variants'])
    for original, enriched in zip(base['variants'], annotated['variants']):
        assert original.items() <= enriched.items()
        assert 'coding_context' in enriched
    assert 'transcript-specific' in annotated['annotation_limitations']


def test_paf_gff_preserves_sequence_validation_and_unresolved(tmp_path, capsys):
    before = write(tmp_path, 'before.fa', '>ref\nAACCGT\n')
    after = write(tmp_path, 'after.fa', '>query\nAATCGT\n')
    paf = write(tmp_path, 'comparison.paf',
                'query\t6\t0\t6\t+\tref\t6\t0\t6\t5\t6\t60\ttp:A:P\tcs:Z::2*ct:3\n'
                'low\t6\t0\t6\t+\tref\t6\t0\t6\t6\t6\t0\tcs:Z::6\n')
    gff = write(tmp_path, 'features.gff3', 'ref\t.\tCDS\t1\t6\t.\t+\t0\tID=cds\n')
    args = ['paf-changes', paf, '--before', before, '--after', after]
    assert main(args) == 0
    base = json.loads(capsys.readouterr().out)
    assert base['variants'] and base['unresolved']
    assert main(args + ['--gff', gff]) == 0
    annotated = json.loads(capsys.readouterr().out)
    assert {key: annotated[key] for key in base if key != 'variants'} == {
        key: value for key, value in base.items() if key != 'variants'}
    assert annotated['sequence_validation'] == 'both_fastas'
    assert annotated['variants'][0]['sequence_verification'] == 'both_fastas'
    assert base['variants'][0].items() <= annotated['variants'][0].items()
    assert 'transcript-specific' in annotated['annotation_limitations']
