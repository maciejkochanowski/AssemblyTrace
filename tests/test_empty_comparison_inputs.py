"""Public comparison contracts: invalid input never replaces an output."""
import gzip
import pytest
from assemblytrace.change import compare_changes, parse_cs_paf
from assemblytrace.cli import cli_entry


@pytest.mark.parametrize('kind', ['zero', 'whitespace', 'gzip', 'header', 'corrupt_gzip'])
@pytest.mark.parametrize('side', ['before', 'after', 'both'])
@pytest.mark.parametrize('mode', ['changes', 'paf-changes'])
def test_invalid_fasta_rejected_by_api_and_cli(tmp_path, capsys, kind, side, mode):
    before, after = tmp_path/'before.fa', tmp_path/'after.fa'
    before.write_text('>ctg\nACGT\n'); after.write_text('>ctg\nACGT\n')
    bad = tmp_path/('bad.fa.gz' if 'gzip' in kind else 'bad.fa')
    content = {'zero': b'', 'whitespace': b' \n\t\n', 'gzip': gzip.compress(b''),
               'header': b'>ctg\n', 'corrupt_gzip': b'\x1f\x8b\x08'}[kind]
    bad.write_bytes(content)
    if side in ('before', 'both'): before = bad
    if side in ('after', 'both'): after = bad
    paf = tmp_path/'a.paf'
    paf.write_text('ctg\t4\t0\t4\t+\tctg\t4\t0\t4\t4\t4\t60\tcs:Z:=ACGT\n')
    match = 'No FASTA records' if kind in ('zero','whitespace','gzip') else None
    with pytest.raises((ValueError, EOFError, OSError), match=match):
        if mode == 'changes': compare_changes(before, after)
        else: parse_cs_paf(paf, before=before, after=after)
    args = ([mode, str(before), str(after)] if mode == 'changes' else
            [mode, str(paf), '--before', str(before), '--after', str(after)])
    output = tmp_path/'report.json'
    for old in (None, b'{"previous":true}\n'):
        if old is not None: output.write_bytes(old)
        assert cli_entry(args+['--output',str(output)]) == 2
        err = capsys.readouterr().err
        assert 'Traceback' not in err
        if old is None: assert not output.exists()
        else:
            assert output.read_bytes() == old
            assert 'previous or incomplete result' in err


def test_valid_unchanged_and_paf_without_references(tmp_path):
    fa=tmp_path/'a.fa'; fa.write_text('>ctg\nACGT\n')
    assert compare_changes(fa,fa)['variants'] == []
    assert compare_changes(fa,fa)['unchanged_contigs'] == 1
    paf=tmp_path/'a.paf'
    paf.write_text('ctg\t4\t0\t4\t+\tctg\t4\t0\t4\t4\t4\t60\tcs:Z:=ACGT\n')
    assert parse_cs_paf(paf)['variants'] == []
    assert parse_cs_paf(paf,before=fa,after=fa)['variants'] == []
