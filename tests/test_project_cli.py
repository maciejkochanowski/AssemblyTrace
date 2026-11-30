"""CLI contracts of the project layer: scan, verify, diff, seqcol and VCF input."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

from assemblytrace.cli import main, cli_entry
from assemblytrace.variant_input import load_variants

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope='module')
def example(tmp_path_factory):
    out = tmp_path_factory.mktemp('example')
    subprocess.run([sys.executable, str(ROOT / 'validation' / 'make_example_project.py'), str(out)], check=True)
    return out


def test_scan_cli_exit_codes_and_outputs(example, tmp_path, capsys):
    rc = main(['scan', str(example), '--out-dir', str(tmp_path / 'a'), '--quiet'])
    out = capsys.readouterr().out
    assert rc == 2                                   # the annotation belongs to the draft, not the latest version
    summary = json.loads(out.strip().splitlines()[-1])
    assert summary['status'] == 'fail' and summary['versions'] == 3
    for name in ('scan.json', 'report.html', 'attribution.tsv', 'events.tsv', 'prov.json', 'assemblytrace-ro-crate-metadata.json', 'assemblytrace.lock.json'):
        assert (tmp_path / 'a' / name).is_file()
    prov = json.loads((tmp_path / 'a' / 'prov.json').read_text())
    assert any(v.get('prov:type') == 'at:InferredVersionTransition' for v in prov['activity'].values())
    assert any(d.get('at:inferred') and 'prov:activity' not in d for d in prov['wasDerivedFrom'].values())
    assert prov['specializationOf']
    try:
        import prov.model
    except ImportError:
        pass
    else:                                            # the document loads as valid PROV-JSON
        doc = prov.model.ProvDocument.deserialize(content=(tmp_path / 'a' / 'prov.json').read_text(), format='json')
        assert doc.get_records()


def _read_fasta(path):
    seqs, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}




def test_verify_cli(example, tmp_path, capsys):
    assert main(['scan', str(example), '--out-dir', str(tmp_path / 'a'), '--quiet']) == 2
    capsys.readouterr()
    assert main(['verify', str(example), '--lock', str(tmp_path / 'a' / 'assemblytrace.lock.json')]) == 0
    (example / 'reads' / 'calls.vcf').write_text((example / 'reads' / 'calls.vcf').read_text() + '# touched\n')
    assert main(['verify', str(example), '--lock', str(tmp_path / 'a' / 'assemblytrace.lock.json')]) == 2
    assert cli_entry(['verify', str(example), '--lock', str(tmp_path / 'missing.json')]) == 2


def test_diff_and_seqcol_cli(example, tmp_path, capsys):
    a = example / 'assembly' / 'draft.fasta'; b = example / 'assembly' / 'polished.fa.gz'
    assert main(['diff', str(a), str(b), '--output', str(tmp_path / 'd.json')]) == 0
    d = json.loads((tmp_path / 'd.json').read_text())
    assert sum(d['event_counts'].values()) == 20 and d['comparison']['relation']['kind'] == 'shared_names_length_changes'
    assert len(d['panel']) == len(d['events']) and all(r['kmers_a'] or r['kmers_b'] for r in d['panel'])
    assert main(['diff', str(a), str(b), '--no-kmers', '--output', str(tmp_path / 'e.json')]) == 0
    assert json.loads((tmp_path / 'e.json').read_text())['panel'] == []
    assert main(['seqcol', str(a), '--level', '2']) == 0
    s = json.loads(capsys.readouterr().out)
    assert len(s['seqcol_digest']) == 32 and s['level2']['names'] == ['ctg1', 'ctg2', 'ctg3']


def test_vcf_input_conversion(tmp_path):
    vcf = tmp_path / 'x.vcf'
    vcf.write_text('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                   'c\t10\t.\tA\tG\t.\t.\t.\n'            # SNV
                   'c\t20\t.\tA\tAT\t.\t.\t.\n'           # insertion after base 20
                   'c\t30\t.\tAC\tA\t.\t.\t.\n'           # deletion of base 31
                   'c\t40\t.\tA\tG,T\t.\t.\t.\n'          # multi-allelic
                   'c\t50\t.\tA\t<DEL>\t.\t.\t.\n'        # symbolic
                   'c\t60\t.\tAC\tGT\t.\t.\t.\n')          # complex
    v = load_variants(vcf)
    assert [(x['type'], x['ref_pos'], x['ref'], x['alt']) for x in v] == [
        ('SNV', 10, 'A', 'G'), ('INS', 20, '', 'T'), ('DEL', 31, 'C', ''), ('SNV', 40, 'A', 'G'), ('SNV', 40, 'A', 'T'),
        ('VCF_SYMBOLIC', 50, 'A', '<DEL>'), ('COMPLEX', 60, 'AC', 'GT')]
    (tmp_path / 'r.fa').write_text('>c\n' + 'ACGTTGCA' * 10 + '\n')
    assert main(['normalize-indels', str(vcf), '--reference', str(tmp_path / 'r.fa'), '--output', str(tmp_path / 'n.json')]) == 0
    n = json.loads((tmp_path / 'n.json').read_text())
    assert len(n['variants']) == 7
