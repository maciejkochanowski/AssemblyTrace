"""The scan report (report.html): plain-language sections, escaping, provenance and self-containment."""
import json
import re
import shutil
from pathlib import Path

import pytest

from assemblytrace.cli import main
from assemblytrace.project import assess, run_project
from assemblytrace.report import render

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'
EVIL = '<script>x</script>.fa'


def _example_project(root):
    root.mkdir(parents=True)
    for p in EXAMPLES.iterdir():
        if p.is_file():
            shutil.copy(p, root / p.name)
    return root


@pytest.fixture(scope='module')
def scanned(tmp_path_factory):
    base = tmp_path_factory.mktemp('report')
    project = _example_project(base / 'demo_project')
    out = base / 'audit'
    assert main(['scan', str(project), '--out-dir', str(out), '--quiet']) == 0
    result = json.loads((out / 'scan.json').read_text(encoding='utf-8'))
    return project, out, result, (out / 'report.html').read_text(encoding='utf-8')


def test_required_sections_are_present(scanned):
    _, _, result, page = scanned
    for anchor in ('result', 'numbers', 'findings', 'versions', 'differences', 'files', 'technical', 'provenance',
                   'glossary'):
        assert f'id="{anchor}"' in page
    for heading in ('What to do next', 'Key numbers', 'Findings and what to do', 'Assembly versions',
                    'Differences between versions', 'Which version each file was made from', 'Technical details',
                    'Provenance of this report', 'Glossary'):
        assert heading in page
    assert f'<span class="label">{result["verdict"]["status"].upper()}</span>' in page
    for column in ('Version', 'File name(s)', 'Total length', 'Sequences', 'seqcol digest', 'Made from', 'Role',
                   'File', 'Type', 'Strength of evidence', 'Status', 'Why'):
        assert f'<th scope="col">{column}</th>' in page or f'<th scope="col" class="num">{column}</th>' in page
    assert '<thead>' in page and '<th scope="row"' in page
    # the provenance section collapses without scripts; the technical tables keep their earlier headings
    assert re.search(r'<section id="provenance"[^>]*><details>', page)
    assert 'Attribution of artefacts to versions' in page and 'Integrity' in page and 'Declared' in page
    latest = result['graph']['latest']
    assert f'Latest version: {latest}' in page
    for v in result['graph']['versions']:
        assert v['digest'] in page                        # the full digest is available beside the short one


def test_findings_are_grouped_with_an_action_each(scanned):
    _, _, result, page = scanned
    found = assess(result['graph'], result['attributions'], result['control'])
    assert [i['text'] for i in found['items']] == result['verdict']['findings']
    assert found['status'] == result['verdict']['status']
    assert all(i['severity'] in ('fail', 'review', 'info') and i['action'] for i in found['items'])
    assert page.count('<strong>What to do:</strong>') == len(result['verdict']['findings'])
    for severity, heading in (('fail', 'Problems ('), ('review', 'Needs review ('), ('info', 'Notes (')):
        assert (heading in page) == any(i['severity'] == severity for i in found['items'])
    assert '<code>--latest FILE</code>' in page          # the ambiguous release is answered with a concrete option


def test_run_identity_and_command_line(scanned):
    project, out, result, page = scanned
    assert result['run_id'] in page and result['created_utc'] in page
    assert 'AssemblyTrace ' + result['source']['version'] in page
    assert '--out-dir' in page and str(out) in page        # the command line of this run
    for a in result['scan']['artefacts']:
        if a.get('sha256'):
            assert a['sha256'] in page                     # input file hashes in the provenance section


def test_report_is_self_contained(scanned):
    page = scanned[3]
    assert not re.search(r'''(?:src|href|action|poster|data)\s*=\s*["']?\s*(?:https?:)?//''', page, re.I)
    assert not re.search(r'@import|url\(\s*["\']?\s*(?:https?:)?//', page, re.I)
    lower = page.lower()
    assert '<script' not in lower and '<link' not in lower and '<iframe' not in lower
    assert '\u00b7' not in page                            # no middle-dot separators
    assert '@media print' in page and re.search(r'prefers-color-scheme:\s*dark', page)
    assert '<meta name="viewport"' in page


def test_every_status_word_used_is_in_the_glossary(scanned):
    page = scanned[3]
    glossary = page[page.index('id="glossary"'):]
    terms = set(re.findall(r'<dt>([^<]+)</dt>', glossary))
    badges = set(re.findall(r'<span class="badge t-[a-z]+">([^<]+)</span>', page))
    assert badges and badges <= terms
    assert {'PASS', 'REVIEW', 'FAIL'} <= terms


def test_values_from_inputs_are_escaped(scanned):
    """A hostile file, contig, path or finding text is shown as text and never as markup."""
    _, _, result, _ = scanned
    r = json.loads(json.dumps(result))
    evil_path = f'/data/{EVIL}'
    r['project'] = evil_path
    r['graph']['versions'][0]['files'][0] = EVIL
    r['attributions'][0]['relpath'] = EVIL
    r['attributions'][0]['detail'] = {'contig': '<img src=x onerror=alert(1)>'}
    r['verdict']['findings'].append(f'{EVIL}: <b>bold</b> claim')
    r['scan']['artefacts'][0]['relpath'] = EVIL
    page = render(r, command=['assemblytrace', 'scan', evil_path, '--out-dir', '"><svg onload=alert(1)>'])
    assert '<script' not in page.lower()
    assert '<img src=x' not in page and '<svg onload' not in page and '<b>bold</b>' not in page
    assert '&lt;script&gt;x&lt;/script&gt;.fa' in page
    assert '&lt;img src=x onerror=alert(1)&gt;' in page


def test_hostile_file_name_scanned_end_to_end(tmp_path):
    project = _example_project(tmp_path / 'p')
    try:                                                   # relative path '<script>x</script>.fa': a folder and a file
        (project / EVIL).parent.mkdir()
        shutil.copy(project / 'assembly_after.fa', project / EVIL)
    except OSError:                                        # Windows does not allow < and > in file names
        pytest.skip('file system rejects the name')
    out = tmp_path / 'audit'
    result = run_project(project, out, quiet=True)
    assert any(EVIL in v['files'] for v in result['graph']['versions'])
    page = (out / 'report.html').read_text(encoding='utf-8')
    assert '<script' not in page.lower()
    assert '&lt;script&gt;x&lt;/script&gt;.fa' in page


def test_project_without_assembly_gives_plain_advice(tmp_path):
    project = tmp_path / 'p'
    project.mkdir()
    (project / 'genes.gff3').write_text('##gff-version 3\nc\t.\tgene\t1\t9\t.\t+\t.\tID=g1\n', encoding='utf-8')
    out = tmp_path / 'audit'
    result = run_project(project, out, quiet=True)
    assert result['verdict']['status'] == 'fail' and result['verdict']['findings'] == []
    page = (out / 'report.html').read_text(encoding='utf-8')
    assert '<span class="label">FAIL</span>' in page
    assert 'No assembly FASTA file was found' in page
    assert 'Not recorded: the scan was started from Python' in page
    assert result['run_id'] in page and result['created_utc'] in page
