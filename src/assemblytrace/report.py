"""Single-file HTML report for a project scan.

The page is written for the people who make and use the data, most of whom do not program: a verdict in
plain language with what to do next, key counts, the findings with a suggested action each, the assembly
versions, the differences between them and the version each file was made from. Technical detail, the
provenance of the run and a glossary of the status words follow.

The file is self-contained: inline CSS, no scripts, fonts or other network resources. Collapsing uses
<details>, so it works with JavaScript disabled; it prints cleanly and follows the reader's light or dark
colour scheme. Every value that comes from the project (file names, contig names, paths, command lines,
workflow records) is HTML-escaped. Everything shown is taken from the scan result: the report counts and
formats, it computes no new evidence.
"""
from __future__ import annotations

import html
import json
import shlex
from pathlib import PurePosixPath

CODE = '\0'                 # marks a command inside a suggested action (project.assess); never in a path

CSS = """
:root{color-scheme:light dark;--bg:#fff;--fg:#1a1a1a;--muted:#4f5459;--line:#d3d7db;--head:#eef1f3;--card:#f6f7f8;
--link:#0b57a4;--code:#eceff1;--ok-bg:#dcf2e1;--ok-fg:#0b4a1c;--ok-line:#2e7d43;--rev-bg:#fff0c4;--rev-fg:#4f3800;
--rev-line:#9a7300;--bad-bg:#fbdada;--bad-fg:#6f0c0c;--bad-line:#b42323;--neu-bg:#e9ecef;--neu-fg:#2b3035;--neu-line:#6c757d}
@media screen and (prefers-color-scheme:dark){:root{--bg:#141618;--fg:#e6e8ea;--muted:#b3b9bf;--line:#3a3f44;
--head:#202427;--card:#1b1e21;--link:#8ab8f0;--code:#262a2e;--ok-bg:#153a21;--ok-fg:#c6eed2;--ok-line:#62c483;
--rev-bg:#3b2f0a;--rev-fg:#ffe7a6;--rev-line:#dcae2f;--bad-bg:#4a1616;--bad-fg:#ffd5d5;--bad-line:#ff8080;
--neu-bg:#2a2e33;--neu-fg:#dfe3e7;--neu-line:#9aa3ab}}
*{box-sizing:border-box}
html{background:var(--bg)}
body{font:16px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,"Helvetica Neue",Arial,sans-serif;color:var(--fg);
background:var(--bg);max-width:1180px;margin:0 auto;padding:1.5rem 16px 3rem}
h1{font-size:1.75rem;line-height:1.25;margin:.2rem 0 .4rem}
h2{font-size:1.3rem;margin:2.2rem 0 .7rem;padding-bottom:.3rem;border-bottom:2px solid var(--line)}
h3{font-size:1.08rem;margin:1.4rem 0 .5rem}
p{margin:.45rem 0}
a{color:var(--link)}
code{font:.9em/1.4 ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;background:var(--code);padding:.05rem .3rem;
border-radius:3px;overflow-wrap:anywhere}
.eyebrow{margin:0;color:var(--muted);font-size:.9rem;font-weight:600;letter-spacing:.04em;text-transform:uppercase}
.meta{color:var(--muted);font-size:.92rem;overflow-wrap:anywhere}
.muted{color:var(--muted)}.small{font-size:.88rem}
nav.toc{margin:1rem 0 0;font-size:.92rem}
nav.toc ul{list-style:none;padding:0;margin:0;display:flex;flex-wrap:wrap;gap:.3rem 1rem}
.verdict{margin:1.2rem 0 0;padding:1rem 1.25rem 1.1rem;border:2px solid;border-left-width:12px;border-radius:6px}
.verdict h2{margin:0 0 .4rem;border:0;padding:0;font-size:1.2rem;display:flex;flex-wrap:wrap;align-items:center;gap:.6rem}
.verdict .label{display:inline-block;font-size:1.45rem;font-weight:800;letter-spacing:.06em;padding:.05rem .7rem;
border:3px solid currentColor;border-radius:4px}
.verdict .meaning{font-size:1.08rem;font-weight:600;margin:.3rem 0 .6rem}
.verdict h3{margin:.8rem 0 .3rem;font-size:1rem}
.verdict ol{margin:.2rem 0 0;padding-left:1.4rem}.verdict li{margin:.25rem 0}
.v-pass{background:var(--ok-bg);color:var(--ok-fg);border-color:var(--ok-line)}
.v-review{background:var(--rev-bg);color:var(--rev-fg);border-color:var(--rev-line)}
.v-review .label{border-style:dashed}
.v-fail{background:var(--bad-bg);color:var(--bad-fg);border-color:var(--bad-line)}
.v-fail .label{border-style:double;border-width:5px}
.verdict code{background:transparent;border:1px solid currentColor}
dl.counts{display:grid;grid-template-columns:repeat(auto-fill,minmax(170px,1fr));gap:.6rem;margin:.5rem 0}
dl.counts>div{background:var(--card);border:1px solid var(--line);border-radius:6px;padding:.55rem .75rem}
dl.counts dt{font-size:.85rem;color:var(--muted)}
dl.counts dd{margin:0;font-size:1.45rem;font-weight:700;font-variant-numeric:tabular-nums}
.badge{display:inline-block;padding:.05rem .45rem;border:1px solid;border-radius:3px;font-weight:700;font-size:.84rem;
line-height:1.45;white-space:nowrap}
.t-ok{background:var(--ok-bg);color:var(--ok-fg);border-color:var(--ok-line)}
.t-review{background:var(--rev-bg);color:var(--rev-fg);border-color:var(--rev-line);border-style:dashed;border-width:2px}
.t-problem{background:var(--bad-bg);color:var(--bad-fg);border-color:var(--bad-line);border-style:double;border-width:3px}
.t-neutral{background:var(--neu-bg);color:var(--neu-fg);border-color:var(--neu-line);border-style:dotted;border-width:2px}
.table-wrap{overflow-x:auto;margin:.5rem 0 1rem;border:1px solid var(--line);border-radius:6px}
table{border-collapse:collapse;width:100%;font-size:.92rem}
caption{text-align:left;padding:.5rem .6rem;color:var(--muted);font-size:.88rem}
th,td{padding:.45rem .6rem;border-bottom:1px solid var(--line);text-align:left;vertical-align:top}
thead th{background:var(--head);font-weight:700;white-space:nowrap}
tbody th{font-weight:600}
tbody tr:last-child>*{border-bottom:0}
td.num,th.num{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
.path{overflow-wrap:break-word;min-width:10rem}
details.digest>summary{white-space:nowrap}
tr.r-problem>th:first-child{box-shadow:inset 6px 0 0 var(--bad-line)}
tr.r-review>th:first-child{box-shadow:inset 6px 0 0 var(--rev-line)}
.matrix td{text-align:center}.matrix td.best{background:var(--ok-bg);color:var(--ok-fg);font-weight:700}
.matrix td.miss{color:var(--muted)}
ul.findings{list-style:none;padding:0;margin:.4rem 0 1rem}
ul.findings li{border:1px solid var(--line);border-left-width:6px;border-radius:5px;padding:.55rem .8rem;margin:.45rem 0;
background:var(--card)}
ul.findings li.f-fail{border-left-color:var(--bad-line);border-left-style:double;border-left-width:8px}
ul.findings li.f-review{border-left-color:var(--rev-line);border-left-style:dashed}
ul.findings li.f-info{border-left-color:var(--neu-line);border-left-style:dotted}
.finding-text{overflow-wrap:anywhere}
.action{margin:.35rem 0 0}
ul.legend{list-style:none;padding:0;margin:.4rem 0;display:grid;grid-template-columns:repeat(auto-fill,minmax(260px,1fr));
gap:.35rem .9rem;font-size:.9rem}
details{margin:.5rem 0}
details>summary{cursor:pointer;color:var(--link)}
details>summary>h2,details>summary>h3{display:inline;color:var(--fg)}
details.block{border:1px solid var(--line);border-radius:6px;padding:.4rem .8rem;margin:.6rem 0}
details.block[open]{padding-bottom:.6rem}
details.block>summary{padding:.2rem 0}
details.block>summary>h3{font-size:1rem}
details.digest{margin:0}details.digest>summary{color:inherit}
section#provenance{margin-top:2.2rem;border-top:2px solid var(--line);padding-top:.6rem}
section#provenance>details>summary>h2{border:0;font-size:1.3rem}
dl.facts{display:grid;grid-template-columns:max-content 1fr;gap:.3rem 1rem;margin:.6rem 0}
dl.facts dt{font-weight:600}dl.facts dd{margin:0;overflow-wrap:anywhere}
dl.glossary dt{font-weight:700;margin-top:.55rem}dl.glossary dd{margin:.1rem 0 0 1.2rem}
.graph-wrap{overflow-x:auto;margin:.4rem 0}
svg.graph text{font:12px system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;fill:var(--fg)}
svg.graph .node{fill:var(--card);stroke:var(--link);stroke-width:1.5}
svg.graph .node.latest{stroke-width:3.5}
svg.graph .edge{fill:none;stroke:var(--muted);stroke-width:1.6}
svg.graph .edge.same{stroke-dasharray:5 4}
svg.graph .arrow{fill:var(--muted)}
footer{margin-top:2.5rem;padding-top:.6rem;border-top:1px solid var(--line);color:var(--muted);font-size:.88rem}
@media (max-width:640px){body{font-size:15px;padding-top:1rem}h1{font-size:1.4rem}.verdict{padding:.8rem .9rem;border-left-width:8px}
dl.facts{grid-template-columns:1fr}dl.facts dd{margin-bottom:.4rem}th,td{padding:.4rem .45rem}}
@media print{
:root{--bg:#fff;--fg:#000;--muted:#333;--line:#999;--head:#e8e8e8;--card:#fff;--link:#000;--code:#f1f1f1}
body{max-width:none;padding:0;font-size:10.5pt}
nav.toc{display:none}
*{-webkit-print-color-adjust:exact;print-color-adjust:exact}
h2,h3{break-after:avoid}
tr,li,.verdict,dl.counts>div,svg{break-inside:avoid}
.table-wrap,.graph-wrap{overflow:visible;border:0}
table{font-size:9pt}
thead{display:table-header-group}
a{color:inherit;text-decoration:none}
details>summary{list-style:none;color:var(--fg)}
details>summary::-webkit-details-marker{display:none}
details.digest::details-content{content-visibility:visible}
}
"""

KIND_NAMES = {
    'gff': 'Annotation (GFF/GTF)', 'genbank': 'Annotation (GenBank)', 'ncbi_tbl': 'Annotation (NCBI table)',
    'bed': 'Regions (BED)', 'protein': 'Proteins (FASTA)', 'cds_fasta': 'Coding sequences (FASTA)',
    'assembly_subset': 'Part of an assembly (FASTA)', 'interproscan': 'Protein domains (InterProScan)',
    'vcf': 'Variants (VCF)', 'bcf': 'Variants (BCF)', 'bam': 'Alignment (BAM)', 'cram': 'Alignment (CRAM)',
    'sam': 'Alignment (SAM)', 'paf': 'Alignment (PAF)', 'chain': 'Alignment (chain)', 'delta': 'Alignment (MUMmer delta)',
    'agp': 'Scaffolding (AGP)', 'pairs': 'Hi-C contacts (pairs)', 'bigwig': 'Coverage (bigWig)',
    'bedgraph': 'Coverage (bedGraph)', 'fai': 'FASTA index (.fai)', 'dict': 'Sequence dictionary (.dict)',
    'bwa_index': 'BWA index', 'mmi': 'minimap2 index', 'star_index': 'STAR index', 'gfa': 'Assembly graph (GFA)',
    'assembly_info': 'Assembly information', 'repeatmasker_out': 'Repeats (RepeatMasker)',
    'repeatmasker_tbl': 'Repeat summary (RepeatMasker)', 'busco': 'BUSCO summary', 'busco_table': 'BUSCO table',
    'quast': 'QUAST report', 'merqury': 'Merqury report', 'contig_table': 'Per-contig table',
    'fastq': 'Raw reads (FASTQ)', 'reads_fasta': 'Raw reads (FASTA)', 'ubam': 'Unaligned reads (BAM)',
    'raw_signal': 'Raw signal', 'assembly': 'Assembly (FASTA)',
}

# What each evidence group compares, as a short noun phrase.
GROUP_WORDS = {
    'header': 'contig names and lengths',
    'coordinates': 'feature positions',
    'ref_alleles': 'reference bases in the variant records',
    'md_bases': 'reference bases in the alignments (MD tags)',
    'proteins': 'protein sequences',
    'metrics': 'summary numbers such as total length',
    'cds_frame': 'intact gene models',
    'cds_fit': 'fit of the gene models',
    'label': "a version's file name in a command or report",
    'sequences': 'the sequences themselves',
    'digests': 'sequence checksums',
}

STRENGTH = {'decisive': 'decisive', 'very_strong': 'very strong', 'strong': 'strong', 'substantial': 'substantial',
            'weak': 'weak', 'undecided': 'tie', 'no_evidence': 'none', 'not_version_bound': 'not applicable',
            'matches_no_version': 'against every version', 'inconsistent_with_every_version': 'against every version',
            'conflicting_evidence': 'mixed'}

RELATION = {
    'identical': 'identical',
    'renamed': 'same sequences; contigs renamed',
    'reordered': 'same sequences; contigs in another order',
    'renamed_reordered': 'same sequences; contigs renamed and reordered',
    'identical_sequences_order_and_names': 'same sequences, names and order',
    'subset_of_b': 'every sequence of {a} is also in {b}, which has more',
    'superset_of_b': '{a} has every sequence of {b}, and more',
    'shared_coordinates_substitutions': 'same contig names and lengths; some bases differ',
    'shared_names_length_changes': 'same contig names; some contig lengths differ',
    'divergent': 'different contig names or sequences',
}

LATEST_WHY = {
    'declared': 'It was declared as the release with --latest.',
    'recorded': 'It is the last version in the lineage that the workflow records (scripts, logs, file headers) describe.',
    'single': 'It is the only assembly version in the project.',
}
LATEST_ROLE = {'declared': 'declared with --latest', 'recorded': 'end of the recorded lineage',
               'single': 'only version', 'ambiguous': 'newest file; not certain'}

VERDICT = {
    'pass': ('PASS', 'All files are intact, every file made from an assembly fits a version, and nothing contradicts '
                     'the latest assembly or the workflow records.'),
    'review': ('REVIEW', 'Nothing is clearly broken, but some questions could not be settled from the files alone; '
                         'a person should check the points below before the data are used or released.'),
    'fail': ('FAIL', 'At least one file is damaged, out of date or contradicts what the workflow records say; fix '
                     'the problems below before the data are used or released.'),
}
SEVERITY = {'fail': ('Problem', 'Problems', 't-problem', 'They make the result FAIL and must be fixed.'),
            'review': ('Needs review', 'Needs review', 't-review', 'They make the result REVIEW; a person should check them.'),
            'info': ('Note', 'Notes', 't-neutral', 'For information; no action is needed unless something is unexpected.'),
            'unknown': ('Finding', 'Findings', 't-neutral', '')}

GLOSSARY = [
    ('PASS', 'Every check succeeded; nothing needs fixing.'),
    ('REVIEW', 'Nothing is clearly wrong, but some questions could not be settled from the files alone; a person '
               'should check them.'),
    ('FAIL', 'At least one file is damaged, out of date or contradicts its records; it must be fixed.'),
    ('Problem', 'A finding that makes the result FAIL.'),
    ('Needs review', 'A finding that makes the result REVIEW, unless there are also problems.'),
    ('Note', 'Information only; it does not change the result.'),
    ('Fits the latest version', 'The file was made from the latest assembly version, or from a copy of it with the '
                                'same sequences.'),
    ('Other version', 'The file was made from an assembly version other than the latest.'),
    ('Undecided', 'The file fits two or more versions equally well, or favours one only weakly.'),
    ('No evidence', 'Nothing in the file differs between the versions, so it cannot be placed.'),
    ('Fits no version', 'The file was probably made from an assembly that is not in the project, or from a mix of '
                        'versions.'),
    ('Conflicting evidence', 'Different parts of the file point to different versions.'),
    ('Not tied to a version', 'Raw reads and similar files come from the sequencer, not from an assembly.'),
    ('decisive', 'Strength of evidence: the best version is favoured at least 100 to 1 over the next (log10 Bayes '
                 'factor 2 or more).'),
    ('very strong', 'Strength of evidence: at least about 32 to 1 (log10 Bayes factor 1.5 or more).'),
    ('strong', 'Strength of evidence: at least 10 to 1 (log10 Bayes factor 1 or more).'),
    ('substantial', 'Strength of evidence: at least about 3 to 1 (log10 Bayes factor 0.5 or more). Files that '
                    'could only be compared by names, lengths or summary numbers are capped at this level, because '
                    'a version that is not in the project could share them.'),
    ('weak', 'Strength of evidence: less than about 3 to 1; treated as undecided.'),
    ('tie', 'Strength of evidence: two or more versions fit equally well.'),
    ('Latest version', 'The version the other files are checked against: the one declared with --latest, the end of '
                       'the lineage the workflow records, the only version, or, when nothing says, the newest file.'),
    ('seqcol digest', 'A GA4GH refget sequence-collection checksum of a whole assembly (names, lengths and '
                      'sequences). Files with the same digest hold the same version.'),
    ('Same sequences', 'Versions whose sequences are identical but whose contig names or order differ (a content class).'),
    ('error, warning, info', 'Severity of a file integrity check: errors make the result FAIL; warnings and '
                             'information do not.'),
    ('log10 BF', 'The base-10 logarithm of the Bayes factor between the best version and the next; 1 means 10 to 1.'),
]


class Raw(str):
    """HTML that is already safe; every other cell value is escaped."""


def _esc(x):
    return html.escape('' if x is None else str(x)).replace('\0', '\ufffd')


def _rich(text):
    """Escape a sentence; the parts between NUL marks are commands, shown as code."""
    parts = ('' if text is None else str(text)).split(CODE)
    return ''.join(f'<code>{_esc(p)}</code>' if i % 2 else _esc(p) for i, p in enumerate(parts))


def _cell(x):
    return x if isinstance(x, Raw) else _esc(x)


def _path(p):
    """An escaped path that may wrap after a slash, underscore or dot, never inside a word."""
    out = _esc(p)
    for ch in ('/', '_', '.'):
        out = out.replace(ch, ch + '<wbr>')
    return Raw(out)


def _num(n):
    return f'{n:,}' if isinstance(n, int) else _esc(n)


def _bp(n):
    if not isinstance(n, (int, float)):
        return ''
    for unit, size in (('Gb', 1e9), ('Mb', 1e6), ('kb', 1e3)):
        if n >= size:
            return f'{n / size:.2f} {unit}'
    return f'{n} bp'


def _join(words):
    words = [w for w in words if w]
    if len(words) < 2:
        return ''.join(words)
    return ', '.join(words[:-1]) + ' and ' + words[-1]


def _plural(n, one, many=None):
    return f'{n:,} {one if n == 1 else (many or one + "s")}'


def _table(head, rows, *, label, numeric=(), row_header=True, cls='', row_classes=None, caption=None):
    """A table in a scrolling wrapper; the first cell of each row is its header unless row_header is False."""
    out = [f'<div class="table-wrap" role="region" aria-label="{_esc(label)}" tabindex="0">'
           f'<table{f" class={chr(34)}{cls}{chr(34)}" if cls else ""}>']
    if caption:
        out.append(f'<caption>{_cell(caption)}</caption>')
    out.append('<thead><tr>' + ''.join(f'<th scope="col"{" class=" + chr(34) + "num" + chr(34) if i in numeric else ""}>'
                                         f'{_cell(h)}</th>' for i, h in enumerate(head)) + '</tr></thead><tbody>')
    for j, r in enumerate(rows):
        rc = (row_classes or {}).get(j)
        cells = []
        for i, c in enumerate(r):
            first = i == 0 and row_header
            klass = ' class="num"' if i in numeric else (' class="path"' if first else '')
            tag = 'th scope="row"' if first else 'td'
            cells.append(f'<{tag}{klass}>{_path(c) if first and not isinstance(c, Raw) else _cell(c)}</{tag.split()[0]}>')
        out.append(f'<tr{f" class={chr(34)}{rc}{chr(34)}" if rc else ""}>' + ''.join(cells) + '</tr>')
    out.append('</tbody></table></div>')
    return ''.join(out)


class _Context:
    def __init__(self, result, command):
        self.result = result
        self.command = command
        self.graph = result.get('graph') or {}
        self.versions = self.graph.get('versions') or []
        self.by_id = {v['id']: v for v in self.versions}
        self.cls = {v['id']: v.get('content_class') or v['id'] for v in self.versions}
        self.latest = self.graph.get('latest')
        self.latest_status = self.graph.get('latest_status')
        self.attributions = result.get('attributions') or []
        self.control = result.get('control') or {}
        self.verdict = result.get('verdict') or {}
        self.used = set()
        self.findings = _structured_findings(result)
        self.file_severity = {}
        rank = {'info': 0, 'unknown': 0, 'review': 1, 'fail': 2}
        for item in self.findings:
            for f in item['files']:
                if rank[item['severity']] > rank.get(self.file_severity.get(f), -1):
                    self.file_severity[f] = item['severity']

    def term(self, word):
        self.used.add(word)
        return word

    def same_as_latest(self, vid):
        return bool(self.latest) and self.cls.get(vid) == self.cls.get(self.latest)


def _structured_findings(result):
    """The verdict findings with their severity and suggested action, from the same logic that wrote them.

    When the result was made by another build and the texts differ, the findings are shown without severity.
    """
    texts = list((result.get('verdict') or {}).get('findings') or [])
    try:
        from .project import assess
        items = assess(result['graph'], result['attributions'], result.get('control') or {})['items']
    except Exception:              # a result saved by another build: show its findings as they are
        items = None
    if items is not None and [i['text'] for i in items] == texts:
        return items
    return [{'severity': 'unknown', 'text': t, 'action': None, 'step': None, 'files': []} for t in texts]


# ---------------------------------------------------------------------------------------------- per-file state

def _candidates(a):
    best = a.get('best')
    return best if isinstance(best, list) else [best] if best else []


def _file_state(ctx, row):
    """Plain label and colour tone of one attribution row."""
    a = row['attribution']
    st = a['status']
    if st == 'not_version_bound':
        label, tone = 'Not tied to a version', 'neutral'
    elif st == 'no_evidence':
        label, tone = 'No evidence', 'neutral'
    elif st in ('matches_no_version', 'inconsistent_with_every_version'):
        label, tone = 'Fits no version', 'neutral'
    elif st == 'conflicting_evidence':
        label, tone = 'Conflicting evidence', 'neutral'
    else:
        cands = _candidates(a)
        one_class = bool(cands) and all(ctx.cls.get(c) == ctx.cls.get(cands[0]) for c in cands)
        if not cands or st == 'weak' or not one_class:
            label, tone = 'Undecided', 'neutral'
        elif ctx.same_as_latest(cands[0]):
            label, tone = 'Fits the latest version', 'ok'
        else:
            label, tone = 'Other version', 'neutral'
    severity = ctx.file_severity.get(row['relpath']) or ctx.file_severity.get(row.get('file'))
    if severity == 'fail':
        tone = 'problem'
    elif severity == 'review':
        tone = 'review'
    return label, tone, severity


def _version_cell(ctx, a):
    cands = _candidates(a)
    if not cands:
        return 'none'
    if len(cands) == 1:
        return cands[0] + (' (latest)' if cands[0] == ctx.latest else '')
    if all(ctx.cls.get(c) == ctx.cls.get(cands[0]) for c in cands):
        return ' or '.join(cands) + ' (same sequences)'
    return 'undecided: ' + ' or '.join(cands)


def _reason(ctx, row, label, severity):
    a = row['attribution']
    st = a['status']
    detail = row.get('detail') or {}
    groups = [GROUP_WORDS.get(g, g.replace('_', ' ')) for g in sorted(a.get('evidence_counts') or {})]
    evidence = ('Evidence: ' + ', '.join(groups) + '.') if groups else ''
    out = []
    if detail.get('error'):
        out.append(f'Part of the file could not be read ({detail["error"]}).')
    if st == 'not_version_bound':
        out.append('Raw reads come from the sequencer, not from an assembly, so they belong to no version.')
    elif st == 'no_evidence':
        out.append('There is no assembly version to compare it with.' if not ctx.versions or
                   detail.get('reason') == 'no_candidate_versions'
                   else 'Nothing in the file differs between the versions, so it cannot be placed.')
    elif st == 'matches_no_version':
        out += ['It matches no version in the project, so it was probably made from a reference that is not kept here.',
                evidence]
    elif st == 'inconsistent_with_every_version':
        c = a.get('closest') or {}
        out.append(f'Closest is {c.get("version")}, but {c.get("inconsistent")} of {c.get("items")} items '
                   f'({GROUP_WORDS.get(c.get("group"), str(c.get("group")).replace("_", " "))}) do not fit it; it was '
                   'probably made from a version that is not in the project, or from a mix.')
    elif st == 'conflicting_evidence':
        parts = [f'{GROUP_WORDS.get(g, g)} point to {(a.get("groups") or {}).get(g, {}).get("best")}'
                 for g in a.get('conflicting_groups') or []]
        out.append('Different evidence points to different versions: ' + '; '.join(parts) + '.')
    else:
        cands = _candidates(a)
        if label == 'Undecided' and len(cands) > 1:
            out.append(f'{_join(cands)} fit equally well.')
        elif label == 'Undecided':
            out.append(f'{cands[0] if cands else "No version"} fits only slightly better; too little to decide.')
        elif len(cands) > 1:
            out.append(f'{_join(cands)} have the same sequences and fit equally well.')
        else:
            out.append(f'{cands[0]} fits best.')
        out.append(evidence)
        if a.get('capped_from') and a.get('basis') == 'content_sparse':
            out.append('Only a few places in the sequence were tested, so the strength is capped at substantial.')
        elif a.get('capped_from'):
            out.append('Only names, lengths or summary numbers were compared, so the strength is capped at substantial.')
        if label == 'Other version' and ctx.latest:
            out.append(f'The latest version is {ctx.latest}.')
    return ' '.join(x for x in out if x)


def _kind_name(kind):
    base, _, side = kind.partition(':')
    name = KIND_NAMES.get(base, base.replace('_', ' '))
    return f'{name}, {side} side' if side else name


# ---------------------------------------------------------------------------------------------- sections

def _header(ctx):
    r = ctx.result
    project = str(r.get('project') or '')
    name = PurePosixPath(project.replace('\\', '/')).name or project
    return ['<header>',
            '<p class="eyebrow">AssemblyTrace scan report</p>',
            f'<h1>{_esc(name)}</h1>',
            f'<p class="meta">Folder: {_esc(project)}<br>Run <code>{_esc(r.get("run_id"))}</code>, created '
            f'{_esc(r.get("created_utc"))} (UTC), AssemblyTrace {_esc((r.get("source") or {}).get("version"))}</p>',
            '<nav class="toc" aria-label="Sections of this report"><ul>'
            + ''.join(f'<li><a href="#{i}">{t}</a></li>' for i, t in (
                ('result', 'Result'), ('numbers', 'Key numbers'), ('findings', 'Findings'), ('versions', 'Versions'),
                ('differences', 'Differences'), ('files', 'Files'), ('technical', 'Technical details'),
                ('provenance', 'Provenance'), ('glossary', 'Glossary')))
            + '</ul></nav>', '</header>']


def _next_steps(ctx):
    if not ctx.versions:
        return ['Check that the folder scanned is the project folder and that it holds the assembly FASTA '
                '(.fa, .fasta or .fna, optionally gzipped), then run the scan again.']
    steps = []
    rank = {'fail': 0, 'review': 1}
    # problems first, then points to review; a step the other checks depend on (declaring the release) leads its group
    urgent = sorted((i for i in ctx.findings if i['severity'] in rank),
                    key=lambda i: (rank[i['severity']], not i.get('first')))
    for item in urgent:
        step = item.get('step') or item.get('action')
        if step and step not in steps:
            steps.append(step)
    return steps


def _verdict_box(ctx):
    status = ctx.verdict.get('status') or 'review'
    label, meaning = VERDICT.get(status, (status.upper(), ''))
    ctx.term(label)
    if not ctx.versions:
        meaning = 'No assembly FASTA file was found, so no file could be checked against an assembly.'
    steps = _next_steps(ctx)
    out = [f'<section id="result" class="verdict v-{_esc(status)}" aria-labelledby="h-result">',
           f'<h2 id="h-result">Result <span class="label">{_esc(label)}</span></h2>',
           f'<p class="meaning">{_esc(meaning)}</p>', '<h3>What to do next</h3>']
    if steps:
        shown = steps[:5]
        out.append('<ol>' + ''.join(f'<li>{_rich(s)}</li>' for s in shown) + '</ol>')
        if len(steps) > len(shown):
            out.append(f'<p class="small">{_plural(len(steps) - len(shown), "further step")} in the findings below.</p>')
    elif any(i['severity'] == 'unknown' for i in ctx.findings):
        out.append('<p>Read the findings below.</p>')
    else:
        out.append('<p>Nothing needs fixing. Keep this report with the data as the record of this check.'
                   + (' The notes below are for information.' if ctx.findings else '') + '</p>')
    out.append('</section>')
    return out


def _counts(ctx, states):
    labels = [s[0] for s in states]
    checked = sum(1 for l in labels if l != 'Not tied to a version')
    sev = {k: sum(1 for i in ctx.findings if i['severity'] == k) for k in ('fail', 'review', 'info', 'unknown')}
    errors = sum(1 for i in ctx.control.get('integrity', []) if i.get('severity') == 'error')
    items = [('Files in the project', len((ctx.result.get('scan') or {}).get('artefacts') or [])),
             ('Assembly versions', len(ctx.versions)),
             ('Latest version', ctx.latest or 'none'),
             ('Files checked against the versions', checked),
             ('Fit the latest version', labels.count('Fits the latest version')),
             ('Made from another version', labels.count('Other version')),
             ('Undecided or no evidence', labels.count('Undecided') + labels.count('No evidence')),
             ('Fit no version or conflicting', labels.count('Fits no version') + labels.count('Conflicting evidence')),
             ('Problems', sev['fail']), ('Need review', sev['review']), ('Notes', sev['info'] + sev['unknown']),
             ('File integrity errors', errors)]
    return ['<section id="numbers" aria-labelledby="h-numbers"><h2 id="h-numbers">Key numbers</h2><dl class="counts">'
            + ''.join(f'<div><dt>{_esc(k)}</dt><dd>{_num(v)}</dd></div>' for k, v in items)
            + '</dl></section>']


def _findings_section(ctx):
    out = ['<section id="findings" aria-labelledby="h-findings"><h2 id="h-findings">Findings and what to do</h2>']
    if not ctx.findings:
        out.append('<p>No findings: nothing needs attention.</p></section>')
        return out
    out.append('<p>Each finding comes with a suggested action. The finding texts are also in scan.json '
               '(<code>verdict.findings</code>).</p>')
    for severity in ('fail', 'review', 'info', 'unknown'):
        group = [i for i in ctx.findings if i['severity'] == severity]
        if not group:
            continue
        one, many, tone, note = SEVERITY[severity]
        if severity != 'unknown':
            ctx.term(one)
        items = ''.join(
            f'<li class="f-{severity}"><span class="badge {tone}">{_esc(one)}</span> '
            f'<span class="finding-text">{_esc(i["text"])}</span>'
            + (f'<p class="action"><strong>What to do:</strong> {_rich(i["action"])}</p>' if i.get('action') else '')
            + '</li>' for i in group)
        heading = f'{_esc(many)} ({len(group):,})'
        intro = f'<p class="small muted">{_esc(note)}</p>' if note else ''
        if severity == 'info':
            out.append(f'<details{" open" if len(group) <= 8 else ""}><summary><h3>{heading}</h3></summary>'
                       f'{intro}<ul class="findings">{items}</ul></details>')
        else:
            out.append(f'<h3>{heading}</h3>{intro}<ul class="findings">{items}</ul>')
    out.append('</section>')
    return out


def _svg_graph(ctx):
    """Lineage of the versions from left to right, with arrows from each version to the one made from it."""
    versions = ctx.versions
    if not versions:
        return ''
    step = 180
    w = 40 + len(versions) * step
    xs = {v['id']: 20 + step // 2 + i * step for i, v in enumerate(versions)}
    described = []
    parts = []
    for v in versions:
        p = v.get('parent')
        if not p or p not in xs:
            continue
        same = v.get('parent_relation') == 'same_sequence_content'
        described.append(f'{v["id"]} has the same sequences as {p}' if same else f'{v["id"]} was made from {p}')
        x1, x2 = xs[p], xs[v['id']]
        klass = 'edge same' if same else 'edge'
        if abs(x1 - x2) == step:
            sx, ex = (x1 + 62, x2 - 66) if x2 > x1 else (x1 - 62, x2 + 66)
            parts.append(f'<line class="{klass}" x1="{sx}" y1="66" x2="{ex}" y2="66" marker-end="url(#at-arrow)"/>')
        else:
            mid = (x1 + x2) // 2
            parts.append(f'<path class="{klass}" d="M{x1},44 Q{mid},4 {x2},40" marker-end="url(#at-arrow)"/>')
    for v in versions:
        x = xs[v['id']]
        name = PurePosixPath(str(v['files'][0]).replace('\\', '/')).name if v.get('files') else ''
        if len(name) > 24:
            name = name[:22] + '..'
        latest = v['id'] == ctx.latest
        parts.append(f'<rect class="node{" latest" if latest else ""}" x="{x - 62}" y="44" width="124" height="44" rx="6"/>'
                     f'<text x="{x}" y="62" text-anchor="middle" font-weight="700">{_esc(v["id"])}'
                     f'{" (latest)" if latest else ""}</text>'
                     f'<text x="{x}" y="79" text-anchor="middle">{_esc(name)}</text>'
                     f'<text x="{x}" y="106" text-anchor="middle">{_esc(_plural(v.get("n_sequences") or 0, "sequence"))}, '
                     f'{_esc(_bp(v.get("total_length")))}</text>')
    text = ('Version lineage. ' + ('; '.join(described) + '.' if described
                                   else 'No version records its source.'))
    return (f'<div class="graph-wrap"><svg class="graph" width="{w}" height="120" viewBox="0 0 {w} 120" role="img" '
            f'aria-label="{_esc(text)}"><title>{_esc(text)}</title>'
            '<defs><marker id="at-arrow" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto">'
            '<path class="arrow" d="M0,0 L8,4 L0,8 z"/></marker></defs>' + ''.join(parts) + '</svg></div>')


def _made_from(ctx, v):
    p = v.get('parent')
    if p and v.get('parent_relation') == 'same_sequence_content':
        return f'{p}: same sequences under other names or order'
    if p:
        text = f'{p} (recorded by the workflow)' if v.get('lineage_basis') == 'recorded' else p
        if v.get('layout_check') == 'not_supported_by_layout':
            text += '; the sequences do not support this record'
        return text
    if v.get('lineage_basis') == 'recorded_origin':
        return 'reads (recorded as a new assembly)'
    cands = v.get('parent_candidates') or []
    return 'not recorded' + (f'; could be {" or ".join(cands)}' if cands else '')


def _versions_section(ctx):
    out = ['<section id="versions" aria-labelledby="h-versions"><h2 id="h-versions">Assembly versions</h2>']
    if not ctx.versions:
        out.append('<p>No assembly FASTA was found in the project.</p></section>')
        return out
    n = len(ctx.versions)
    out.append(f'<p>{_plural(n, "distinct assembly version")} found. FASTA files with identical names, order and '
               'sequences are one version, whatever their file names.</p>')
    latest = ctx.by_id.get(ctx.latest)
    if latest:
        ctx.term('Latest version')
        why = LATEST_WHY.get(ctx.latest_status)
        if ctx.latest_status == 'ambiguous':
            why = ('Nothing in the project says which version is the release, so the newest file was taken ('
                   f'{ctx.graph.get("latest_reason")}). Declare the release with --latest to be sure.')
        out.append(f'<p><strong>Latest version: {_esc(ctx.latest)}</strong> ({_esc(", ".join(latest["files"]))}). '
                   f'{_esc(why or "")}</p>')
    out.append(_svg_graph(ctx))
    rows, classes = [], {}
    ctx.term('seqcol digest')
    for j, v in enumerate(ctx.versions):
        role = ''
        if v['id'] == ctx.latest:
            role = 'Latest: ' + LATEST_ROLE.get(ctx.latest_status, 'latest')
        elif ctx.same_as_latest(v['id']):
            role = ctx.term('Same sequences') + ' as the latest'
        digest = str(v.get('digest') or '')
        digest_cell = Raw(f'<details class="digest"><summary><code>{_esc(digest[:8])}</code>'
                          f'<span class="muted small"> (show full)</span></summary><code>{_esc(digest)}</code></details>'
                          if len(digest) > 8 else f'<code>{_esc(digest)}</code>')
        length = v.get('total_length')
        rows.append((Raw(f'<strong>{_esc(v["id"])}</strong>'),
                     Raw('<br>'.join(_path(f) for f in v.get('files') or [])),
                     Raw(f'{_num(length)} bp' + (f'<br><span class="muted small">{_esc(_bp(length))}</span>'
                                                  if isinstance(length, int) and length >= 1000 else '')),
                     _num(v.get('n_sequences')) if isinstance(v.get('n_sequences'), int) else '',
                     digest_cell, _made_from(ctx, v), role))
        if v['id'] == ctx.latest:
            classes[j] = 'r-latest'
    out.append(_table(('Version', 'File name(s)', 'Total length', 'Sequences', 'seqcol digest', 'Made from', 'Role'),
                      rows, label='Assembly versions', numeric=(2, 3), row_classes=classes))
    out.append('</section>')
    return out


def _changes_phrase(p):
    c = p.get('event_counts') or {}
    parts = [_plural(c.get(k, 0), one, many) for k, one, many in (
        ('SNV', 'substitution', None), ('INS', 'insertion', None), ('DEL', 'deletion', None),
        ('COMPLEX', 'complex change', None)) if c.get(k)]
    stretches = len(p.get('stretches') or [])
    if stretches:
        parts.append(_plural(stretches, 'replaced stretch', 'replaced stretches'))
    if parts:
        return ', '.join(parts)
    if not p.get('contig_pairs'):
        return 'not compared: no contigs could be paired'
    return 'no base changes'


def _not_compared(p):
    parts = []
    if p.get('unresolved'):
        parts.append(f'{len(p["unresolved"]):,} too different')
    if p.get('unmatched_a'):
        parts.append(f'{len(p["unmatched_a"]):,} only in {p["a"]}')
    if p.get('unmatched_b'):
        parts.append(f'{len(p["unmatched_b"]):,} only in {p["b"]}')
    return '; '.join(parts) or 'none'


def _differences_section(ctx):
    out = ['<section id="differences" aria-labelledby="h-differences"><h2 id="h-differences">Differences between versions</h2>']
    pairs = ctx.graph.get('pairs') or []
    if not pairs:
        out.append('<p>There is only one version or none, so there is nothing to compare.</p></section>')
        return out
    out.append('<p>Each pair of versions compared contig by contig, without an external aligner. Changes are counted '
               'from the first version of the pair to the second; every change is listed in events.tsv.</p>')

    def made(p):
        if ctx.by_id.get(p['b'], {}).get('parent') == p['a']:
            return f'{p["b"]} was made from {p["a"]}'
        if ctx.by_id.get(p['a'], {}).get('parent') == p['b']:
            return f'{p["a"]} was made from {p["b"]}'
        return ''

    ordered = sorted(pairs, key=lambda p: not made(p))           # steps of the lineage first, else in version order
    rows = []
    for p in ordered:
        kind = ((p.get('comparison') or {}).get('relation') or {}).get('kind', '')
        relation = RELATION.get(kind, kind.replace('_', ' ')).format(a=p['a'], b=p['b'])
        link = made(p)
        rows.append((Raw(f'<strong>{_esc(p["a"])} to {_esc(p["b"])}</strong>'
                         + (f'<br><span class="muted small">{_esc(link)}</span>' if link else '')),
                     relation, _changes_phrase(p),
                     f'{p.get("identical_contigs", 0):,} of {p.get("contig_pairs", 0):,}',
                     _num(p.get('indel_bases', 0)), _not_compared(p)))
    head = ('Versions', 'How they relate', 'Changes', 'Identical contigs', 'Bases inserted or deleted', 'Contigs not compared')
    main, rest = (rows, []) if len(rows) <= 10 else (
        [r for r, p in zip(rows, ordered) if made(p) or ctx.latest in (p['a'], p['b'])],
        [r for r, p in zip(rows, ordered) if not (made(p) or ctx.latest in (p['a'], p['b']))])
    out.append(_table(head, main, label='Differences between versions', numeric=(4,)))
    if rest:
        out.append(f'<details><summary>{_plural(len(rest), "other pair")}</summary>'
                   + _table(head, rest, label='Other pairs of versions', numeric=(4,)) + '</details>')
    if ctx.result.get('curation'):
        out.append('<p class="small muted">Change tracks for each step of the lineage are in the <code>curation/</code> '
                   'folder beside this report: the changes as VCF in the earlier version\'s coordinates '
                   '(<code>bcftools consensus</code> applied to the earlier version gives the later one) and BED tracks '
                   'for both versions.</p>')
    out.append('</section>')
    return out


def _files_section(ctx, states):
    out = ['<section id="files" aria-labelledby="h-files"><h2 id="h-files">Which version each file was made from</h2>']
    if not ctx.attributions:
        out.append('<p>No file in the project depends on an assembly version.</p></section>')
        return out
    out.append('<p>Every file made from an assembly (annotations, alignments, variant calls, proteins, QC reports '
               'and others) was compared with each version. The status says how it relates to the latest version; '
               'the strength says how clearly the evidence separates the versions.</p>')
    legend = [('Fits the latest version', 't-ok'), ('Other version', 't-neutral'), ('Undecided', 't-neutral'),
              ('No evidence', 't-neutral'), ('Fits no version', 't-neutral'), ('Conflicting evidence', 't-neutral'),
              ('Not tied to a version', 't-neutral')]
    present = {s[0] for s in states}
    meaning = dict(GLOSSARY)
    out.append('<ul class="legend" aria-label="Status labels">'
               + ''.join(f'<li><span class="badge {t}">{_esc(ctx.term(l))}</span> {_esc(meaning[l])}</li>'
                         for l, t in legend if l in present)
               + f'<li><span class="badge t-review">{ctx.term("Needs review")}</span> '
                 f'<span class="badge t-problem">{ctx.term("Problem")}</span> Colours used when a finding concerns '
                 'the file; the label keeps its status.</li></ul>')
    rows, classes = [], {}
    for j, (row, (label, tone, severity)) in enumerate(zip(ctx.attributions, states)):
        a = row['attribution']
        strength = STRENGTH.get(a['status'], a['status'].replace('_', ' '))
        if strength in ('decisive', 'very strong', 'strong', 'substantial', 'weak', 'tie'):
            ctx.term(strength)
        badge = f'<span class="badge t-{tone}">{_esc(label)}</span>'
        if severity in ('fail', 'review'):
            word = 'Problem' if severity == 'fail' else 'Needs review'
            ctx.term(word)
            badge += f'<br><a class="small" href="#findings">{_esc(word.lower())}: see findings</a>'
        rows.append((row['relpath'], _kind_name(row['kind']), _version_cell(ctx, a), strength, Raw(badge),
                     _reason(ctx, row, label, severity)))
        if tone in ('problem', 'review'):
            classes[j] = f'r-{tone}'
    out.append(_table(('File', 'Type', 'Version', 'Strength of evidence', 'Status', 'Why'), rows,
                      label='Files and their versions', row_classes=classes))
    out.append('</section>')
    return out


# ---------------------------------------------------------------------------------------------- technical detail

def _block(title, body, *, open_=False):
    return (f'<details class="block"{" open" if open_ else ""}><summary><h3>{_esc(title)}</h3></summary>'
            + ''.join(body) + '</details>')


def _attribution_matrix(ctx):
    vids = [v['id'] for v in ctx.versions]
    ctx.term('log10 BF')
    body = ['<p class="small muted">Cells show posterior probabilities among the listed versions, from evidence grouped '
            'by the mechanism that produced it in each file (one header, the REF alleles, the MD tags, the proteins, '
            'one report). The prior gives each content class equal mass and divides that mass among its versions. '
            'Version selection and log10 BF use likelihoods, without prior odds; tied likelihoods stay undecided. '
            'log10 BF compares the leading version with the runner-up on Jeffreys\' scale: decisive at 2 or more, '
            'very strong at 1.5, strong at 1, substantial at 0.5. A file whose evidence no listed version explains is '
            'reported as inconsistent with every version; groups favouring different content classes, as conflicting '
            'evidence. These probabilities are conditional on the listed candidates and the model.</p>']
    rows = []
    for r in ctx.attributions:
        a = r['attribution']
        post = a.get('posterior') or {}
        best = a.get('best')
        cells = []
        for v in vids:
            p = post.get(v)
            klass = 'best' if (best == v or (isinstance(best, list) and v in best)) else \
                ('miss' if isinstance(p, (int, float)) and p < 0.01 else '')
            cells.append((klass, f'{p:.3f}' if isinstance(p, (int, float)) else ''))
        lbf = a.get('log10_bayes_factor')
        ev = ', '.join(f'{k} {v}' + (f' (discordant {a["discordance"][k]:.1%})' if (a.get('discordance') or {}).get(k) else '')
                       for k, v in sorted((a.get('evidence_counts') or {}).items()))
        if a.get('closest'):
            c = a['closest']
            ev += f'; closest {c["version"]} ({c["group"]}: {c["inconsistent"]} of {c["items"]} items inconsistent)'
        if a.get('conflicting_groups'):
            ev += '; conflicting: ' + ', '.join(f'{g} favours {a["groups"][g]["best"]}' for g in a['conflicting_groups'])
        rows.append((r['relpath'], r['kind'], cells, '' if not isinstance(lbf, (int, float)) else f'{lbf:.1f}', ev, a['status']))
    head = ''.join(f'<th scope="col">{_esc(h)}</th>' for h in ('Artefact', 'Kind', *vids, 'log10 BF',
                                                               'Evidence groups (items, discordant)', 'Status'))
    body_rows = []
    for relpath, kind, cells, lbf, ev, status in rows:
        body_rows.append(f'<tr><th scope="row" class="path">{_path(relpath)}</th><td>{_esc(kind)}</td>'
                         + ''.join(f'<td class="{k}">{_esc(t)}</td>' for k, t in cells)
                         + f'<td>{_esc(lbf)}</td><td class="small">{_esc(ev)}</td><td>{_esc(status)}</td></tr>')
    body.append('<div class="table-wrap" role="region" aria-label="Posterior probabilities" tabindex="0">'
                f'<table class="matrix"><thead><tr>{head}</tr></thead><tbody>{"".join(body_rows)}</tbody></table></div>')
    return _block('Attribution of artefacts to versions: probabilities', body)


def _content_class_section(versions, attributions):
    """Keep sequence-content resolution visible when renamed version IDs tie: a collapsible block, as a list."""
    members = {}
    for v in versions:
        members.setdefault(v.get('content_class') or v['id'], []).append(v['id'])
    rows = []
    for row in attributions:
        result = row['attribution'].get('content_class_attribution')
        if not result or not result.get('posterior'):
            continue
        best = result.get('best')
        classes = best if isinstance(best, list) else [best] if best is not None else []
        lbf = result.get('log10_bayes_factor')
        rows.append((row['relpath'], ', '.join(classes),
                     '; '.join(f'{c}: {", ".join(members.get(c, []))}' for c in classes),
                     '; '.join(f'{c}: {result["posterior"][c]:.3f}' for c in classes if isinstance(result['posterior'].get(c), (int, float))),
                     '' if not isinstance(lbf, (int, float)) else f'{lbf:.3f}', result.get('status', '')))
    if not rows:
        return []
    return [_block('Content-class resolution', [
        '<p class="small muted">Renamed or reordered versions with identical sequence content belong to one class. '
        'A content class can be resolved even when evidence cannot distinguish its member versions. '
        'Class likelihoods average over members; class posteriors sum their probabilities. '
        'Class Bayes factors compare these marginal likelihoods, separately from the version contrasts above.</p>',
        _table(('Artefact', 'Content class', 'Member versions', 'Class posterior', 'Class log10 BF', 'Class status'),
               rows, label='Content-class resolution')])]


def _control_blocks(ctx):
    c = ctx.control
    if not c:
        return []
    out = []
    summ = c.get('stage_summary', {})
    rows = [(s.replace('_', ' '), sum(k.values()), ', '.join(f'{n} {kind}' for kind, n in sorted(k.items())))
            for s, k in sorted(summ.get('by_stage', {}).items())]
    body = [_table(('Stage', 'Files', 'Kinds'), rows, label='Files by stage', numeric=(1,))]
    if summ.get('unrecognised_extensions'):
        body.append('<p class="small">Unrecognised files by extension: ' + _esc(', '.join(
            f'{e} {n}' for e, n in sorted(summ['unrecognised_extensions'].items()))) + '. Full list: inventory.tsv.</p>')
    out.append(_block('Inventory: every file by stage', body))
    issues = c.get('integrity', [])
    if issues:
        ctx.term('error, warning, info')
    out.append(_block('Integrity', [
        _table(('File', 'Severity', 'Problem', 'Detail'), [(i['file'], i['severity'], i['code'], i.get('detail', ''))
                                                         for i in sorted(issues, key=lambda x: (x['severity'] != 'error', x['file']))],
               label='Integrity checks')
        if issues else '<p>No damaged, empty, truncated, mis-checksummed or stale files.</p>'], open_=bool(issues)))
    if c.get('reference_indexes'):
        out.append(_block('Reference indexes', [_table(
            ('Index', 'FASTA beside it', 'FASTA version', 'Index describes', 'Status'),
            [(r['index'], r.get('fasta') or '', r.get('fasta_version') or '', r.get('index_version') or '', r['status'])
             for r in c['reference_indexes']], label='Reference indexes')]))
    rd = c.get('reads', {})
    if any(rd.get(k) for k in ('pairs', 'qc_reports', 'alignment_sources')):
        body = []
        if rd.get('pairs'):
            body.append(_table(('Pair', 'Mate 1', 'Mate 2', 'Reads 1', 'Reads 2', 'Shared names', 'Status'),
                               [(p['pair'], p.get('mate1', ''), p.get('mate2', ''), p.get('reads1', ''), p.get('reads2', ''),
                                 p.get('shared_names', ''), p['status']) for p in rd['pairs']],
                               label='Read pairs', numeric=(3, 4, 5)))
        if rd.get('qc_reports'):
            body.append(_table(('QC report', 'Reads reported', 'Reports on', 'Read files with that count', 'Status'),
                               [(q['report'], q['read_count'], q.get('reports_on') or '', ', '.join(q['matching_read_files']), q['status'])
                                for q in rd['qc_reports']], label='Read QC reports', numeric=(1,)))
        if rd.get('alignment_sources'):
            body.append(_table(('Alignment', 'Reads come from', 'Explained', 'Status'),
                               [(s['alignment'], ', '.join(f'{x["reads"]} ({x["containment"]:.0%})' for x in s.get('sources', [])),
                                 s.get('explained', ''), s['status']) for s in rd['alignment_sources']],
                               label='Sources of aligned reads'))
        out.append(_block('Raw reads', body))
    body = [f'<p class="small muted">{_num(c.get("statements", 0))} recorded commands (scripts, logs, tool headers, '
            'Snakemake records) were matched to project files. A declared version is confirmed or contradicted by '
            'the content of the file it names.</p>']
    if c.get('claims'):
        body.append(_table(('File', 'Declared', 'Observed', 'Verdict', 'Recorded at'),
                           [(x['artefact'], ', '.join(x['declared']), f'{x["observed"] or ""} ({x["observed_status"] or "no evidence"})',
                             x['verdict'], '; '.join(x['where'][:3])) for x in c['claims']], label='Declared versions'))
    if c.get('lineage_claims'):
        body.append(_table(('Version', 'Recorded parent', 'Parent from the sequences', 'Verdict', 'Recorded at'),
                           [(e['child'], e['parent'], e.get('inferred_parent') or '', e['verdict'], e['where'])
                            for e in c['lineage_claims']], label='Recorded lineage'))
    if c.get('copies'):
        body.append(_table(('Copy', 'Source', 'Status', 'Recorded at'),
                           [(x['copy'], x['source'], x['status'], x['where']) for x in c['copies']], label='Recorded copies'))
    if c.get('external_inputs'):
        body.append('<p class="small">Inputs named in workflow records but absent from the project: '
                    + _esc(', '.join(c['external_inputs'][:30])) + ('...' if len(c['external_inputs']) > 30 else '') + '</p>')
    out.append(_block('Declared versus observed provenance', body))
    j = c.get('joint', {})
    if j.get('chains'):
        body = ['<p class="small muted">Files linked by recorded commands or shared identifiers should come from one '
                'version. Each link is a factor that prefers both ends on the same version (5% chance of a crossing); '
                'belief propagation gives every file its marginal version. A link whose ends are jointly more than 95% '
                'likely to lie on different versions is a break; the data cannot say which end is stale. Liftovers and '
                'commands reading several versions are not same-version links.</p>',
                _table(('Members', 'Version of each member (probability)'),
                       [(', '.join(ch['members']), '; '.join(f'{m} {v} ({ch["members_probability"][m]:.3f})'
                                                            for m, v in ch['members_versions'].items()))
                        for ch in j['chains']], label='Derivation chains')]
        if j.get('breaks'):
            body.append(_table(('Link', 'Versions of its ends', 'P(different)', 'Level', 'Recorded at'),
                               [(' and '.join(b['files']), ' and '.join(b['versions']), f'{b["probability_different"]:.3f}',
                                 b['level'].replace('_', ' '), b.get('where') or b['link']) for b in j['breaks']],
                               label='Broken derivation links', numeric=(2,)))
        if j.get('inherited'):
            body.append(_table(('File without own evidence', 'Inherits', 'Probability', 'Through'),
                               [(f, x['version'], f'{x["probability"]:.3f}', ', '.join(x['via'][:4]))
                                for f, x in sorted(j['inherited'].items())], label='Inherited versions', numeric=(2,)))
        out.append(_block('Derivation chains', body))
    st = c.get('stages', {})
    if st.get('matrix'):
        stages = sorted({s for v in st['matrix'].values() for s in v})
        rows = [(v + (' (latest)' if v == ctx.latest else ''),) + tuple(len(st['matrix'][v].get(s, [])) or '' for s in stages)
                for v in st['matrix']]
        out.append(_block('Stages per version', [
            '<p class="small muted">Number of files of each stage attributed to each version.</p>',
            _table(('Version',) + tuple(s.replace('_', ' ') for s in stages), rows, label='Stages per version',
                   numeric=tuple(range(1, len(stages) + 1)))]))
    return out


def _technical_section(ctx):
    out = ['<section id="technical" aria-labelledby="h-technical"><h2 id="h-technical">Technical details</h2>',
           '<p>For specialists: the numbers behind the tables above. Open a section to read it.</p>']
    if ctx.attributions:
        out.append(_attribution_matrix(ctx))
        out.extend(_content_class_section(ctx.versions, ctx.attributions))
    out.extend(_control_blocks(ctx))
    if ctx.attributions:
        out.append(_block('Evidence per artefact', [_table(
            ('Artefact', 'Detail'),
            [(r['relpath'], Raw(f'<code class="small">{_esc(json.dumps(r.get("detail"), ensure_ascii=False)[:1500])}</code>'))
             for r in ctx.attributions], label='Evidence per artefact')]))
    out.append('</section>')
    return out


def _provenance_section(ctx):
    r = ctx.result
    src = r.get('source') or {}
    if ctx.command:
        command = f'<code>{_esc(shlex.join(str(x) for x in ctx.command))}</code>'
    else:
        command = 'Not recorded: the scan was started from Python, not from the command line.'
    facts = [('Run id', Raw(f'<code>{_esc(r.get("run_id"))}</code>')),
             ('Created (UTC)', r.get('created_utc')),
             ('Tool', f'AssemblyTrace {src.get("version") or "unknown"}'),
             ('SHA-256 of the tool source', Raw(f'<code>{_esc(src.get("python_sources_sha256"))}</code>'))]
    if src.get('commit'):
        facts.append(('Source commit', f'{src["commit"]}' + (' (with uncommitted changes)' if src.get('dirty') else '')))
    facts += [('Command line', Raw(command)), ('Project folder', r.get('project')),
              ('k-mer size', r.get('k')), ('Result schema', r.get('schema'))]
    arts = sorted((r.get('scan') or {}).get('artefacts') or [], key=lambda a: a.get('relpath', ''))
    limit = 2000
    rows = []
    for a in arts[:limit]:
        sha = a.get('sha256')
        if sha:
            digest = Raw(f'<code>{_esc(sha)}</code>')
        elif a.get('sha256_note'):
            digest = 'not computed: file over 512 MB (use --full-hash)'
        else:
            digest = 'not computed: file type not recognised' if a.get('kind') == 'other' else 'not computed'
        rows.append((a.get('relpath', ''), 'not recognised' if a.get('kind') == 'other' else _kind_name(a.get('kind', '')),
                     _num(a.get('size')) if isinstance(a.get('size'), int) else '', digest))
    body = ['<section id="provenance" aria-labelledby="h-provenance"><details><summary><h2 id="h-provenance">'
            'Provenance of this report</h2></summary>',
            '<p>How and when this report was made, and the exact files it read.</p>',
            '<dl class="facts">' + ''.join(f'<dt>{_esc(k)}</dt><dd>{_cell(v)}</dd>' for k, v in facts) + '</dl>',
            '<h3>Input files</h3>',
            f'<p class="small">{_plural(len(arts), "file")} found by the scan, with their SHA-256. The values of '
            'recognised files are also pinned in assemblytrace.lock.json, and <code>assemblytrace verify</code> '
            'checks them again later.'
            + (f' The first {limit:,} are listed; inventory.tsv has all of them.' if len(arts) > limit else '') + '</p>',
            _table(('File', 'Type', 'Size (bytes)', 'SHA-256'), rows, label='Input files and their SHA-256', numeric=(2,)),
            '</details></section>']
    return body


def _glossary(ctx):
    entries = [(t, d) for t, d in GLOSSARY if t in ctx.used or t in ('PASS', 'REVIEW', 'FAIL')]
    return ['<section id="glossary" aria-labelledby="h-glossary"><h2 id="h-glossary">Glossary</h2>',
            '<p class="small muted">The status words used in this report.</p><dl class="glossary">'
            + ''.join(f'<dt>{_esc(t)}</dt><dd>{_esc(d)}</dd>' for t, d in entries) + '</dl></section>']


def render(result: dict, command=None) -> str:
    """The report page; ``command`` is the command line of the scan, when it was started from the CLI."""
    ctx = _Context(result, command)
    states = [_file_state(ctx, row) for row in ctx.attributions]
    status = ctx.verdict.get('status') or ''
    body = []
    body += _header(ctx)
    body.append('<main>')
    body += _verdict_box(ctx)
    body += _counts(ctx, states)
    body += _findings_section(ctx)
    body += _versions_section(ctx)
    body += _differences_section(ctx)
    body += _files_section(ctx, states)
    body += _technical_section(ctx)
    body += _provenance_section(ctx)
    body += _glossary(ctx)
    body.append('</main>')
    body.append('<footer><p>Files written beside this report: scan.json (complete results), scan-summary.json, '
                'attribution.tsv, events.tsv, inventory.tsv, claims.tsv, prov.json (W3C PROV), '
                'assemblytrace-ro-crate-metadata.json (detached RO-Crate 1.2) and assemblytrace.lock.json.</p>'
                f'<p>Run <code>{_esc(result.get("run_id"))}</code>, created {_esc(result.get("created_utc"))} (UTC).</p></footer>')
    title = f'AssemblyTrace scan: {VERDICT.get(status, (status.upper(),))[0]}'
    return ('<!doctype html><html lang="en"><head><meta charset="utf-8">'
            '<meta name="viewport" content="width=device-width,initial-scale=1">'
            '<meta name="color-scheme" content="light dark">'
            f'<title>{_esc(title)}</title><style>{CSS}</style></head><body>'
            + ''.join(body) + '</body></html>')
