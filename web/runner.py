"""Run AssemblyTrace inside Pyodide for the browser page (web/index.html) and its smoke test.

engine.js places the selected files in the in-memory file system of the Python
runtime and calls the functions below; each returns JSON text (or bytes for the
ZIP). Nothing here reads or sends data outside that file system.
"""
import contextlib
import csv
import io
import json
import shutil
import sys
import traceback
import zipfile
from pathlib import Path

import assemblytrace
from assemblytrace import cli

EVENTS_SHOWN = 1000          # rows of the diff events table sent to the page; the downloads hold all
ALLELE_SHOWN = 40            # characters of a REF/ALT allele shown in the table


class SerialExecutor:
    """Stand-in for concurrent.futures.ThreadPoolExecutor, because Pyodide cannot start threads.

    assemblytrace.scan uses the pool only as ``with ThreadPoolExecutor(...) as pool:
    list(pool.map(one, files))``, where ``one`` handles its own exceptions. A map in
    order returns the same results in the same order, one file after another.
    """

    def __init__(self, max_workers=None, *args, **kwargs):
        pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def map(self, fn, *iterables, timeout=None, chunksize=1):
        return map(fn, *iterables)


def _use_serial_executor():
    import assemblytrace.scan as scan_module
    scan_module.ThreadPoolExecutor = SerialExecutor


class _Tee(io.TextIOBase):
    """Keeps what the command prints and passes every complete line to the page as it happens."""

    def __init__(self, log=None):
        self._text = io.StringIO()
        self._log = log
        self._line = ''

    def writable(self):
        return True

    def write(self, s):
        self._text.write(s)
        if self._log is not None:
            self._line += s
            *lines, self._line = self._line.split('\n')
            for line in lines:
                self._log(line)
        return len(s)

    def flush(self):
        pass

    def finish(self):
        if self._log is not None and self._line:
            self._log(self._line)
            self._line = ''
        return self._text.getvalue()


def _run(argv, log=None):
    """cli.main(argv) with its output captured; exceptions come back as data, not as a crash."""
    out, err = _Tee(log), _Tee(log)
    rc, error = None, None
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            rc = cli.main(argv)
        except SystemExit as exc:                     # argparse rejected the arguments
            rc = exc.code if isinstance(exc.code, int) else 2
            error = {'type': 'UsageError', 'message': 'The command line was not accepted.', 'traceback': ''}
        except Exception as exc:                      # noqa: BLE001 - every failure is shown to the user
            error = {'type': type(exc).__name__, 'message': str(exc) or type(exc).__name__,
                     'traceback': traceback.format_exc()}
    return rc, out.finish(), err.finish(), error


def _fresh(directory):
    shutil.rmtree(directory, ignore_errors=True)


def _listing(directory):
    root = Path(directory)
    if not root.is_dir():
        return []
    return [{'path': p.relative_to(root).as_posix(), 'bytes': p.stat().st_size}
            for p in sorted(root.rglob('*')) if p.is_file()]


def version():
    return assemblytrace.__version__


def python_version():
    return sys.version.split()[0]


def remove_tree(directory):
    _fresh(directory)


def audit(project, out, shown_project=None, shown_out=None, log=None):
    """`assemblytrace scan PROJECT --out-dir OUT`; returns the verdict and what the page shows."""
    _use_serial_executor()
    _fresh(out)
    rc, stdout, stderr, error = _run(['scan', project, '--out-dir', out, '--threads', '1'], log)
    result = {'command': f'assemblytrace scan {shown_project or project} --out-dir {shown_out or out}',
              'returncode': rc, 'stdout': stdout, 'stderr': stderr, 'error': error, 'version': version()}
    scan_json = Path(out) / 'scan.json'
    if error is None and scan_json.is_file():
        r = json.loads(scan_json.read_text(encoding='utf-8'))
        v = r.get('verdict', {})
        graph = r.get('graph', {})
        result.update(
            status=v.get('status'), summary=v.get('summary'), findings=v.get('findings', []),
            run_id=r.get('run_id'), latest=graph.get('latest'),
            versions=[{'id': x.get('id'), 'files': x.get('files', []), 'parent': x.get('parent')}
                      for x in graph.get('versions', [])],
            files=len(r.get('scan', {}).get('artefacts', [])), counts=r.get('scan', {}).get('counts', {}),
            attributions=[{'file': a.get('relpath'), 'kind': a.get('kind'),
                           'status': a.get('attribution', {}).get('status'),
                           'best': a.get('attribution', {}).get('best')} for a in r.get('attributions', [])])
    elif error is None:
        error = {'type': 'MissingOutput', 'message': f'The scan ended (exit status {rc}) without writing scan.json.',
                 'traceback': ''}
        result['error'] = error
    result['outputs'] = _listing(out)
    return json.dumps(result, ensure_ascii=False, allow_nan=False, default=str)


def zip_outputs(out, folder):
    """Every file under OUT in one ZIP, inside a top-level folder; returned as bytes."""
    root = Path(out)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w', compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(root.rglob('*')):
            if p.is_file():
                z.write(p, f'{folder}/{p.relative_to(root).as_posix()}')
    return buf.getvalue()


def _short(allele):
    allele = allele or ''
    if len(allele) <= ALLELE_SHOWN:
        return allele
    return f'{allele[:ALLELE_SHOWN]}... ({len(allele):,} bp)'


def _events_tsv(events, name_a, name_b):
    s = io.StringIO(newline='')
    w = csv.writer(s, delimiter='\t', lineterminator='\n')
    w.writerow(['from', 'to', 'contig', 'type', 'pos_from', 'pos_to', 'ref', 'alt', 'contig_to'])
    for e in events:
        w.writerow([name_a, name_b, e.get('contig'), e.get('type'), e.get('ref_pos'), e.get('alt_pos'),
                    e.get('ref', ''), e.get('alt', ''), e.get('contig_b', e.get('contig'))])
    return s.getvalue()


def diff(a, b, out, log=None):
    """`assemblytrace diff A B --output OUT/diff.json`, plus OUT/events.tsv for spreadsheets."""
    _fresh(out)
    Path(out).mkdir(parents=True)
    target = Path(out) / 'diff.json'
    name_a, name_b = Path(a).name, Path(b).name
    rc, stdout, stderr, error = _run(['diff', a, b, '--output', str(target)], log)
    result = {'command': f'assemblytrace diff {name_a} {name_b} --output diff.json', 'returncode': rc,
              'stdout': stdout, 'stderr': stderr, 'error': error, 'a': name_a, 'b': name_b, 'version': version()}
    if error is None and target.is_file():
        d = json.loads(target.read_text(encoding='utf-8'))
        events = d.get('events', [])
        (Path(out) / 'events.tsv').write_text(_events_tsv(events, name_a, name_b), encoding='utf-8')
        result.update(
            relation=(d.get('comparison') or {}).get('relation', {}).get('kind'),
            event_counts=d.get('event_counts', {}), total_events=len(events),
            contig_pairs=d.get('contig_pairs'), identical_contigs=d.get('identical_contigs'),
            renamed_contigs=d.get('renamed_contigs'), unmatched_a=d.get('unmatched_a', []),
            unmatched_b=d.get('unmatched_b', []), unresolved=len(d.get('unresolved', [])),
            stretches=len(d.get('stretches') or []), indel_bases=d.get('indel_bases'),
            events=[{'contig': e.get('contig'), 'type': e.get('type'), 'pos_a': e.get('ref_pos'),
                     'pos_b': e.get('alt_pos'), 'ref': _short(e.get('ref')), 'alt': _short(e.get('alt')),
                     'contig_b': e.get('contig_b', e.get('contig'))} for e in events[:EVENTS_SHOWN]])
    elif error is None:
        error = {'type': 'MissingOutput', 'message': f'The comparison ended (exit status {rc}) without output.',
                 'traceback': ''}
        result['error'] = error
    result['outputs'] = _listing(out)
    return json.dumps(result, ensure_ascii=False, allow_nan=False, default=str)
