// Page logic. The analysis itself runs in worker.js; this file only handles the controls,
// passes the chosen File objects to the worker and shows what comes back.

const $ = (id) => document.getElementById(id);

// Small DOM builder: h('p', {class: 'x'}, 'text', child). Text is always inserted as text.
function h(tag, attrs, ...children) {
  const el = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v === false || v == null) continue;
    if (k === 'class') el.className = v;
    else if (k === 'text') el.textContent = v;
    else if (k.startsWith('on')) el.addEventListener(k.slice(2), v);
    else el.setAttribute(k, v === true ? '' : v);
  }
  for (const c of children.flat()) {
    if (c == null || c === false) continue;
    el.append(c instanceof Node ? c : document.createTextNode(String(c)));
  }
  return el;
}

const fmtInt = (n) => Number(n || 0).toLocaleString('en');
function fmtBytes(n) {
  if (n < 1024) return `${n} B`;
  const units = ['KB', 'MB', 'GB'];
  let v = n / 1024;
  let i = 0;
  while (v >= 1024 && i < units.length - 1) { v /= 1024; i += 1; }
  return `${v.toFixed(v < 10 ? 1 : 0)} ${units[i]}`;
}
const plural = (n, one, many) => `${fmtInt(n)} ${n === 1 ? one : (many || `${one}s`)}`;

function save(bytes, name, type) {
  const url = URL.createObjectURL(new Blob([bytes], { type: type || 'application/octet-stream' }));
  const a = h('a', { href: url, download: name });
  document.body.append(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 30000);
}

// ---- worker connection --------------------------------------------------------------

let worker;
let ready = false;
let busy = false;
let activity = null;              // {status: element, log: string[]} of the running request
const pending = new Map();
let nextId = 1;

function setEngine(state, text) {
  const bar = $('engine');
  bar.dataset.state = state;
  $('engine-text').textContent = text;
}

function request(op, payload, view) {
  const id = nextId;
  nextId += 1;
  if (view) activity = view;
  return new Promise((resolve, reject) => {
    pending.set(id, { resolve, reject });
    worker.postMessage({ id, op, ...payload });
  });
}

function onMessage(event) {
  const msg = event.data;
  if (msg.type === 'status') {
    if (activity) activity.status.textContent = msg.text;
    else if (!ready) setEngine('loading', msg.text);
  } else if (msg.type === 'log') {
    if (activity) {
      activity.log.push(msg.text);
      if (activity.last) activity.last.textContent = msg.text;
    }
  } else if (msg.type === 'ready') {
    ready = true;
    const i = msg.info;
    setEngine('ready', `Ready: AssemblyTrace ${i.version} is loaded (took ${i.seconds.toFixed(0)} s).`);
    $('version').textContent = i.version;
    $('runtime').textContent = `Running on Pyodide ${i.pyodide} (Python ${i.python} in WebAssembly), package ${i.wheel}.`;
    updateButtons();
  } else if (msg.type === 'fatal') {
    setEngine('failed', `The Python runtime could not be started: ${msg.error.message} `
      + 'Check your internet connection and reload the page.');
  } else if (msg.id && pending.has(msg.id)) {
    const p = pending.get(msg.id);
    pending.delete(msg.id);
    if (msg.type === 'done') p.resolve(msg.result);
    else p.reject(msg.error);
  }
}

function startWorker() {
  try {
    worker = new Worker(new URL('./worker.js', import.meta.url), { type: 'module' });
  } catch (err) {
    setEngine('failed', 'This browser cannot run the analysis engine (it needs module workers, as in current '
      + 'Chrome, Edge, Firefox or Safari).');
    return;
  }
  worker.onmessage = onMessage;
  worker.onerror = (event) => {
    event.preventDefault();
    if (!ready) {
      setEngine('failed', 'The analysis engine could not start in this browser. A current Chrome, Edge, Firefox '
        + 'or Safari is needed, with JavaScript and WebAssembly enabled.');
    }
    const error = {
      type: 'EngineStopped',
      message: 'The analysis engine stopped, often because the browser ran out of memory. Reload the page to '
        + 'start again; use the command-line tool for data of this size.',
    };
    for (const p of pending.values()) p.reject(error);
    pending.clear();
  };
}

// ---- shared result pieces ---------------------------------------------------------------

function progressView(container) {
  container.replaceChildren();
  const status = h('span', { class: 'progress-text' }, 'Starting.');
  const last = h('span', { class: 'progress-log', 'aria-hidden': 'true' });
  container.append(h('span', { class: 'spinner', 'aria-hidden': 'true' }), h('span', {}, status, last));
  container.hidden = false;
  return { status, last, log: [] };
}

function errorView(title, error, log) {
  return h('div', { class: 'error', role: 'alert' },
    h('h3', {}, title),
    h('p', {}, h('strong', {}, `${error.type || 'Error'}: `), error.message || 'Unknown error.'),
    error.traceback ? h('details', {}, h('summary', {}, 'Python traceback'), h('pre', {}, error.traceback)) : null,
    log && log.length ? logView(log) : null,
    h('p', { class: 'muted' }, 'If the files are valid and the problem persists, please open an issue on GitHub '
      + 'with this message (do not attach private data).'));
}

function logView(lines) {
  return h('details', { class: 'log' }, h('summary', {}, 'Run log'), h('pre', {}, lines.join('\n')));
}

function updateButtons() {
  const off = !ready || busy;
  $('run-audit').disabled = off || !selection.length;
  $('run-example').disabled = off;
  $('run-diff').disabled = off || !($('fasta-a').files.length && $('fasta-b').files.length);
  $('run-diff-example').disabled = off;
}

async function run(section, op, payload, render, failTitle) {
  const out = $(`${section}-result`);
  const view = progressView($(`${section}-progress`));
  busy = true;
  updateButtons();
  out.hidden = true;
  out.replaceChildren();
  try {
    const result = await request(op, payload, view);
    out.append(result.error ? errorView(failTitle, result.error, view.log) : render(result, view.log));
  } catch (error) {
    out.append(errorView(failTitle, error, view.log));
  } finally {
    activity = null;
    busy = false;
    $(`${section}-progress`).hidden = true;
    out.hidden = false;
    out.focus();
    updateButtons();
  }
}

// ---- audit ------------------------------------------------------------------------------

let selection = [];
let selectionName = 'project';

function choose(files, fromFolder) {
  const list = Array.from(files);
  if (fromFolder && list.length) {
    selectionName = (list[0].webkitRelativePath || '').split('/')[0] || 'project';
    selection = list.map((f) => ({
      path: (f.webkitRelativePath || f.name).split('/').slice(1).join('/') || f.name, file: f,
    }));
  } else {
    selectionName = 'selected_files';
    selection = list.map((f) => ({ path: f.name, file: f }));
  }
  const total = list.reduce((s, f) => s + f.size, 0);
  const where = fromFolder ? ` in the folder "${selectionName}"` : '';
  const text = list.length ? `${plural(list.length, 'file')}${where}, ${fmtBytes(total)} in total.` : 'No files chosen.';
  const warn = total > 1024 ** 3
    ? ' This is a lot of data for a browser tab; the audit may be slow or run out of memory.' : '';
  $('selection').textContent = text + warn;
  updateButtons();
}

const STATUS_TEXT = {
  pass: 'Everything that was checked is consistent.',
  review: 'Some points need a human look; see the findings.',
  fail: 'At least one serious problem was found; see the findings.',
};

function renderAudit(r, log) {
  const status = r.status || 'unknown';
  const findings = r.findings || [];
  const shown = findings.slice(0, 12);
  const versions = r.versions || [];
  const facts = [
    ['Assembly versions', versions.length ? `${versions.length}${r.latest ? ` (latest ${r.latest})` : ''}` : 'none found'],
    ['Files examined', fmtInt(r.files)],
    ['Run ID', r.run_id || ''],
    ['Time', `${r.seconds.toFixed(1)} s`],
  ];
  const zipButton = h('button', { type: 'button', class: 'primary' }, 'Download all outputs (ZIP)');
  zipButton.addEventListener('click', async () => {
    zipButton.disabled = true;
    try {
      const z = await request('zip', {}, null);
      save(z.bytes, z.name, 'application/zip');
    } catch (err) {
      zipButton.after(errorView('The ZIP could not be made', err));
    } finally {
      zipButton.disabled = false;
    }
  });
  const reportButton = r.report ? h('button', {
    type: 'button',
    onclick: () => save(r.report, `${r.folder}-report.html`, 'text/html'),
  }, 'Download report.html') : null;

  return h('div', {},
    h('div', { class: `verdict verdict-${status}` },
      h('p', { class: 'verdict-label' }, 'Verdict: ', h('strong', {}, status)),
      h('p', { class: 'verdict-gloss' }, STATUS_TEXT[status] || ''),
      r.summary ? h('p', { class: 'verdict-summary' }, r.summary) : null),
    h('dl', { class: 'facts' }, facts.map(([k, v]) => h('div', {}, h('dt', {}, k), h('dd', {}, v)))),
    findings.length ? h('div', {},
      h('h3', {}, `Findings (${findings.length})`),
      h('ul', { class: 'findings' }, shown.map((f) => h('li', {}, f))),
      findings.length > shown.length ? h('details', {},
        h('summary', {}, `Show ${findings.length - shown.length} more`),
        h('ul', { class: 'findings' }, findings.slice(shown.length).map((f) => h('li', {}, f)))) : null) : null,
    h('div', { class: 'actions' }, zipButton, reportButton),
    h('p', { class: 'muted' }, `${plural(r.outputs.length, 'output file')}. Equivalent command: `,
      h('code', {}, r.command)),
    r.report ? h('div', {},
      h('h3', {}, 'Report'),
      h('iframe', { class: 'report', title: 'AssemblyTrace report', sandbox: '', referrerpolicy: 'no-referrer', srcdoc: r.report }))
      : null,
    logView(log.length ? log : (r.stderr || '').split('\n')));
}

// ---- diff -------------------------------------------------------------------------------

function renderDiff(r, log) {
  const c = r.event_counts || {};
  const counts = `${plural(c.SNV || 0, 'SNV')}, ${plural(c.INS || 0, 'insertion')}, ${plural(c.DEL || 0, 'deletion')}, `
    + `${plural(c.COMPLEX || 0, 'complex event')}`;
  const notes = [];
  const names = (list) => list.slice(0, 20).join(', ') + (list.length > 20 ? ` and ${fmtInt(list.length - 20)} more` : '');
  if ((r.unmatched_a || []).length) notes.push(`Contigs only in ${r.a}: ${names(r.unmatched_a)}.`);
  if ((r.unmatched_b || []).length) notes.push(`Contigs only in ${r.b}: ${names(r.unmatched_b)}.`);
  if (r.stretches) {
    notes.push(`${plural(r.stretches, 'stretch', 'stretches')} ${r.stretches === 1 ? 'differs' : 'differ'} beyond the local window; `
      + `${r.stretches === 1 ? 'it is' : 'each is'} one replacement event.`);
  }
  if (r.unresolved) {
    notes.push(`${plural(r.unresolved, 'contig')} ${r.unresolved === 1 ? 'diverges' : 'diverge'} beyond the local window and `
      + `${r.unresolved === 1 ? 'is' : 'are'} not resolved here; `
      + 'the command-line tool can use a minimap2 alignment for them (paf-changes).');
  }
  const download = (path, type) => h('button', {
    type: 'button',
    onclick: async () => {
      try {
        const f = await request('file', { which: 'diff', path }, null);
        save(f.bytes, path, type);
      } catch (err) { /* the outputs exist when this button is shown */ }
    },
  }, `Download ${path}`);
  const events = r.events || [];
  const anyRenamed = events.some((e) => e.contig_b && e.contig_b !== e.contig);
  const table = events.length ? h('div', { class: 'table-wrap', tabindex: '0', role: 'region', 'aria-label': 'Events table' },
    h('table', {},
      h('caption', {}, events.length < r.total_events
        ? `The first ${fmtInt(events.length)} of ${fmtInt(r.total_events)} events; the downloads hold all of them. Positions are 1-based.`
        : `${plural(r.total_events, 'event')}. Positions are 1-based.`),
      h('thead', {}, h('tr', {},
        ['#', 'Contig', 'Type', `Position in ${r.a}`, `Position in ${r.b}`, 'REF', 'ALT']
          .concat(anyRenamed ? [`Contig in ${r.b}`] : []).map((t) => h('th', { scope: 'col' }, t)))),
      h('tbody', {}, events.map((e, i) => h('tr', {},
        h('td', {}, i + 1), h('td', {}, e.contig), h('td', {}, e.type), h('td', { class: 'num' }, fmtInt(e.pos_a)),
        h('td', { class: 'num' }, fmtInt(e.pos_b)), h('td', { class: 'seq' }, e.ref || '-'), h('td', { class: 'seq' }, e.alt || '-'),
        anyRenamed ? h('td', {}, e.contig_b) : null)))))
    : h('p', {}, 'No differences: the two files hold the same sequences.');

  return h('div', {},
    h('div', { class: 'verdict verdict-info' },
      h('p', { class: 'verdict-label' }, h('strong', {}, plural(r.total_events, 'event')), ` from ${r.a} to ${r.b}`),
      h('p', {}, `${counts}. ${plural(r.contig_pairs || 0, 'contig pair')} compared, ${fmtInt(r.identical_contigs)} identical`
        + `${r.renamed_contigs ? `, ${fmtInt(r.renamed_contigs)} renamed` : ''}. Time ${r.seconds.toFixed(1)} s.`)),
    notes.length ? h('ul', { class: 'findings' }, notes.map((n) => h('li', {}, n))) : null,
    table,
    h('div', { class: 'actions' }, download('diff.json', 'application/json'), download('events.tsv', 'text/tab-separated-values')),
    h('p', { class: 'muted' }, 'Equivalent command: ', h('code', {}, r.command)),
    logView(log.length ? log : (r.stderr || '').split('\n')));
}

// ---- wiring -----------------------------------------------------------------------------

// Each file chooser shows what it holds, since the native control is hidden under its drop zone.
function showChosen() {
  for (const id of ['folder', 'files', 'fasta-a', 'fasta-b']) {
    const input = $(id);
    const list = Array.from(input.files || []);
    let text = '';
    if (list.length === 1 && !input.webkitdirectory) text = list[0].name;
    else if (list.length && input.webkitdirectory) {
      text = `${(list[0].webkitRelativePath || '').split('/')[0] || 'folder'}/ (${plural(list.length, 'file')})`;
    } else if (list.length) text = plural(list.length, 'file');
    $(`${id}-chosen`).textContent = text;
    input.closest('.drop').classList.toggle('has-file', list.length > 0);
  }
}

function init() {
  $('folder').addEventListener('change', (e) => { $('files').value = ''; showChosen(); choose(e.target.files, true); });
  $('files').addEventListener('change', (e) => { $('folder').value = ''; showChosen(); choose(e.target.files, false); });
  $('fasta-a').addEventListener('change', () => { showChosen(); updateButtons(); });
  $('fasta-b').addEventListener('change', () => { showChosen(); updateButtons(); });
  $('run-audit').addEventListener('click', () => run('audit', 'audit', { files: selection, name: selectionName },
    renderAudit, 'The audit stopped with an error'));
  $('run-example').addEventListener('click', () => run('audit', 'example', {}, renderAudit,
    'The example audit stopped with an error'));
  $('run-diff').addEventListener('click', () => run('diff', 'diff', { a: $('fasta-a').files[0], b: $('fasta-b').files[0] },
    renderDiff, 'The comparison stopped with an error'));
  $('run-diff-example').addEventListener('click', () => run('diff', 'diff-example', {}, renderDiff,
    'The comparison stopped with an error'));
  if (!('webkitdirectory' in document.createElement('input'))) {
    $('folder-picker').hidden = true;
  }
  startWorker();
  updateButtons();
}

init();
