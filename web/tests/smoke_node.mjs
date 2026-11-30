// Smoke test of the browser page's Python side under Node, with the npm pyodide package of the
// version the page pins. It runs against an assembled site (web/build_site.py), using the site's
// own engine.js, runner.py, wheel.json, wheel and examples:
//
//   cd web/tests && npm ci && node smoke_node.mjs ../../_site
//
// Pyodide packages (Biopython, numpy, micropip) are downloaded from the jsDelivr CDN.
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { createRequire } from 'node:module';
import { pathToFileURL } from 'node:url';
import { loadPyodide } from 'pyodide';

const site = path.resolve(process.argv[2] || '../../_site');
assert.ok(fs.existsSync(path.join(site, 'wheel.json')), `no assembled site at ${site}`);
const { Engine, PYODIDE_VERSION } = await import(pathToFileURL(path.join(site, 'engine.js')).href);
const npmVersion = createRequire(import.meta.url)('pyodide/package.json').version;
assert.equal(npmVersion, PYODIDE_VERSION, 'web/tests/package.json must pin the Pyodide version of engine.js');

const manifest = JSON.parse(fs.readFileSync(path.join(site, 'wheel.json'), 'utf8'));
const lines = [];
const engine = new Engine({
  loadPyodide,
  readBytes: async (p) => new Uint8Array(fs.readFileSync(path.join(site, p))),
  readText: async (p) => fs.readFileSync(path.join(site, p), 'utf8'),
  status: (t) => console.log(`[status] ${t}`),
  log: (t) => { lines.push(t); console.log(`     | ${t}`); },
});

const step = async (name, fn) => {
  const t0 = Date.now();
  await fn();
  console.log(`ok   ${name} (${((Date.now() - t0) / 1000).toFixed(1)} s)`);
};

await step('install the wheel in Pyodide', async () => {
  const info = await engine.init();
  assert.equal(info.version, manifest.version);
  assert.equal(info.pyodide, PYODIDE_VERSION);
  console.log(`     AssemblyTrace ${info.version} on Pyodide ${info.pyodide}, Python ${info.python}`);
});

const expectedOutputs = ['scan.json', 'report.html', 'attribution.tsv', 'events.tsv', 'inventory.tsv', 'claims.tsv',
  'prov.json', 'assemblytrace-ro-crate-metadata.json', 'assemblytrace.lock.json', 'scan-summary.json'];

await step('audit the example project', async () => {
  const r = await engine.auditExample();
  assert.equal(r.error, null, r.error && `${r.error.type}: ${r.error.message}\n${r.error.traceback}`);
  assert.ok(['pass', 'review', 'fail'].includes(r.status), `status ${r.status}`);
  assert.ok(r.summary, 'verdict summary');
  assert.equal(r.versions.length, 3, 'the example holds three assembly versions');
  assert.ok(r.attributions.length > 0, 'attributions');
  const outputs = r.outputs.map((o) => o.path);
  for (const name of expectedOutputs) assert.ok(outputs.includes(name), `missing output ${name}`);
  const scan = JSON.parse(new TextDecoder().decode(engine.file('audit', 'scan.json')));
  assert.equal(scan.verdict.status, r.status);
  assert.equal(scan.run_id, r.run_id);
  assert.ok(r.report.includes(r.run_id), 'report.html names the run id');
  assert.ok(lines.some((l) => l.includes('assembly version')), 'progress lines reach the page');
  console.log(`     verdict ${r.status}: ${r.summary}`);
  console.log(`     ${r.outputs.length} outputs, run ${r.run_id}`);

  const z = engine.zip();
  const buf = Buffer.from(z.bytes);
  assert.equal(z.name, 'example_project-audit.zip');
  assert.equal(buf.subarray(0, 2).toString(), 'PK');
  for (const name of expectedOutputs) assert.ok(buf.includes(`example_project-audit/${name}`), `ZIP lacks ${name}`);
  console.log(`     ZIP ${buf.length} bytes`);
});

await step('audit files in nested folders', async () => {
  const names = JSON.parse(fs.readFileSync(path.join(site, 'examples/index.json'), 'utf8')).files;
  const entries = names.map((n) => ({
    path: n.endsWith('.fa') ? `assemblies/${n}` : `results/qc/${n}`,
    bytes: new Uint8Array(fs.readFileSync(path.join(site, 'examples', n))),
    lastModified: Date.UTC(2026, 0, 1),
  }));
  const r = await engine.audit(entries, 'my project');
  assert.equal(r.error, null, r.error && `${r.error.type}: ${r.error.message}`);
  assert.equal(r.versions.length, 3);
  assert.ok(r.attributions.some((a) => a.file.startsWith('results/qc/')));
  assert.ok(r.command.includes('my project-audit'));
});

await step('diff the example pair', async () => {
  const r = await engine.diffExample();
  assert.equal(r.error, null, r.error && `${r.error.type}: ${r.error.message}\n${r.error.traceback}`);
  assert.equal(r.total_events, 1);
  assert.deepEqual(r.event_counts, { SNV: 1, INS: 0, DEL: 0, COMPLEX: 0 });
  assert.deepEqual(r.events[0], { contig: 'ctgA', type: 'SNV', pos_a: 5, pos_b: 5, ref: 'A', alt: 'G', contig_b: 'ctgA' });
  const diff = JSON.parse(new TextDecoder().decode(engine.file('diff', 'diff.json')));
  assert.equal(diff.events.length, 1);
  const tsv = new TextDecoder().decode(engine.file('diff', 'events.tsv')).trim().split('\n');
  assert.equal(tsv.length, 2);
  assert.equal(tsv[1], 'assembly_before.fa\tassembly_after.fa\tctgA\tSNV\t5\t5\tA\tG\tctgA');
});

await step('report a bad input as a readable error', async () => {
  const text = (s) => new TextEncoder().encode(s);
  const r = await engine.diff({ path: 'empty.fa', bytes: text('') }, { path: 'b.fa', bytes: text('>x\nACGT\n') });
  assert.ok(r.error, 'an empty FASTA is rejected');
  assert.ok(r.error.type && r.error.message, 'the error has a type and a message');
  console.log(`     ${r.error.type}: ${r.error.message}`);
  const again = await engine.diffExample();       // the runtime stays usable
  assert.equal(again.total_events, 1);
});

console.log('smoke test passed');
