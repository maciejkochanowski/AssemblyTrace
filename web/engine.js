// The Python side of the page: loads Pyodide, installs the AssemblyTrace wheel and runs
// runner.py. Used by worker.js in the browser and by tests/smoke_node.mjs under Node.
// Files are placed in the in-memory file system of the runtime; nothing is uploaded.

export const PYODIDE_VERSION = '314.0.8';
export const PYODIDE_URL = `https://cdn.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/`;

const BASE_PACKAGES = ['micropip', 'biopython'];
// pysam (7 MB) is loaded only for BAM or CRAM files: CRAM headers and the MD tags of
// indexed BAM need it. SAM and BAM headers are read without it.
const NEEDS_PYSAM = /\.(bam|cram)$/i;

export class EngineError extends Error {
  constructor(error) {
    super(error.message);
    this.type = error.type;
    this.traceback = error.traceback || '';
  }
}

// A relative path inside a project, without empty, "." or ".." parts.
export function cleanPath(path) {
  const parts = String(path).replace(/\\/g, '/').split('/').filter((p) => p && p !== '.');
  if (!parts.length || parts.includes('..')) throw new Error(`Unsafe file name: ${path}`);
  return parts.join('/');
}

// A single directory name for the project folder or a comparison input.
export function cleanName(name, fallback) {
  const n = String(name || '').replace(/[\\/\0]/g, '_').trim();
  return n && n !== '.' && n !== '..' ? n : fallback;
}

// Bytes in an ArrayBuffer of their own (safe to transfer to another thread).
function own(bytes) {
  return bytes.byteOffset === 0 && bytes.byteLength === bytes.buffer.byteLength ? bytes : bytes.slice();
}

export class Engine {
  // loadPyodide: the function from pyodide.mjs. readBytes(path) / readText(path) fetch a file of
  // the site (wheel.json, the wheel, runner.py, examples/). status(text) and log(line) report progress.
  constructor({ loadPyodide, readBytes, readText, status = () => {}, log = () => {}, indexURL }) {
    Object.assign(this, { loadPyodide, readBytes, readText, status, log, indexURL });
    this.mounts = [];
    this.audits = null;
    this.broken = false;
  }

  async init() {
    const t0 = Date.now();
    this.status('Downloading the Python runtime (about 20 MB on the first visit; the browser keeps it for later visits).');
    const options = { stdout: (l) => this.log(l), stderr: (l) => this.log(l) };
    if (this.indexURL) options.indexURL = this.indexURL;
    this.py = await this.loadPyodide(options);
    this.FS = this.py.FS;
    this.status('Loading Biopython.');
    await this.loadPackages(BASE_PACKAGES);
    const manifest = JSON.parse(await this.readText('wheel.json'));
    const wheel = manifest.wheel.split('/').pop();
    this.status(`Installing AssemblyTrace ${manifest.version}.`);
    this.FS.mkdirTree('/wheels');
    this.FS.writeFile(`/wheels/${wheel}`, await this.readBytes(manifest.wheel));
    await this.py.runPythonAsync(
      `import micropip\nawait micropip.install('emfs:/wheels/${wheel}', deps=False)`);
    this.FS.mkdirTree('/atweb');
    this.FS.writeFile('/atweb/atweb_runner.py', await this.readText('runner.py'));
    this.py.runPython("import sys\nif '/atweb' not in sys.path: sys.path.insert(0, '/atweb')");
    this.runner = this.py.pyimport('atweb_runner');
    this.info = {
      version: this.runner.version(),
      wheel,
      pyodide: this.py.version,
      python: this.runner.python_version(),
      seconds: (Date.now() - t0) / 1000,
    };
    return this.info;
  }

  async loadPackages(names) {
    for (let attempt = 1; attempt <= 3; attempt += 1) {
      const missing = names.filter((n) => !(n in this.py.loadedPackages));
      if (!missing.length) return;
      if (attempt > 1) await new Promise((resolve) => { setTimeout(resolve, 1500 * attempt); });
      await this.py.loadPackage(missing, { messageCallback: () => {}, errorCallback: (m) => this.log(m) });
    }
    const missing = names.filter((n) => !(n in this.py.loadedPackages));
    if (missing.length) throw new Error(`Could not download ${missing.join(', ')} from the Pyodide CDN.`);
  }

  // Remove an earlier run below `prefix` (unmount files mounted there, then delete).
  clear(prefix) {
    for (const m of this.mounts.filter((p) => p === prefix || p.startsWith(`${prefix}/`))) {
      try { this.FS.unmount(m); } catch (e) { /* already gone */ }
    }
    this.mounts = this.mounts.filter((p) => !(p === prefix || p.startsWith(`${prefix}/`)));
    this.runner.remove_tree(prefix);
  }

  // entries: [{path, blob?, bytes?, lastModified?}]. Browser files are mounted read-only
  // (WORKERFS reads them on demand, without a copy); other content is written to memory.
  async place(entries, root) {
    this.FS.mkdirTree(root);
    const items = entries.map((e) => ({ ...e, path: cleanPath(e.path) }));
    const workerfs = this.FS.filesystems && this.FS.filesystems.WORKERFS;
    if (workerfs && typeof FileReaderSync !== 'undefined' && items.every((e) => e.blob && !e.bytes)) {
      this.status(`Opening ${items.length === 1 ? 'the file' : `${items.length} files`} in place (read on demand, not copied).`);
      this.FS.mount(workerfs, { blobs: items.map((e) => ({ name: e.path, data: e.blob })) }, root);
      this.mounts.push(root);
    } else {
      for (const e of items) {
        const target = `${root}/${e.path}`;
        this.FS.mkdirTree(target.slice(0, target.lastIndexOf('/')));
        const bytes = e.bytes || new Uint8Array(await e.blob.arrayBuffer());
        this.FS.writeFile(target, bytes);
      }
    }
    for (const e of items) {           // keep modification times; the scan records them
      if (e.lastModified) {
        try { this.FS.utime(`${root}/${e.path}`, e.lastModified, e.lastModified); } catch (err) { /* optional */ }
      }
    }
    if (items.some((e) => NEEDS_PYSAM.test(e.path)) && !('pysam' in this.py.loadedPackages)) {
      this.status('Loading pysam for BAM/CRAM files (about 7 MB).');
      try {
        await this.loadPackages(['pysam']);
      } catch (err) {
        this.log(`pysam could not be loaded (${err.message}); alignment files are read without it.`);
      }
    }
  }

  // Run a synchronous runner function and turn a crash of the runtime into a clear message.
  call(fn, ...args) {
    if (this.broken) throw new EngineError({ type: 'RuntimeStopped', message: this.broken });
    try {
      return fn(...args);
    } catch (err) {
      const fatal = /fatal error|Aborted|out of memory|memory access out of bounds/i.test(String(err && err.message));
      if (fatal) {
        this.broken = 'The Python runtime stopped, most likely because the browser ran out of memory. '
          + 'Reload the page to start again, and use the command-line tool for data of this size.';
        throw new EngineError({ type: 'RuntimeStopped', message: this.broken, traceback: String(err.stack || err) });
      }
      throw new EngineError({ type: err.type || err.name || 'Error', message: err.message, traceback: String(err.stack || '') });
    }
  }

  // Audit a project: entries are its files, name is the project folder name.
  async audit(entries, name) {
    const folder = cleanName(name, 'project');
    this.clear('/work/audit');
    this.audits = null;
    const project = `/work/audit/${folder}`;
    const out = `/work/audit/${folder}-audit`;
    this.status(`Reading ${entries.length} file${entries.length === 1 ? '' : 's'}.`);
    await this.place(entries, project);
    this.status('Running the audit.');
    const t0 = Date.now();
    const r = JSON.parse(this.call(this.runner.audit, project, out, folder, `${folder}-audit`, (l) => this.log(l)));
    r.seconds = (Date.now() - t0) / 1000;
    r.folder = `${folder}-audit`;
    r.report = r.outputs.some((o) => o.path === 'report.html')
      ? this.FS.readFile(`${out}/report.html`, { encoding: 'utf8' }) : null;
    this.audits = { out, folder: r.folder };
    return r;
  }

  async exampleEntries() {
    const names = JSON.parse(await this.readText('examples/index.json')).files;
    const entries = [];
    for (const n of names) entries.push({ path: n, bytes: await this.readBytes(`examples/${n}`) });
    return entries;
  }

  async auditExample() {
    this.status('Fetching the example project.');
    return this.audit(await this.exampleEntries(), 'example_project');
  }

  // a, b: {path (file name), blob? | bytes?, lastModified?}
  async diff(a, b) {
    this.clear('/work/diff');
    const nameA = cleanName(a.path, 'a.fa');
    const nameB = cleanName(b.path, 'b.fa');
    this.status('Reading the two FASTA files.');
    await this.place([{ ...a, path: nameA }], '/work/diff/a');
    await this.place([{ ...b, path: nameB }], '/work/diff/b');
    this.status('Comparing the two versions.');
    const t0 = Date.now();
    const r = JSON.parse(this.call(this.runner.diff, `/work/diff/a/${nameA}`, `/work/diff/b/${nameB}`,
      '/work/diff/out', (l) => this.log(l)));
    r.seconds = (Date.now() - t0) / 1000;
    return r;
  }

  async diffExample() {
    const read = async (n) => ({ path: n, bytes: await this.readBytes(`examples/${n}`) });
    return this.diff(await read('assembly_before.fa'), await read('assembly_after.fa'));
  }

  // All outputs of the last audit as one ZIP (built in Python with zipfile).
  zip() {
    if (!this.audits) throw new Error('No audit has been run yet.');
    const proxy = this.call(this.runner.zip_outputs, this.audits.out, this.audits.folder);
    try {
      return { bytes: own(proxy.toJs()), name: `${this.audits.folder}.zip` };
    } finally {
      proxy.destroy();
    }
  }

  // One output file: which = 'audit' | 'diff', path relative to that output folder.
  file(which, path) {
    const base = which === 'diff' ? '/work/diff/out' : this.audits && this.audits.out;
    if (!base) throw new Error('No audit has been run yet.');
    return own(this.FS.readFile(`${base}/${cleanPath(path)}`));
  }
}
