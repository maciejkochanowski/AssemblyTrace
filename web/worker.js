// Runs Pyodide and AssemblyTrace off the main thread, so the page stays responsive and can
// show progress. Messages: see app.js. Files arrive as File objects and are read here.
import { Engine, PYODIDE_URL } from './engine.js';

const site = new URL('./', self.location.href);

async function fetchOk(path) {
  const response = await fetch(new URL(path, site), { cache: path === 'wheel.json' ? 'no-cache' : 'default' });
  if (!response.ok) throw new Error(`Could not download ${path} (HTTP ${response.status}).`);
  return response;
}

const post = (message, transfer) => self.postMessage(message, transfer || []);

const engine = new Engine({
  loadPyodide: async (options) => {
    const { loadPyodide } = await import(`${PYODIDE_URL}pyodide.mjs`);
    return loadPyodide({ ...options, indexURL: PYODIDE_URL });
  },
  readBytes: async (path) => new Uint8Array(await (await fetchOk(path)).arrayBuffer()),
  readText: async (path) => (await fetchOk(path)).text(),
  status: (text) => post({ type: 'status', text }),
  log: (text) => post({ type: 'log', text }),
});

const describe = (err) => ({
  type: err.type || err.name || 'Error',
  message: err.message || String(err),
  traceback: err.traceback || '',
});

const ready = engine.init().then(
  (info) => { post({ type: 'ready', info }); return true; },
  (err) => { post({ type: 'fatal', error: describe(err) }); return false; },
);

async function handle(msg) {
  if (!(await ready)) throw new Error('The Python runtime did not start.');
  switch (msg.op) {
    case 'audit':
      return engine.audit(msg.files.map((f) => ({ path: f.path, blob: f.file, lastModified: f.file.lastModified })), msg.name);
    case 'example':
      return engine.auditExample();
    case 'diff':
      return engine.diff(
        { path: msg.a.name, blob: msg.a, lastModified: msg.a.lastModified },
        { path: msg.b.name, blob: msg.b, lastModified: msg.b.lastModified },
      );
    case 'diff-example':
      return engine.diffExample();
    case 'zip': {
      const z = engine.zip();
      return { name: z.name, bytes: z.bytes, transfer: [z.bytes.buffer] };
    }
    case 'file': {
      const bytes = engine.file(msg.which, msg.path);
      return { bytes, transfer: [bytes.buffer] };
    }
    default:
      throw new Error(`Unknown request: ${msg.op}`);
  }
}

let queue = Promise.resolve();          // one request at a time, in arrival order
self.onmessage = (event) => {
  const msg = event.data;
  queue = queue.then(async () => {
    try {
      const result = await handle(msg);
      const transfer = result && result.transfer;
      if (transfer) delete result.transfer;
      post({ type: 'done', id: msg.id, result }, transfer);
    } catch (err) {
      post({ type: 'failed', id: msg.id, error: describe(err) });
    }
  });
};
