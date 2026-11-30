#!/bin/bash
cd "$(dirname "$0")/.."
export PYTHONPATH=src
rm -rf examples/project /tmp/exaudit
python validation/make_example_project.py && du -sh examples/project
python -m assemblytrace scan examples/project --out-dir /tmp/exaudit --quiet --reconcile
cat /tmp/exaudit/attribution.tsv
python - <<'EOF'
import json
r = json.load(open('/tmp/exaudit/scan.json'))
for f in r['verdict']['findings']: print('-', f)
for a in r['adjudication']: print(a['a'], a['b'], a['summary'], a['panel'], [(s['source'], s['error_estimate']) for s in a['sources']])
print('reconciled', r.get('reconciled'))
for h in r['history']: print('history', h['chain'], h['summary'])
EOF
grep -v change_supported /tmp/exaudit/adjudication.tsv | head
python - <<'EOF'
import sys; sys.path.insert(0, 'validation')
import importlib.util, random
spec = importlib.util.spec_from_file_location('m', 'validation/make_example_project.py'); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
EOF
python -m assemblytrace verify examples/project --lock /tmp/exaudit/assemblytrace.lock.json | head -3
