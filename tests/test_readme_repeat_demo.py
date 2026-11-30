"""The README's repeat example must execute with its distributed input."""
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.mark.parametrize('operation', ['normalize-indels'])
def test_readme_repeat_demo_runs_with_bundled_json(tmp_path, operation):
    root = Path(__file__).resolve().parents[1]
    output = tmp_path / 'result.json'
    command = [sys.executable, '-m', 'assemblytrace', operation,
               str(root / 'examples/repeat_variants.json'),
               '--reference', str(root / 'examples/repeat_ref.fa'), '--output', str(output)]
    env = os.environ.copy()
    env.pop('PYTHONPATH', None)
    env['PYTHONNOUSERSITE'] = '1'
    result = subprocess.run(command, cwd=tmp_path, env=env, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    observed = json.loads(output.read_text())
    assert observed['variants'][0]['original_ref_pos'] == 6
    assert observed['variants'][0]['ref_pos'] == 2
