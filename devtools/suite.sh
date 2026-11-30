#!/bin/bash
# full regression suite on the synced tree (Helios login node)
cd "$(dirname "$0")/.."
export PYTHONPATH=src
python validation/validate_project_acceptance.py --worker environment --worker-paths '[]' --worker-output /tmp/env.json 2>&1 | tail -3
python -m pytest -q -p no:cacheprovider --deselect tests/test_environment_matrix.py 2>&1 | tail -12
