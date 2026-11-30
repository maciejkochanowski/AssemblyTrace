#!/bin/bash
cd "$(dirname "$0")/.."
export PYTHONPATH=src
python -m pytest -q -p no:cacheprovider tests/test_readme_repeat_demo.py tests/test_release_acceptance.py::test_outside_checkout_bundle_imports_helpers_and_keeps_installed_core tests/test_project_acceptance.py 2>&1 | grep -E 'Error|assert |^E |stderr|stdout' | head -60
