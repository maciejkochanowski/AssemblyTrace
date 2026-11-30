#!/bin/bash
# run one pytest selection and show the assertion lines: bash devtools/one.sh <file> <keyword>
cd "$(dirname "$0")/.."
export PYTHONPATH=src
python -m pytest -q "tests/$1" -k "$2" -p no:cacheprovider 2>&1 | grep -E '^E |passed|failed' | head -20
