#!/bin/bash
cd "$(dirname "$0")/.."
export PYTHONPATH=src
B=/net/scratch/hscra/plgrid/plgmkochanowski/assemblytrace_celegans/bench
timeout 1200 python validation/judge_benchmark.py judge $B/ecoli.fa --out /tmp/jb --changes 300 --depth 5 20 --replicates 1 --threads 4 2>&1 | tail -8
