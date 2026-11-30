#!/bin/bash
cd "$(dirname "$0")/.."
export PYTHONPATH=src
R=/net/scratch/hscra/plgrid/plgmkochanowski/assemblytrace_celegans/bench/judge_ecoli
ls $R
python validation/figures.py judge $R/judge_benchmark.jsonl $R/figure_judge && cat $R/figure_judge_summary.tsv
