#!/bin/bash
# launch a devtools script detached on the Helios login node: bash devtools/bg.sh bench_small
R=/net/scratch/hscra/plgrid/plgmkochanowski/assemblytrace_celegans
cd "$(dirname "$0")/.."
export SCRATCH=/net/scratch/hscra/plgrid/plgmkochanowski
export PATH=$R/env/asm/bin:$PATH
export PYTHONPATH=src
setsid nohup bash devtools/$1.sh > $R/$1.log 2>&1 < /dev/null &
disown
sleep 1
echo "launched $1 -> $R/$1.log"
