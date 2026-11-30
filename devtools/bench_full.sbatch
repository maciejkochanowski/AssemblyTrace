#!/bin/bash
#SBATCH -J at_judge
#SBATCH -A plgsoa27eupahw-cpu
#SBATCH -p plgrid
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=32G
#SBATCH -t 24:00:00
#SBATCH -o /net/scratch/hscra/plgrid/plgmkochanowski/assemblytrace_celegans/logs/judge.%j.out
#SBATCH -e /net/scratch/hscra/plgrid/plgmkochanowski/assemblytrace_celegans/logs/judge.%j.err
set -uo pipefail
R=/net/scratch/hscra/plgrid/plgmkochanowski/assemblytrace_celegans
export PATH=$R/env/asm/bin:$PATH
cp -r $R/dev/AssemblyTrace $R/bench/code_snapshot_$SLURM_JOB_ID      # the benchmark runs on a frozen copy
cd $R/bench/code_snapshot_$SLURM_JOB_ID
export PYTHONPATH=src
python -u validation/judge_benchmark.py $R/bench/ecoli.fa --out $R/bench/judge_ecoli \
  --changes 300 3000 --depth 2 5 10 20 40 --profiles illumina ont --replicates 3 --threads 8
echo JUDGE_DONE
