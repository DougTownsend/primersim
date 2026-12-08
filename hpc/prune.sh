#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --constraint=broadwell|cascadelake
#SBATCH --output=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.out
#SBATCH --error=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.err
# Greedy worst-address pruning (scripts/prune_worst.py). Arguments go to the
# script; threads = --cpus-per-task. Job name, cpus, mem, time on sbatch.
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
module load conda/26.3.2
cd /share/tuck/dktownse/prime-anneal
lscpu | grep "Model name"
exec /share/tuck/dktownse/prime-anneal-venv/bin/python -u scripts/prune_worst.py \
    --threads "$SLURM_CPUS_PER_TASK" "$@"
