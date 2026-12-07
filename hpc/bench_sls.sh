#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.out
#SBATCH --error=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.err
# SLS step benchmark (scripts/bench_sls_step.py): serial vs parallel candidate
# evaluation at one thread count = --cpus-per-task. Partition, QOS,
# constraint, cpus, mem and time are given on the sbatch command line.
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
module load conda/26.3.2
cd /share/tuck/dktownse/prime-anneal
lscpu | grep -E "Model name|^CPU\(s\)|Socket"
exec /share/tuck/dktownse/prime-anneal-venv/bin/python -u scripts/bench_sls_step.py \
    --threads "$SLURM_CPUS_PER_TASK" "$@"
