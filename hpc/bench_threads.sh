#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.out
#SBATCH --error=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.err
# Usage: sbatch --job-name=... --cpus-per-task=C --constraint=... hpc/bench_threads.sh <thread list>
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
module load conda/26.3.2
cd /share/tuck/dktownse/prime-anneal
lscpu | grep "Model name"
for N in 200 400; do
    /share/tuck/dktownse/prime-anneal-venv/bin/python -u scripts/bench_threads.py "$N" "$1"
done
