#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --constraint=broadwell
#SBATCH --output=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.out
#SBATCH --error=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.err
# --job-name, --cpus-per-task, --mem and --time are set per group by
# hpc/submit_pilot2.sh. Usage: sbatch [...] hpc/pilot2.sh <group> [extra phase3_pilot2.py
# options; a later --out overrides the default results directory]
#
# Every search run is single-threaded; phase3_pilot2.py runs a pool of
# $SLURM_CPUS_PER_TASK of them. The BLAS/OpenMP caps keep numpy from
# starting extra threads inside each worker.
set -euo pipefail
GROUP=$1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
module load conda/26.3.2
VENV=/share/tuck/dktownse/prime-anneal-venv
cd /share/tuck/dktownse/prime-anneal
lscpu | grep "Model name"
$VENV/bin/python -u scripts/phase3_pilot2.py --group "$GROUP" \
    --out /share/tuck/dktownse/prime-anneal/results/phase3_pilot2 \
    --workers "$SLURM_CPUS_PER_TASK" "${@:2}"
