#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --constraint=broadwell|cascadelake
#SBATCH --output=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.out
#SBATCH --error=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.err
# One SLS search per job. --job-name, --cpus-per-task, --mem and --time are
# set by hpc/submit_explore.sh; arguments go to scripts/phase3_explore.py.
# The build is -march=native on Broadwell, so Haswell nodes are excluded.
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
module load conda/26.3.2
cd /share/tuck/dktownse/prime-anneal
lscpu | grep "Model name"
/share/tuck/dktownse/prime-anneal-venv/bin/python -u scripts/phase3_explore.py \
    --threads "$SLURM_CPUS_PER_TASK" "$@"
