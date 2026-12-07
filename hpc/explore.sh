#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --constraint=broadwell|cascadelake
#SBATCH --output=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.out
#SBATCH --error=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.err
# A requeued job (scavenger preemption) keeps its id: append, don't overwrite.
#SBATCH --open-mode=append
# SIGUSR1 to the batch shell 2 min before the time limit; python is exec'd
# below so it is that shell and checkpoints + exits cleanly (status 3).
#SBATCH --signal=B:USR1@120
# One SLS search per job. --job-name, --cpus-per-task, --mem and --time are
# set by hpc/submit_explore.sh; arguments go to scripts/phase3_explore.py.
# Exit status 3 = stopped by a signal, checkpoint saved, no result yet.
# The build is -march=native on Broadwell, so Haswell nodes are excluded.
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
module load conda/26.3.2
cd /share/tuck/dktownse/prime-anneal
lscpu | grep "Model name"
exec /share/tuck/dktownse/prime-anneal-venv/bin/python -u scripts/phase3_explore.py \
    --threads "$SLURM_CPUS_PER_TASK" "$@"
