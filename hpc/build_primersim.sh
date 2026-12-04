#!/bin/bash
#SBATCH --job-name=pa_build
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --constraint=broadwell
#SBATCH --output=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.out
#SBATCH --error=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.err

# Compile primersim's C++ extension on the node type the pilot runs on
# (-march=native via PRIMERSIM_NATIVE=1), then run test_design.py as a
# smoke test, plus test_primersim.py (parity with
# the C++ regression output; needs 8 cores). Dependencies were pip-installed into the venv on the login
# node (compute nodes may lack internet), hence --no-build-isolation.
set -euo pipefail
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MAX_JOBS=$SLURM_CPUS_PER_TASK
module load conda/26.3.2
VENV=/share/tuck/dktownse/prime-anneal-venv
cd /share/tuck/dktownse/prime-anneal
lscpu | grep -E "Model name|^CPU\(s\)"
PRIMERSIM_NATIVE=1 $VENV/bin/pip install --no-build-isolation --no-deps -e .
cd /tmp
rc=0
$VENV/bin/python /share/tuck/dktownse/prime-anneal/tests/test_design.py || rc=1
$VENV/bin/python /share/tuck/dktownse/prime-anneal/tests/test_primersim.py || rc=1
exit $rc
