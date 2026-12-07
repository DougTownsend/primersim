#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.out
#SBATCH --error=/share/tuck/dktownse/prime-anneal/logs/slurm.%x.%j.err
# A/B profile of a development build against the production module, on one
# node. DEV (an rsync copy of the working tree, separate from the
# production tree) is built in place (-march=native, or $PRIMERSIM_MARCH if
# exported at submission, e.g. broadwell to match production) and
# tested; then profile_sls_step.py runs with the production module and with
# the dev module. Production's primersim/_core*.so is never touched.
# Partition, QOS, constraint, cpus, mem and time on the sbatch command line;
# extra arguments go to profile_sls_step.py (e.g. --N 3200 --steps 20).
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
module load conda/26.3.2
VENV=/share/tuck/dktownse/prime-anneal-venv
PROD=/share/tuck/dktownse/prime-anneal
DEV=/share/tuck/dktownse/prime-anneal-dev
lscpu | grep -E "Model name|^CPU\(s\)|Socket"
cd "$DEV"
MAX_JOBS=16 PRIMERSIM_NATIVE=1 $VENV/bin/python setup.py build_ext --inplace --force > build.log 2>&1 \
    || { tail -40 build.log >&2; exit 1; }
cd /tmp
which_pkg() { $VENV/bin/python -c "import primersim; print(primersim.__file__)"; }
export PYTHONPATH=$DEV
case $(which_pkg) in "$DEV"/*) ;; *) echo "dev package not first on path" >&2; exit 1 ;; esac
$VENV/bin/python "$DEV/tests/test_design.py"
echo; echo "=== PRODUCTION module ($PROD)"
export PYTHONPATH=$PROD
case $(which_pkg) in "$PROD"/*) ;; *) echo "prod package not first on path" >&2; exit 1 ;; esac
$VENV/bin/python -u "$DEV/scripts/profile_sls_step.py" --threads "$SLURM_CPUS_PER_TASK" "$@"
echo; echo "=== DEV module ($DEV)"
export PYTHONPATH=$DEV
$VENV/bin/python -u "$DEV/scripts/profile_sls_step.py" --threads "$SLURM_CPUS_PER_TASK" "$@"
