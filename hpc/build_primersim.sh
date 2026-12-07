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
# (-march=native via PRIMERSIM_NATIVE=1) and run test_design.py and
# test_primersim.py (parity with the C++ regression output; needs 8 cores)
# against it. Dependencies were pip-installed into the venv on the login
# node (compute nodes may lack internet), hence no pip build isolation.
#
# Safe while other jobs run: the module is built and tested in a private
# directory and only then renamed over primersim/_core*.so (an atomic
# rename on the same filesystem). Running jobs keep the copy they loaded;
# jobs that start later load the new one. Overwriting the .so in place
# (pip install -e) could crash running jobs. Tests failing -> no swap.
# The venv's editable install (pip install -e .) must already exist.
set -euo pipefail
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MAX_JOBS=$SLURM_CPUS_PER_TASK
module load conda/26.3.2
VENV=/share/tuck/dktownse/prime-anneal-venv
REPO=/share/tuck/dktownse/prime-anneal
cd $REPO
lscpu | grep -E "Model name|^CPU\(s\)"
mkdir -p build
TMP=$(mktemp -d $REPO/build/swap.XXXXXX)
PRIMERSIM_NATIVE=1 $VENV/bin/python setup.py build_ext --build-lib "$TMP/lib" --build-temp "$TMP/tmp"
SO=$(ls "$TMP"/lib/primersim/_core*.so)
mkdir -p "$TMP/pkg"
cp -r primersim "$TMP/pkg/"
cp "$SO" "$TMP/pkg/primersim/"
cd /tmp
export PYTHONPATH=$TMP/pkg
$VENV/bin/python -c "import primersim; print('testing', primersim.__file__)"
case $($VENV/bin/python -c "import primersim; print(primersim.__file__)") in
    "$TMP"/*) ;;
    *) echo "tests would not use the new build; not swapping" >&2; exit 1 ;;
esac
rc=0
$VENV/bin/python $REPO/tests/test_design.py || rc=1
$VENV/bin/python $REPO/tests/test_primersim.py || rc=1
unset PYTHONPATH
if [ $rc -ne 0 ]; then echo "tests failed; module NOT replaced ($TMP kept)" >&2; exit $rc; fi
DEST=$REPO/primersim/$(basename "$SO")
cp "$SO" "$DEST.new"
mv -f "$DEST.new" "$DEST"
md5sum "$SO" "$DEST"
rm -rf "$TMP"
echo "installed $DEST"
