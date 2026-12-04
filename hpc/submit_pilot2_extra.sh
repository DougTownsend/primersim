#!/bin/bash
# Pilot 2 additions: arm B with primergen-style unit descent (B-unit) and with
# descent at tau = 1/ln 10 (B-sym; judges a move on address u by what u
# suffers and inflicts). 3 x 80 + 3 x 32 min per group on 3 cores = ~112 min.
set -euo pipefail
cd /share/tuck/dktownse/prime-anneal
sub() { sbatch --parsable --job-name="p2_$1" "${@:2}" hpc/pilot2.sh "$1"; }
B_UNIT=$(sub B-unit --cpus-per-task=3 --mem=1G --time=02:45:00)
B_SYM=$(sub B-sym   --cpus-per-task=3 --mem=1G --time=02:45:00)
echo "B-unit=$B_UNIT B-sym=$B_SYM" | tee -a results/phase3_pilot2/job_ids.txt
