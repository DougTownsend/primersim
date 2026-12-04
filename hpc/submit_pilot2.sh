#!/bin/bash
# Submit the long pilot (pilot 2): one Slurm job per optimizer group.
# Run on the login node from /share/tuck/dktownse/prime-anneal.
#
# Cores are sized so the runs pack (longest first) with little idle time:
#   group        runs                              cores  wall (budget)
#   A-sls/B-sls  12 x 80 min (N=50) + 12 x 32 min    18    80 min
#   A-sa/B-sa    3x80 + 3x40 + 3x32 + 3x16 min        6    88 min
#   A-primergen  3 x 80 + 3 x 32 min                  3   112 min
#   Aprime-*     3 x 20 + 3 x 8 min                   3    28 min  (after its A job)
# Time limits add ~40% for Broadwell overrun, final evaluation and tau.
set -euo pipefail
cd /share/tuck/dktownse/prime-anneal
mkdir -p logs results/phase3_pilot2
sub() { sbatch --parsable --job-name="p2_$1" "${@:2}" hpc/pilot2.sh "$1"; }
A_SLS=$(sub A-sls       --cpus-per-task=18 --mem=6G --time=02:00:00)
B_SLS=$(sub B-sls       --cpus-per-task=18 --mem=6G --time=02:00:00)
A_SA=$(sub A-sa         --cpus-per-task=6  --mem=3G --time=02:15:00)
B_SA=$(sub B-sa         --cpus-per-task=6  --mem=3G --time=02:15:00)
A_PG=$(sub A-primergen  --cpus-per-task=3  --mem=2G --time=02:45:00)
AP_SA=$(sub Aprime-sa   --cpus-per-task=3  --mem=2G --time=00:45:00 --dependency=afterok:$A_SA)
AP_SLS=$(sub Aprime-sls --cpus-per-task=3  --mem=2G --time=00:45:00 --dependency=afterok:$A_SLS)
echo "A-sls=$A_SLS B-sls=$B_SLS A-sa=$A_SA B-sa=$B_SA A-primergen=$A_PG Aprime-sa=$AP_SA Aprime-sls=$AP_SLS" \
    | tee -a results/phase3_pilot2/job_ids.txt
