#!/bin/bash
# Arm B started from the A'-SLS result of the same (N, seed): tests whether
# B's deficit is a search problem (large space, many local optima) rather
# than a limit of the B formulation. Budget 0.5 L per run, seeds 0-2.
#   B-fromAp-sls  SLS config c3                  (1 run per (N, seed))
#   B-fromAp-sa   SA, p0 = 0.3 and p0 = 0.05     (2 runs per (N, seed))
# Results go next to their sources: N = 25/50 in phase3_pilot2,
# N >= 100 in phase3_largeN. N = 200 waits for its A'-SLS job (2247266).
# Usage: hpc/submit_fromAp.sh [--with-200]
set -euo pipefail
cd /share/tuck/dktownse/prime-anneal
P2=/share/tuck/dktownse/prime-anneal/results/phase3_pilot2
LN=/share/tuck/dktownse/prime-anneal/results/phase3_largeN
mkdir -p logs
sub() {  # sub <name> <cpus> <mem> <time> <out> [sbatch options...] -- <pilot options...>
    local name=$1 c=$2 m=$3 t=$4 out=$5; shift 5
    local sb=()
    while [ $# -gt 0 ] && [ "$1" != "--" ]; do sb+=("$1"); shift; done
    [ $# -gt 0 ] && shift
    sbatch --parsable --job-name="$name" --cpus-per-task="$c" --mem="$m" --time="$t" "${sb[@]}" \
        hpc/pilot2.sh "$@" --seeds 0 1 2 --out "$out"
}
# N = 25+50: 3 runs x 2400 s + 3 x 960 s per seed-set; packs to ~56 min.
S1=$(sub F_sls_N25-50 3 1G 01:30:00 "$P2" -- B-fromAp-sls --sizes 25 50)
S2=$(sub F_sa_N25-50  6 2G 01:30:00 "$P2" -- B-fromAp-sa  --sizes 25 50)
# N = 100: 0.5 L = 2.67 h.
S3=$(sub F_sls_N100 3 1G 03:30:00 "$LN" -- B-fromAp-sls --sizes 100)
S4=$(sub F_sa_N100  6 2G 03:30:00 "$LN" -- B-fromAp-sa  --sizes 100)
echo "B-fromAp N25-50 sls=$S1 sa=$S2; N100 sls=$S3 sa=$S4" | tee -a "$LN/job_ids.txt" >> "$P2/job_ids.txt"
if [ "${1:-}" = "--with-200" ]; then
    # N = 200: 0.5 L = 10.67 h, after A'-SLS N = 200 (2247266) succeeds.
    S5=$(sub F_sls_N200 3 1G 14:00:00 "$LN" --dependency=afterok:2247266 -- B-fromAp-sls --sizes 200)
    S6=$(sub F_sa_N200  6 2G 14:00:00 "$LN" --dependency=afterok:2247266 -- B-fromAp-sa  --sizes 200)
    echo "B-fromAp N200 sls=$S5 sa=$S6" | tee -a "$LN/job_ids.txt"
fi
cat "$LN/job_ids.txt" | tail -2
