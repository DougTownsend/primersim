#!/bin/bash
# SA counterparts of the completed 16-mer SLS exploration runs (seed 0).
# Each SA job gets the wall-clock time its SLS run used (the SA budget is
# also the length of its geometric cooling schedule), the same thread count,
# and the same CPU type the SLS run landed on. A' and B-from-A' SA start from
# the same SLS source results as their SLS counterparts. SA settings: pilot
# 2's (p0 0.3, A' 0.8; final ratio 1e-4). Rows generated 2026-12-04 from
# results/explore16/explore_*_sls_*.json and the jobs' logs.
# Usage: hpc/submit_explore_sa.sh [arm ...]   (default: every row)
set -euo pipefail
cd /share/tuck/dktownse/prime-anneal
OUT=/share/tuck/dktownse/prime-anneal/results/explore16
mkdir -p logs
COMMON=(--alg sa --length 16 --gc 6 10 --ta 56.5 --seed 0 --out "$OUT")
# arm N threads sls_minutes constraint mem time_limit (= 1.1 x budget + 15 min)
ROWS=$(cat <<'T'
A          25  4   31.7 broadwell   1G 00:50:00
A          50  4   30.5 cascadelake 1G 00:49:00
A         100  8   56.5 cascadelake 1G 01:18:00
A         200 16   76.2 cascadelake 1G 01:39:00
Aprime     25  2   30.0 broadwell   1G 00:49:00
Aprime     50  2   92.2 broadwell   1G 01:57:00
Aprime    200  2   30.0 broadwell   1G 00:49:00
B          25  4   30.0 cascadelake 1G 00:49:00
B          50  4   31.0 cascadelake 1G 00:50:00
B         100  8   32.0 cascadelake 1G 00:51:00
B         200 16   92.8 cascadelake 1G 01:58:00
B         400 16  396.6 broadwell   2G 07:32:00
BfromAp    25  4   30.0 broadwell   1G 00:49:00
BfromAp    50  4   30.0 broadwell   1G 00:49:00
BfromAp   200 16   30.5 broadwell   1G 00:49:00
T
)
ARMS=" ${*:-A Aprime B BfromAp} "
while read -r arm N c mins cons mem lim; do
    [[ "$ARMS" == *" $arm "* ]] || continue
    hours=$(python3 -c "print(round($mins / 60, 4))")
    J=$(sbatch --parsable --job-name="X16sa_${arm}_N${N}" --cpus-per-task="$c" --mem="$mem" \
        --time="$lim" --constraint="$cons" hpc/explore.sh \
        --arm "$arm" --N "$N" --cap-hours "$hours" "${COMMON[@]}")
    echo "SA $arm N=$N budget ${mins} min ($cons, $c threads): $J" | tee -a "$OUT/job_ids.txt"
done <<< "$ROWS"
