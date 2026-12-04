#!/bin/bash
# Large-N runs (N = 100, 200; seeds 0-2): one Slurm job per (optimizer, N),
# 3 cores = one run per seed. Settings frozen from pilot 2:
#   A-sls: SLS config c2 (m 16, noise 0.02)   B-sls: c3 (m 16, noise 0.1)
#   SA: full budget only (no L/2 runs)        A': 0.25 L, after its A job
# Budget L (4x per doubling from N = 50): N = 100 5.33 h, N = 200 21.33 h.
# Time limits add ~30% for Broadwell variation, cache build and evaluation.
set -euo pipefail
cd /share/tuck/dktownse/prime-anneal
OUT=/share/tuck/dktownse/prime-anneal/results/phase3_largeN
mkdir -p logs "$OUT"
declare -A T_MAIN=([100]=07:00:00 [200]=1-04:00:00) T_AP=([100]=02:00:00 [200]=07:30:00)
sub() {  # sub <group> <N> <time> [sbatch options...] -- [pilot options...]
    local g=$1 N=$2 t=$3; shift 3
    local sb=() py=()
    while [ $# -gt 0 ] && [ "$1" != "--" ]; do sb+=("$1"); shift; done
    [ $# -gt 0 ] && shift; py=("$@")
    sbatch --parsable --job-name="L_${g}_N${N}" --cpus-per-task=3 --mem=1G --time="$t" "${sb[@]}" \
        hpc/pilot2.sh "$g" --sizes "$N" --seeds 0 1 2 --out "$OUT" "${py[@]}"
}
for N in 100 200; do
    A_SLS=$(sub A-sls "$N" "${T_MAIN[$N]}" -- --sls-configs 2)
    B_SLS=$(sub B-sls "$N" "${T_MAIN[$N]}" -- --sls-configs 3)
    A_SA=$(sub A-sa "$N" "${T_MAIN[$N]}" -- --sa-fractions 1.0)
    B_SA=$(sub B-sa "$N" "${T_MAIN[$N]}" -- --sa-fractions 1.0)
    A_PG=$(sub A-primergen "$N" "${T_MAIN[$N]}")
    AP_SA=$(sub Aprime-sa "$N" "${T_AP[$N]}" --dependency=afterok:$A_SA)
    AP_SLS=$(sub Aprime-sls "$N" "${T_AP[$N]}" --dependency=afterok:$A_SLS)
    echo "N=$N A-sls=$A_SLS B-sls=$B_SLS A-sa=$A_SA B-sa=$B_SA A-primergen=$A_PG Aprime-sa=$AP_SA Aprime-sls=$AP_SLS" \
        | tee -a "$OUT/job_ids.txt"
done
