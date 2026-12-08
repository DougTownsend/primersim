#!/bin/bash
# Exploration, SLS only, one seed (0) per N, one search per job.
# MER=16 (default): 16-mers, GC 6-10, Ta 56.5 C -> results/explore16, jobs X16_*
# MER=20: 20-mers, GC 8-12, Ta 63 C (the original pilot/large-N settings)
#         -> results/explore20, jobs X20_*
# CONSTRAINT=<feature> (optional) overrides hpc/explore.sh's broadwell|cascadelake.
# Per N: A -> A' (2 cores; re-pairing does not use threads);
#        B from random primers. B is sequence-only (no re-pointing/swaps).
#        (B from A' was dropped on 2026-12-04; --one BfromAp still works.)
# Threads per A/B search: 4 (N <= 50), 8 (100), 16 (200-3200).
# N=6400 (8 Dec): run with -p compute_partners --qos=scavenger -c 192 --requeue.
# N=3200: 4-day jobs (QOS normal) that time out and resume; queue resumes
# with --one ... --dependency=afterany:<id>.
# A' samples at most 800 re-pairing candidates per step (all of them at N <= 100).
# Each search stops at a plateau (best F gains < 0.01 over the last 25% of
# its time, not before 30 min) or at its cap.
# A killed search resumes from its checkpoint when resubmitted with the same
# settings (scripts/phase3_explore.py does this automatically).
# Usage: hpc/submit_explore.sh <N> [<N> ...]
#        hpc/submit_explore.sh --one <arm> <N> [sbatch options...]
#            one job with the same settings, no dependencies (to resume a
#            killed search, or rerun one arm); arm A|Aprime|BfromAp|B.
#            Later sbatch options override the defaults, e.g. a shorter
#            --time=1-00:00:00 --qos=normal; a search that times out resumes
#            from its checkpoint when resubmitted (the cap counts total search
#            time). An A that times out cancels an afterok A' (Hazel uses
#            kill_invalid_depend), so submit A' after A has finished.
set -euo pipefail
cd /share/tuck/dktownse/prime-anneal
MER=${MER:-16}
case $MER in
    16) RULES=(--length 16 --gc 6 10 --ta 56.5) ;;
    20) RULES=(--length 20 --gc 8 12 --ta 63) ;;
    *) echo "MER must be 16 or 20" >&2; exit 1 ;;
esac
OUT=/share/tuck/dktownse/prime-anneal/results/explore$MER
mkdir -p logs "$OUT"
COMMON=("${RULES[@]}" --seed 0 --out "$OUT")
CONS=(); [ -n "${CONSTRAINT:-}" ] && CONS=(--constraint="$CONSTRAINT")
declare -A CAP=([25]=3 [50]=6 [100]=12 [200]=24 [400]=72 [800]=88 [1600]=216 [3200]=432 [6400]=864)       # hours
declare -A LIMIT=([25]=03:30:00 [50]=07:00:00 [100]=14:00:00 [200]=1-03:00:00 [400]=3-12:00:00 [800]=4-00:00:00 [1600]=10-00:00:00 [3200]=4-00:00:00 [6400]=4-00:00:00)
declare -A MEM=([25]=1G [50]=1G [100]=2G [200]=2G [400]=4G [800]=2G [1600]=6G [3200]=20G [6400]=48G)
declare -A CPUS=([25]=4 [50]=4 [100]=8 [200]=16 [400]=16 [800]=16 [1600]=16 [3200]=16 [6400]=16)
declare -A QOS=([25]=normal [50]=normal [100]=normal [200]=normal [400]=normal [800]=normal [1600]=long [3200]=normal [6400]=normal)
sub() {  # sub <arm> <N> <cpus> [sbatch options...]
    local arm=$1 N=$2 c=$3; shift 3
    sbatch --parsable --job-name="X${MER}_${arm}_N${N}" --cpus-per-task="$c" --mem="${MEM[$N]}" \
        --time="${LIMIT[$N]}" --qos="${QOS[$N]}" "${CONS[@]}" "$@" hpc/explore.sh --arm "$arm" --N "$N" --cap-hours "${CAP[$N]}" "${COMMON[@]}"
}
if [ "${1:-}" = "--one" ]; then
    arm=$2 N=$3; shift 3
    [ -n "${CAP[$N]:-}" ] || { echo "no settings for N=$N" >&2; exit 1; }
    c=${CPUS[$N]}; [ "$arm" = Aprime ] && c=2
    J=$(sub "$arm" "$N" "$c" "$@")
    echo "N=$N $arm=$J (--one)" | tee -a "$OUT/job_ids.txt"
    exit 0
fi
for N in "$@"; do
    [ -n "${CAP[$N]:-}" ] || { echo "no settings for N=$N" >&2; exit 1; }
    A=$(sub A "$N" "${CPUS[$N]}")
    AP=$(sub Aprime "$N" 2 --dependency=afterok:$A)
    B=$(sub B "$N" "${CPUS[$N]}")
    echo "N=$N A=$A Aprime=$AP B=$B" | tee -a "$OUT/job_ids.txt"
done
