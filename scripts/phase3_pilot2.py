#!/usr/bin/env python3
"""Phase three, long pilot (pilot 2): one optimizer group per invocation.

Runs one group of searches on the cores of one Slurm job, so each
optimizer is its own job and results appear as each job finishes.
Descent and A-shared are dropped (see phase_three_handoff.md); budgets
are 16x the first pilot's: L = 1920 s at N = 25, 4800 s at N = 50.

groups (runs = sizes x seeds x variants):
  A-sls        arm A-unique, SLS, all 4 configurations at L      (24 runs)
  B-sls        arm B, SLS, all 4 configurations at L             (24 runs)
  A-sa         arm A-unique, SA at L and L/2                     (12 runs)
  B-sa         arm B, SA at L and L/2                            (12 runs)
  A-primergen  arm A-unique, primergen reference at L            ( 6 runs)
  Aprime-sa    A' (pairing stage) from each A-sa (L) result, SA, 0.25 L   ( 6 runs)
  Aprime-sls   A' from the best A-sls configuration, SLS, 0.25 L          ( 6 runs)
  B-unit       arm B, unit descent (primergen's loop and own-score
               acceptance, with the address as the unit) at L      ( 6 runs)
  B-sym        arm B, descent with global acceptance at tau = 1/ln 10, i.e.
               F = -log10(sum of all pair weights): a move on address u is
               judged by what u suffers and what it inflicts, equally   ( 6 runs)
  B-fromAp-sls arm B started from the A'-SLS result of the same (N, seed),
               SLS config c3, at BFROMAP_FRACTION x L                  ( 6 runs)
  B-fromAp-sa  as above with SA at p0 = 0.3 (tuned) and p0 = 0.05 (cold,
               refinement of the start), BFROMAP_FRACTION x L          (12 runs)

The Aprime and B-fromAp groups read their sources from the results directory, so
submit them with --dependency=afterok on the matching A job.

SLS runs are anytime: the trace gives the curve at every shorter budget,
so one run per configuration covers the budget question. SA's cooling
schedule is tied to its budget, hence separate L and L/2 runs.

Every run is single-threaded; the pool size is $SLURM_CPUS_PER_TASK
(or --workers). Runs are started longest first.

Run:  python scripts/phase3_pilot2.py --group A-sls --out results/phase3_pilot2
"""
from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import os
import statistics
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import phase3_pilot as p1  # noqa: E402  (worker, name_of, calibrate_tau, SLS_CONFIGS)

SIZES = (25, 50)
SEEDS = (0, 1, 2)
# 16x the first pilot's budgets at N = 25 / 50; 4x per doubling beyond that
# (the pilot showed 2.5x per doubling from 25 to 50 kept convergence timing
# about the same for B and slightly later for A).
L = {25: 1920.0, 50: 4800.0, 100: 19200.0, 200: 76800.0}
SLS_CONFIG_IDX = None   # None = all of p1.SLS_CONFIGS (set by --sls-configs)
SA_FRACTIONS = (1.0, 0.5)
APRIME_FRACTION = 0.25
# SA's choice was identical in both earlier tunings (1x and 4x budgets).
SA_PARAMS = {"p0": 0.3, "final_ratio": 1e-4}
# A' tuning saturated in both earlier pilots (all configurations tie).
APRIME_PARAMS = {"sa": {"p0": 0.8, "final_ratio": 1e-4},
                 "sls": {"m": 16, "noise": 0.1, "w": 0.2}}
# tau is a fixed rule over random starts; recomputed per job (deterministic).
GROUPS = ("A-sls", "B-sls", "A-sa", "B-sa", "A-primergen", "Aprime-sa", "Aprime-sls",
          "B-unit", "B-sym", "B-fromAp-sls", "B-fromAp-sa")
# B seeded from A': budget fraction, SLS configuration, SA starting temperatures.
BFROMAP_FRACTION = 0.5
BFROMAP_SLS_CONFIG = 3
BFROMAP_SA_P0 = {"p03": 0.3, "p005": 0.05}
APRIME_SOURCE_PATTERN = "main_Aprime_unique_sls_N{N}_s{seed}_from_c*.json"
# B-sym's tau: softmin at 1/ln(10) equals -log10 of the summed pair weights.
TAU_SYM = 1.0 / math.log(10.0)


def base(arm, alg, N, seed, budget, tau, params, tag, group):
    # pointer_moves: these runs predate sequence-only B; keep them reproducible.
    return dict(stage="main", arm=arm, variant=("unique" if arm != "B" else None), alg=alg,
                N=N, seed=seed, budget_s=budget, tau=tau, params=params, tag=tag, group=group,
                pointer_moves=True)


def load_results(out_dir, pattern):
    import glob
    res = {}
    for path in glob.glob(os.path.join(out_dir, pattern)):
        with open(path) as fh:
            r = json.load(fh)
        if "error" not in r:
            res[os.path.basename(path)[:-5]] = r
    return res


def build_jobs(group, tau, out_dir):
    jobs = []
    for N in SIZES:
        for seed in SEEDS:
            if group in ("A-sls", "B-sls"):
                arm = group[0]
                for ci, cfg in enumerate(p1.SLS_CONFIGS):
                    if SLS_CONFIG_IDX is not None and ci not in SLS_CONFIG_IDX:
                        continue
                    jobs.append(base(arm, "sls", N, seed, L[N], tau[arm], cfg, f"_c{ci}", group))
            elif group in ("A-sa", "B-sa"):
                arm = group[0]
                for frac in SA_FRACTIONS:
                    tag = {1.0: "_L", 0.5: "_half"}.get(frac, f"_f{frac:g}")
                    j = base(arm, "sa", N, seed, L[N] * frac, tau[arm], SA_PARAMS, tag, group)
                    # One random-start evaluation per (N, seed); A-unique and B share starts.
                    j["evaluate_initial"] = (arm == "A" and tag == "_L")
                    jobs.append(j)
            elif group == "A-primergen":
                jobs.append(base("A", "primergen", N, seed, L[N], tau["A"], {}, "", group))
            elif group == "B-unit":
                jobs.append(base("B", "unitdescent", N, seed, L[N], tau["B"], {}, "", group))
            elif group == "B-sym":
                jobs.append(base("B", "descent", N, seed, L[N], TAU_SYM, {}, "_sym", group))
    if group.startswith("B-fromAp-"):
        import glob
        for N in SIZES:
            for seed in SEEDS:
                paths = glob.glob(os.path.join(out_dir, APRIME_SOURCE_PATTERN.format(N=N, seed=seed)))
                if len(paths) != 1:
                    sys.exit(f"need exactly one A'-SLS source for N={N} seed={seed} in {out_dir}, "
                             f"found {len(paths)}")
                with open(paths[0]) as fh:
                    src = json.load(fh)
                if "error" in src:
                    sys.exit(f"A' source {paths[0]} is an error record")
                budget = L[N] * BFROMAP_FRACTION
                if group == "B-fromAp-sls":
                    cfg = p1.SLS_CONFIGS[BFROMAP_SLS_CONFIG]
                    j = base("B", "sls", N, seed, budget, tau["B"], cfg,
                             f"_fromAp_c{BFROMAP_SLS_CONFIG}", group)
                    j["source"] = src
                    jobs.append(j)
                else:
                    for name, p0 in BFROMAP_SA_P0.items():
                        j = base("B", "sa", N, seed, budget, tau["B"], dict(SA_PARAMS, p0=p0),
                                 f"_fromAp_{name}", group)
                        j["source"] = src
                        jobs.append(j)
    if group.startswith("Aprime-"):
        alg = group.split("-")[1]
        if alg == "sa":
            srcs = load_results(out_dir, "main_A_unique_sa_N*_s*_L.json")
            pick = {N: "_L" for N in SIZES}
        else:
            srcs = load_results(out_dir, "main_A_unique_sls_N*_s*_c*.json")
            # Best SLS configuration per N by mean search objective F (never by evaluation).
            pick = {}
            for N in SIZES:
                score = {}
                for ci in range(len(p1.SLS_CONFIGS)):
                    keys = [f"main_A_unique_sls_N{N}_s{s}_c{ci}" for s in SEEDS]
                    Fs = [srcs[k]["best_F"] for k in keys if k in srcs]
                    if len(Fs) == len(SEEDS):
                        score[ci] = statistics.mean(Fs)
                if not score:
                    sys.exit(f"no complete A-sls results for N={N} in {out_dir}")
                pick[N] = f"_c{max(score, key=score.get)}"
                print(f"A' (sls) source for N={N}: configuration {pick[N]} "
                      f"(mean F by config: { {f'c{c}': round(v, 3) for c, v in score.items()} })", flush=True)
        for N in SIZES:
            for seed in SEEDS:
                key = f"main_A_unique_{alg}_N{N}_s{seed}{pick[N]}"
                if key not in srcs:
                    sys.exit(f"missing A source {key} in {out_dir}")
                j = base("Aprime", alg, N, seed, L[N] * APRIME_FRACTION, tau["Aprime"],
                         APRIME_PARAMS[alg], f"_from{pick[N]}", group)
                j["source"] = srcs[key]
                jobs.append(j)
    return jobs


def main():
    global L, SIZES, SEEDS, SLS_CONFIG_IDX, SA_FRACTIONS
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", required=True, choices=GROUPS)
    ap.add_argument("--out", required=True, help="results directory (shared by all groups)")
    ap.add_argument("--workers", type=int,
                    default=int(os.environ.get("SLURM_CPUS_PER_TASK", "0")) or None)
    ap.add_argument("--sizes", type=int, nargs="+", default=list(SIZES))
    ap.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS))
    ap.add_argument("--sls-configs", type=int, nargs="+", default=None,
                    help="indices into SLS_CONFIGS to run (default: all)")
    ap.add_argument("--sa-fractions", type=float, nargs="+", default=list(SA_FRACTIONS),
                    help="SA budgets as fractions of L (default: 1.0 0.5)")
    ap.add_argument("--budget-scale", type=float, default=1.0,
                    help="multiply every budget (for smoke tests only)")
    args = ap.parse_args()
    L = {N: b * args.budget_scale for N, b in L.items()}
    SIZES, SEEDS = tuple(args.sizes), tuple(args.seeds)
    SLS_CONFIG_IDX = set(args.sls_configs) if args.sls_configs is not None else None
    SA_FRACTIONS = tuple(args.sa_fractions)
    if any(N not in L for N in SIZES):
        sys.exit(f"no budget defined for sizes {[N for N in SIZES if N not in L]}")
    if not args.workers:
        sys.exit("--workers not given and SLURM_CPUS_PER_TASK not set")
    out_dir = os.path.abspath(args.out)
    os.makedirs(out_dir, exist_ok=True)

    t0 = time.time()
    tau = p1.calibrate_tau()
    tau_of = {"A": tau["A"], "Aprime": tau["pair"], "B": tau["pair"]}
    print(f"tau: A = {tau['A']:.4f} kcal/mol, A'/B = {tau['pair']:.4f} log10 "
          f"({time.time() - t0:.0f}s)", flush=True)

    jobs = build_jobs(args.group, tau_of, out_dir)
    jobs.sort(key=lambda j: -j["budget_s"])  # longest first, for packing
    jobs = [dict(j, out_dir=out_dir) for j in jobs]
    est = sum(j["budget_s"] for j in jobs)
    print(f"[{args.group}] {len(jobs)} runs on {args.workers} workers; "
          f"{est / 3600:.1f} CPU-hours of budget", flush=True)
    t = time.time()
    with mp.Pool(args.workers) as pool:
        for i, (name, res) in enumerate(pool.imap_unordered(p1.worker, jobs), 1):
            status = f"ERROR {res['error']}" if "error" in res else \
                f"worst log10 {res['evaluation']['worst_log10_ratio']:.2f}, evals {res['evals']}"
            print(f"  {i}/{len(jobs)} {name}: {status} ({time.time() - t:.0f}s)", flush=True)
    sizes_tag = "_".join(f"N{N}" for N in SIZES)
    with open(os.path.join(out_dir, f"config_{args.group}_{sizes_tag}.json"), "w") as fh:
        json.dump({"group": args.group, "tau": tau, "budgets_L": L, "sizes": SIZES, "seeds": SEEDS,
                   "sa_params": SA_PARAMS, "sa_fractions": SA_FRACTIONS,
                   "sls_configs": p1.SLS_CONFIGS, "sls_config_idx": sorted(SLS_CONFIG_IDX or []) or "all",
                   "aprime_params": APRIME_PARAMS, "aprime_fraction": APRIME_FRACTION,
                   "budget_scale": args.budget_scale, "workers": args.workers}, fh, indent=1)
    print("done", flush=True)


if __name__ == "__main__":
    main()
