#!/usr/bin/env python3
"""Phase three, step 5: pilot (see phase_three_plan.md).

  0. tau      one rule for every arm, from random starting sets:
              tau = median over starts of (q_10th-percentile - q_min) / 3
  1. tuning   SA and SLS each get the same 4 configurations, on a held-out
              seed (100) at N=25; the winner per (algorithm, arm) is chosen
              by the search objective F, never by the evaluation
  2. main     arms A-unique, A-shared, B x {descent, sa, sls} (+ primergen
              reference for arm A) at N in {25, 50}, seeds 0-2
  3. A'       pairing stage on every arm-A result (same algorithm as its
              source), with 25% of the main budget

Every job runs single-threaded; jobs run in parallel. Results go to
results/phase3_pilot/*.json and a summary to results/phase3_pilot/summary.txt.

Run:  python3 scripts/phase3_pilot.py [--workers 30] [--budget-scale 4 --out results/phase3_pilot_4x]
"""
from __future__ import annotations

import argparse
import itertools
import json
import multiprocessing as mp
import os
import statistics
import sys
import time

import numpy as np

from primersim.design import (Conditions, PairProblem, PrimerProblem, SeqRules,
                              initial_sequences, run_job, shared_addresses,
                              shared_primer_count, unique_addresses)

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, "results", "phase3_pilot")
SIZES = (25, 50)
SEEDS = (0, 1, 2)
TUNE_SEED, TUNE_N, TUNE_BUDGET = 100, 25, 60.0
BUDGET = {25: 120.0, 50: 300.0}
APRIME_FRACTION = 0.25

SA_CONFIGS = [{"p0": p0, "final_ratio": fr} for p0 in (0.3, 0.8) for fr in (1e-2, 1e-4)]
SLS_CONFIGS = [{"m": m, "noise": nz, "w": 0.2} for m in (4, 16) for nz in (0.02, 0.1)]


def name_of(job):
    v = job.get("variant") or "-"
    return f"{job.get('stage', 'main')}_{job['arm']}_{v}_{job['alg']}_N{job['N']}_s{job['seed']}{job.get('tag', '')}"


def worker(job):
    job = dict(job)
    out_dir = job.pop("out_dir", OUT)
    t = time.time()
    try:
        res = run_job(job)
        res["wall_s"] = time.time() - t
    except Exception as e:  # keep the pilot going; record the failure
        res = {"error": repr(e), "job": {k: v for k, v in job.items() if k != "source"}}
    path = os.path.join(out_dir, name_of(job) + ".json")
    with open(path, "w") as fh:
        json.dump(res, fh)
    return name_of(job), res


def run_all(jobs, workers, label):
    print(f"[{label}] {len(jobs)} jobs on {workers} workers", flush=True)
    t = time.time()
    out = {}
    with mp.Pool(workers) as pool:
        jobs = [dict(j, out_dir=OUT) for j in jobs]   # passed explicitly: works under any start method
        for i, (name, res) in enumerate(pool.imap_unordered(worker, jobs), 1):
            out[name] = res
            if "error" in res:
                print(f"  ERROR {name}: {res['error']}", flush=True)
            if i % 10 == 0 or i == len(jobs):
                print(f"  {i}/{len(jobs)} done ({time.time() - t:.0f}s)", flush=True)
    return out


def calibrate_tau(cond=None, rules=None):
    cond = cond if cond is not None else Conditions()
    rules = rules if rules is not None else SeqRules()
    vals = {"A": [], "pair": []}
    for N, seed in itertools.product(SIZES, (100, 101, 102)):
        seqs = initial_sequences(N, seed, rules)
        for key, q in (("A", PrimerProblem(seqs, cond, rules).q()),
                       ("pair", PairProblem(seqs, unique_addresses(N), cond, rules, True).q())):
            vals[key].append((np.percentile(q, 10) - q.min()) / 3.0)
    return {k: float(statistics.median(v)) for k, v in vals.items()}


def main():
    global OUT, BUDGET, TUNE_BUDGET
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--budget-scale", type=float, default=1.0,
                    help="multiply the tuning and main budgets (A' stays at its fraction of main)")
    ap.add_argument("--out", default=OUT, help="results directory")
    args = ap.parse_args()
    OUT = os.path.abspath(args.out)
    BUDGET = {N: b * args.budget_scale for N, b in BUDGET.items()}
    TUNE_BUDGET = TUNE_BUDGET * args.budget_scale
    os.makedirs(OUT, exist_ok=True)
    report = []

    # 0. tau -----------------------------------------------------------------
    tau = calibrate_tau()
    report.append(f"tau (rule: median (q10 - qmin)/3 over random starts): "
                  f"A = {tau['A']:.4f} kcal/mol, A'/B = {tau['pair']:.4f} log10 units")
    print(report[-1], flush=True)
    tau_of = {"A": tau["A"], "Aprime": tau["pair"], "B": tau["pair"]}

    # 1. tuning ----------------------------------------------------------------
    # Arm A' needs a source set: the random starting primers, unique pairing.
    rules = SeqRules()
    tune_src_seqs = initial_sequences(TUNE_N, TUNE_SEED, rules)
    tune_src = {"best": {"sequences": tune_src_seqs,
                         "addresses": [list(a) for a in unique_addresses(TUNE_N)]},
                "job": {"alg": "random"}}
    tune_jobs = []
    for arm, variant in (("A", "unique"), ("B", None), ("Aprime", "unique")):
        for alg, configs in (("sa", SA_CONFIGS), ("sls", SLS_CONFIGS)):
            for ci, cfg in enumerate(configs):
                job = dict(stage="tune", pointer_moves=True, arm=arm, variant=variant, alg=alg, N=TUNE_N,
                           seed=TUNE_SEED, budget_s=TUNE_BUDGET, tau=tau_of[arm],
                           params=cfg, tag=f"_c{ci}", evaluate=False)
                if arm == "Aprime":
                    job["source"] = tune_src
                tune_jobs.append(job)
    tuned = run_all(tune_jobs, args.workers, "tuning")
    best_params = {}
    report.append(f"\ntuning (held-out seed {TUNE_SEED}, N={TUNE_N}, {TUNE_BUDGET:g} s; chosen by best F):")
    for arm in ("A", "B", "Aprime"):
        for alg, configs in (("sa", SA_CONFIGS), ("sls", SLS_CONFIGS)):
            scored = []
            for ci, cfg in enumerate(configs):
                r = tuned[f"tune_{arm}_{'unique' if arm != 'B' else '-'}_{alg}_N{TUNE_N}_s{TUNE_SEED}_c{ci}"]
                scored.append((r.get("best_F", -1e9), ci, cfg))
            scored.sort(reverse=True)
            best_params[(arm, alg)] = scored[0][2]
            report.append(f"  {arm:6} {alg:4} " + "  ".join(
                f"c{ci}{'*' if ci == scored[0][1] else ' '} F={F:+.3f}" for F, ci, _ in sorted(scored, key=lambda x: x[1]))
                + f"   -> {scored[0][2]}")
    print("\n".join(report[-7:]), flush=True)

    # 2. main --------------------------------------------------------------------
    main_jobs = []
    for N, seed in itertools.product(SIZES, SEEDS):
        for arm, variant in (("A", "unique"), ("A", "shared"), ("B", None)):
            algs = ("descent", "sa", "sls") + (("primergen",) if arm == "A" else ())
            for alg in algs:
                params = best_params.get((arm, alg), {})
                main_jobs.append(dict(stage="main", pointer_moves=True, arm=arm, variant=variant, alg=alg, N=N,
                                      seed=seed, budget_s=BUDGET[N], tau=tau_of[arm],
                                      params=params, evaluate_initial=(alg == "descent")))
    # Longest first, for better packing.
    main_jobs.sort(key=lambda j: -j["budget_s"])
    main = run_all(main_jobs, args.workers, "main")

    # 3. A' ------------------------------------------------------------------------
    ap_jobs = []
    for N, seed in itertools.product(SIZES, SEEDS):
        for variant in ("unique", "shared"):
            for alg in ("descent", "sa", "sls"):
                src = main.get(f"main_A_{variant}_{alg}_N{N}_s{seed}")
                if src is None or "error" in src:
                    continue
                ap_jobs.append(dict(stage="main", arm="Aprime", variant=variant, alg=alg, N=N,
                                    seed=seed, budget_s=BUDGET[N] * APRIME_FRACTION,
                                    tau=tau_of["Aprime"], params=best_params.get(("Aprime", alg), {}),
                                    source=src))
    aprime = run_all(ap_jobs, args.workers, "A'")
    with open(os.path.join(OUT, "pilot_config.json"), "w") as fh:
        json.dump({"tau": tau, "best_params": {f"{a}:{b}": v for (a, b), v in best_params.items()},
                   "budgets": BUDGET, "tune_budget": TUNE_BUDGET,
                   "budget_scale": args.budget_scale, "aprime_fraction": APRIME_FRACTION,
                   "sizes": SIZES, "seeds": SEEDS}, fh, indent=1)
    with open(os.path.join(OUT, "summary.txt"), "w") as fh:
        fh.write("\n".join(report) + "\n")
    print("done; summarize with scripts/phase3_summarize.py", flush=True)


if __name__ == "__main__":
    main()
