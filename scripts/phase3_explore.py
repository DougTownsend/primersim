#!/usr/bin/env python3
"""Phase three exploration: one SLS search per invocation (one Slurm job per
(arm, N, seed)), run until it plateaus or hits a wall-clock cap.

arms
  A        A-unique primers against primergen's score, SLS config c2
  Aprime   re-pairs the A result of the same (N, seed), SLS (A' settings)
  B        pair-aware design from random primers, SLS config c3; sequence
           moves only (pairing fixed at address k = (2k, 2k+1), no reuse)
  BfromAp  arm B started from the Aprime result of the same (N, seed), SLS c3;
           sequence moves only (keeps the Aprime pairing)

Aprime needs the A result and BfromAp the Aprime result in --out, so submit
them with --dependency=afterok on the job they read.

Each search logs a progress line to stdout every --progress-s seconds and
writes its best-so-far state to ckpt_<name>.json on every improvement (at
most once per 10 s). It stops when best F has gained less than --eps over
the last --plateau-frac of its elapsed time (not before --min-hours), or at
--cap-hours. tau is recalibrated for the chosen sequence rules and
conditions (same rule as the pilots: median over random starts of
(q_10 - q_min)/3).

Resume: if ckpt_<name>.json exists and the result does not, the search
continues from the checkpoint (best state, elapsed time, improvement
history; see primersim.design.search). Resubmitting the same job is
enough. --fresh ignores the checkpoint; an existing result is never
redone (the job exits). --finalize ends a stopped search (e.g. after scancel)
at its checkpoint: evaluate the best set and write the result, no search.
The checkpoint is also rewritten at least every --heartbeat-s, which bounds
the elapsed time a kill can lose. SIGTERM (preemption, scancel, time limit)
or SIGUSR1 (hpc/explore.sh asks Slurm for it 2 min before the limit) saves
the checkpoint at once and exits with status 3 and no result, so nothing is
lost; a requeue or resubmission resumes.

--alg sa runs simulated annealing instead, for a fixed --cap-hours that is
also the length of its cooling schedule (T falls geometrically from T0 to
T0 * --final-ratio over it; no plateau stop). Aprime and BfromAp always start
from the SLS result of their source arm. SA cannot resume (its schedule is
tied to the budget): an existing SA checkpoint is ignored and SA restarts.
Default SA settings are pilot 2's: p0 0.3 (A, B, BfromAp), 0.8 (Aprime);
final ratio 1e-4.

Run:  python scripts/phase3_explore.py --arm B --N 100 --seed 0 --threads 8 \\
          --length 16 --gc 6 10 --ta 56.5 --cap-hours 12 --out results/explore16
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from dataclasses import asdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
import phase3_pilot as p1  # noqa: E402  (calibrate_tau, SLS_CONFIGS)

from primersim.design import Conditions, SeqRules  # noqa: E402
from primersim.design.run import run_job  # noqa: E402
from primersim.design.search import (load_checkpoint, install_stop_signals,  # noqa: E402
                                     SearchInterrupted)

SLS_PARAMS = {"A": p1.SLS_CONFIGS[2],          # m 16, noise 0.02 (best A config in pilot 2)
              "B": p1.SLS_CONFIGS[3],          # m 16, noise 0.1 (B-SLS config used at large N)
              "Aprime": {"m": 16, "noise": 0.1, "w": 0.2}}
SA_PARAMS = {"A": {"p0": 0.3, "final_ratio": 1e-4},       # pilot 2 (tuned)
             "B": {"p0": 0.3, "final_ratio": 1e-4},
             "Aprime": {"p0": 0.8, "final_ratio": 1e-4}}
SOURCE_OF = {"Aprime": "A", "BfromAp": "Aprime"}
# Exit status after a stop signal (preemption, scancel, time-limit warning):
# the unfinished checkpoint is saved and no result is written. Nonzero, so
# an afterok dependency (A' on A) does not start.
EXIT_INTERRUPTED = 3


def name_of(arm, N, seed, alg="sls"):
    return f"explore_{arm}_{alg}_N{N}_s{seed}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True, choices=("A", "Aprime", "B", "BfromAp"))
    ap.add_argument("--alg", default="sls", choices=("sls", "sa"))
    ap.add_argument("--p0", type=float, help="SA: initial acceptance probability of a typical worsening move")
    ap.add_argument("--final-ratio", type=float, help="SA: final temperature / T0")
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--threads", type=int,
                    default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")))
    ap.add_argument("--out", required=True)
    ap.add_argument("--length", type=int, default=20)
    ap.add_argument("--gc", type=int, nargs=2, default=(8, 12), metavar=("MIN", "MAX"))
    ap.add_argument("--max-homopolymer", type=int, default=3)
    ap.add_argument("--ta", type=float, default=63.0)
    ap.add_argument("--cap-hours", type=float, required=True,
                    help="SLS: wall-clock cap; SA: the budget and cooling-schedule length")
    ap.add_argument("--min-hours", type=float, default=0.5)
    ap.add_argument("--plateau-frac", type=float, default=0.25)
    ap.add_argument("--eps", type=float, default=0.01,
                    help="plateau threshold on best F (kcal/mol for A, log10 for the others)")
    ap.add_argument("--progress-s", type=float, default=60.0)
    ap.add_argument("--max-pointer-moves", type=int, default=800,
                    help="Aprime: re-pairing candidates sampled per SLS step (all of them if 8N is smaller)")
    ap.add_argument("--heartbeat-s", type=float, default=300.0,
                    help="rewrite the checkpoint at least this often (bounds time lost on a kill)")
    ap.add_argument("--thal-cache-dir",
                    help="where the thal-cache file (GBs at large N; restarts load it instead "
                         "of redoing the thal sweep) goes; default <repo>/thal_cache/<basename of "
                         "--out>, outside results/ so syncing results never copies it. It is "
                         "deleted once the result is written. 'none' disables it")
    ap.add_argument("--cache-only", action="store_true",
                    help="build (or update) the thal-cache file for this job's starting state "
                         "with --threads workers and exit: no search, no result, so a few-core "
                         "search submitted after it skips the thal sweep")
    ap.add_argument("--fresh", action="store_true",
                    help="start over even if a checkpoint exists")
    ap.add_argument("--finalize", action="store_true",
                    help="end the search at its checkpoint as it stands (e.g. after scancel): "
                         "no further search, just evaluate and write the result (stop reason "
                         "'stopped' unless the checkpoint is already final); runs anywhere")
    args = ap.parse_args()
    install_stop_signals()      # SIGTERM / SIGUSR1: checkpoint and exit EXIT_INTERRUPTED
    if args.finalize and args.fresh:
        ap.error("--finalize and --fresh are incompatible")
    if args.finalize and args.alg == "sa":
        ap.error("--finalize is for SLS checkpoints (SA cannot resume)")

    out = os.path.abspath(args.out)
    os.makedirs(out, exist_ok=True)
    rules = SeqRules(length=args.length, gc_min=args.gc[0], gc_max=args.gc[1],
                     max_homopolymer=args.max_homopolymer)
    cond = Conditions(ta=args.ta)
    name = name_of(args.arm, args.N, args.seed, args.alg)
    path = os.path.join(out, name + ".json")
    ckpt = os.path.join(out, f"ckpt_{name}.json")
    if os.path.exists(path):
        print(f"{name}: result {path} exists; nothing to do", flush=True)
        return
    resume = None
    if args.alg == "sa" and os.path.exists(ckpt):
        print(f"{name}: SA cannot resume; ignoring {ckpt} and starting over", flush=True)
    elif args.finalize and not os.path.exists(ckpt):
        sys.exit(f"{name}: --finalize needs {ckpt}")
    elif os.path.exists(ckpt) and not args.fresh:
        resume = load_checkpoint(ckpt)
        if args.finalize and not resume.get("final"):
            resume["final"] = True
            resume["stop_reason"] = "stopped"
        print(f"{name}: resuming from {ckpt} ({resume['t'] / 3600:.2f} h elapsed, "
              f"best_F {resume['best_F']:.4f}, {'final' if resume.get('final') else 'unfinished'})",
              flush=True)

    t0 = time.time()
    tau = p1.calibrate_tau(cond, rules)
    tau_arm = tau["A"] if args.arm == "A" else tau["pair"]
    print(f"{name}: tau A = {tau['A']:.4f} kcal/mol, pair = {tau['pair']:.4f} log10 "
          f"({time.time() - t0:.0f}s); {args.threads} threads; rules {asdict(rules)}; Ta {args.ta}",
          flush=True)

    core_arm = "B" if args.arm == "BfromAp" else args.arm
    if args.alg == "sls":
        params = SLS_PARAMS[core_arm]
    else:
        params = dict(SA_PARAMS[core_arm])
        if args.p0 is not None:
            params["p0"] = args.p0
        if args.final_ratio is not None:
            params["final_ratio"] = args.final_ratio
    job = dict(stage="explore", arm=core_arm,
               variant="unique" if args.arm in ("A", "Aprime") else None, alg=args.alg,
               N=args.N, seed=args.seed, budget_s=args.cap_hours * 3600.0, tau=tau_arm,
               params=params,
               tag="_fromAp" if args.arm == "BfromAp" else "", label=name,
               threads=args.threads, conditions=asdict(cond), rules=asdict(rules),
               evaluate_initial=(args.arm == "B"),
               max_pointer_moves=args.max_pointer_moves,
               track={"progress_every_s": args.progress_s,
                      "checkpoint_path": ckpt,
                      "checkpoint_min_interval_s": 10.0,
                      "checkpoint_max_interval_s": args.heartbeat_s,
                      "plateau": {"frac": args.plateau_frac, "eps": args.eps,
                                  "min_s": args.min_hours * 3600.0}})
    from primersim import _core
    if args.thal_cache_dir != "none" and not hasattr(_core.Design, "save_thal_cache"):
        print(f"{name}: this primersim build has no thal-cache files; running without one",
              flush=True)
    elif args.thal_cache_dir != "none":
        cdir = args.thal_cache_dir or os.path.join(REPO, "thal_cache", os.path.basename(out))
        os.makedirs(cdir, exist_ok=True)
        job["thal_cache"] = os.path.join(cdir, f"thal_{name}.bin")
    if args.arm in SOURCE_OF:
        src = os.path.join(out, name_of(SOURCE_OF[args.arm], args.N, args.seed) + ".json")
        with open(src) as fh:
            job["source"] = json.load(fh)
        if "error" in job["source"]:
            sys.exit(f"source {src} is an error record")

    if resume is not None:
        job["resume"] = resume
    if args.cache_only:
        if "thal_cache" not in job:
            sys.exit(f"{name}: --cache-only needs a thal-cache file (and a build that has them)")
        if resume is not None and resume.get("final"):
            sys.exit(f"{name}: the search is finished; the evaluation needs no new cache")
        job["cache_only"] = True
    t = time.time()
    try:
        res = run_job(job)
    except SearchInterrupted as e:
        print(f"{name}: interrupted by {e}; checkpoint saved; resubmit (or let Slurm "
              f"requeue) to resume", flush=True)
        sys.exit(EXIT_INTERRUPTED)
    if res.get("cache_only"):
        print(f"{name}: thal cache ready at {res['thal_cache']} ({time.time() - t:.0f}s); "
              f"no search (--cache-only)", flush=True)
        return
    res["wall_s"] = time.time() - t
    res["tau_calibration"] = tau
    res["job"]["arm_label"] = args.arm
    with open(path + ".tmp", "w") as fh:
        json.dump(res, fh)
    os.replace(path + ".tmp", path)
    ev = res["evaluation"]
    print(f"{name}: stop {res['stop_reason']} after {res['elapsed_s'] / 3600:.2f} h; "
          f"worst log10 ratio {ev['worst_log10_ratio']:.3f}, median {ev['median_log10_ratio']:.3f}, "
          f"distinct primers {ev['distinct_primers']}; wall {res['wall_s'] / 3600:.2f} h", flush=True)
    if job.get("thal_cache"):   # the result is written; the cache is no longer needed
        for g in (job["thal_cache"], job["thal_cache"] + ".tmp"):
            if os.path.exists(g):
                os.remove(g)


if __name__ == "__main__":
    main()
