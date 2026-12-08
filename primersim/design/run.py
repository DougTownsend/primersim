"""Run one design job and evaluate its result with simulate_all.

A job is a dict:
  arm        "A" | "Aprime" | "B"
  variant    "unique" | "shared"            (arms A and Aprime)
  alg        "descent" | "sa" | "sls" | "primergen" | "unitdescent" (= primergen on another arm)
  N, seed    set size (addresses) and replicate seed
  budget_s   wall-clock search budget
  tau        soft-min temperature (units of the arm's quality)
  params     algorithm parameters (optional)
  source     arm Aprime: the arm-A result whose primers it pairs;
             arm B (optional): a pair-arm result (A') to start from instead
             of random primers
  conditions Conditions overrides (optional)
  rules      SeqRules overrides (optional), e.g. {"length": 16, "gc_min": 6, "gc_max": 10}
  max_pointer_moves  pair arms: sample at most this many re-point/swap
             candidates per SLS/descent step (default: all, about 8N)
  pointer_moves  arm B only: also re-point and swap address ends (default
             False: B mutates sequences only and keeps its pairing; the
             phase-three pilots and large-N runs used True)
  score_kind arm A only: 0 = total ΔG (default), 1 = 3'-anchored
  threads    threads per search (default 1); parallelizes primer updates
  track      optional search tracking (see search.Tracker): progress_every_s,
             checkpoint_path, checkpoint_min_interval_s, plateau
             ({"frac", "eps", "min_s"}; ignored by SA), checkpoint_max_interval_s
  resume     optional: a checkpoint (search.load_checkpoint) of this job to
             continue from, SLS only. The search restarts from the
             checkpoint's best state with a fresh random stream and carries
             over elapsed time, counters, improvement history and trace. A
             final checkpoint (search already ended) skips straight to
             evaluation. The job must otherwise be the same (tau is checked).

Initial sequences depend only on (N, seed), so every arm and algorithm with
the same N and seed starts from the same random primers.

CLI:  python -m primersim.design.run job.json result.json
      ("source" and "resume" may be file paths)
"""
from __future__ import annotations

import json
import random
import sys
import time
from dataclasses import asdict
from typing import Dict, List, Optional, Sequence

import numpy as np

from .. import Simulator, _core
from .problems import (Conditions, PairProblem, PrimerProblem, shared_addresses,
                       shared_primer_count, unique_addresses)
from .search import ALGORITHMS, load_checkpoint, result_from_checkpoint, run_descent
from .seqs import SeqRules, random_valid


def initial_sequences(N: int, seed: int, rules: SeqRules) -> List[str]:
    rng = random.Random(f"init:{N}:{seed}")
    return [random_valid(rng, rules) for _ in range(2 * N)]


def evaluate(sequences: Sequence[str], addresses: Sequence[Sequence[int]],
             cond: Conditions, threads: int = 1, thal_cache: Optional[str] = None) -> Dict:
    """Reference evaluation of a set: simulate_all at the given conditions,
    plus arm A's own metric over the primers the addresses use. thal_cache:
    a thal-cache file to fill both thal caches from (read only)."""
    sim = Simulator(list(sequences), mv=cond.mv, dv=cond.dv, dntp=cond.dntp, num_cpu=threads,
                    thal_cache=thal_cache)
    sim.set_addresses([(int(f), int(r)) for f, r in addresses])
    sim.set_address_conc(cond.address_conc)
    sim.set_primer_conc(cond.primer_conc)
    sim.set_temperature(cond.ta)
    ratios = np.array(sim.simulate_all(cycles=cond.cycles, threads=threads).ratios)
    used = sorted({int(x) for a in addresses for x in a})
    distinct = sorted({sequences[i] for i in used})
    d = _core.Design(distinct, cond.mv, cond.dv, cond.dntp, cond.profile(), cond.address_conc,
                     cond.primer_conc, cond.primer_conc, threads, 0,
                     *([thal_cache] if thal_cache else []))
    lr = np.log10(ratios)
    return {
        "worst_log10_ratio": float(lr.min()),
        "p10_log10_ratio": float(np.percentile(lr, 10)),
        "median_log10_ratio": float(np.median(lr)),
        "log10_ratios": [float(x) for x in lr],
        "distinct_primers": len(distinct),
        "worst_primer_score": float(min(d.primer_scores())),
    }


def initial_state(job: Dict, rules: SeqRules):
    """The job's starting (sequences, addresses). Arm A's addresses are fixed
    by rule; arms Aprime and B search them."""
    N, seed, arm = int(job["N"]), int(job["seed"]), job["arm"]
    if arm == "A":
        base = initial_sequences(N, seed, rules)
        if job["variant"] == "unique":
            return base, unique_addresses(N)
        return base[:shared_primer_count(N)], shared_addresses(N)
    if arm == "Aprime" or (arm == "B" and "source" in job):  # seeded B: start from an A' result
        best = job["source"]["best"]
        return list(best["sequences"]), [tuple(a) for a in best["addresses"]]
    if arm == "B":
        return initial_sequences(N, seed, rules), unique_addresses(N)
    raise ValueError(f"unknown arm {arm!r}")


def build_problem(job: Dict, cond: Conditions, rules: SeqRules, state=None):
    """The search problem, starting from `state` = (sequences, addresses)
    (default: initial_state). Returns (problem, rule addresses or None)."""
    arm = job["arm"]
    threads = int(job.get("threads", 1))
    cache = job.get("thal_cache")
    seqs, addrs = state if state is not None else initial_state(job, rules)
    if arm == "A":
        return PrimerProblem(seqs, cond, rules, score_kind=int(job.get("score_kind", 0)),
                             threads=threads, thal_cache=cache), addrs
    if arm == "Aprime":
        return PairProblem(seqs, addrs,
                           cond, rules, allow_seq=False, threads=threads,
                           max_pointer_moves=job.get("max_pointer_moves"),
                           thal_cache=cache), None
    if arm == "B":
        return PairProblem(seqs, addrs,
                           cond, rules, allow_seq=True,
                           p_seq=float(job.get("params", {}).get("p_seq", 0.5)),
                           threads=threads,
                           allow_pointer=bool(job.get("pointer_moves", False)),
                           thal_cache=cache), None
    raise ValueError(f"unknown arm {arm!r}")


def run_job(job: Dict) -> Dict:
    cond = Conditions(**job.get("conditions", {}))
    rules = SeqRules(**job.get("rules", {}))
    seqs0, addrs0 = initial_state(job, rules)
    initial = {"sequences": list(seqs0), "addresses": [list(a) for a in addrs0]}
    ck = job.get("resume")
    rng_key = (f"search:{job['arm']}:{job.get('variant')}:{job['alg']}:"
               f"{job['N']}:{job['seed']}:{job.get('tag', '')}")
    params = {k: v for k, v in job.get("params", {}).items() if k != "p_seq"}
    tau, budget = float(job["tau"]), float(job["budget_s"])
    track = dict(job.get("track") or {})
    if track:
        track.setdefault("label", job.get("label", f"{job['arm']}-{job['alg']} N{job['N']} s{job['seed']}"))
    if ck is not None and ck.get("final"):
        res = result_from_checkpoint(ck)
        rule_addrs = addrs0 if job["arm"] == "A" else None
    else:
        state = None
        if ck is not None:
            if job["alg"] != "sls":
                raise ValueError("resume is implemented for SLS only (descent keeps its depth, "
                                 "SA its calibrated schedule)")
            if not track.get("checkpoint_path"):
                raise ValueError("resume needs track.checkpoint_path")
            best = ck["best"]
            state = (best["sequences"], [tuple(a) for a in best.get("addresses", addrs0)])
            track["resume"] = ck
            rng_key += f":resume{len(ck.get('resumes', [])) + 1}"
        t_build = time.time()
        problem, rule_addrs = build_problem(job, cond, rules, state)
        cache = job.get("thal_cache")
        if cache:
            loaded, repaired = problem.thal_cache_info()
            how = (f"loaded from {cache}, {repaired} primers recomputed" if loaded
                   else "full thal sweep")
            print(f"setup {time.time() - t_build:.0f}s ({how})", flush=True)
            if not loaded or repaired:
                t_save = time.time()
                problem.save_thal_cache(cache)
                print(f"thal cache saved to {cache} ({time.time() - t_save:.0f}s)", flush=True)
            if job.get("cache_only"):   # e.g. a many-core job ahead of a few-core search
                return {"cache_only": True, "thal_cache": cache}
            if track:
                track["thal_cache_path"] = cache
        rng = random.Random(rng_key)
        if job["alg"] in ("primergen", "unitdescent"):  # same algorithm; "unitdescent" names it outside arm A
            res = run_descent(problem, tau, budget, rng, accept="unit", track=track, **params)
        else:
            res = ALGORITHMS[job["alg"]](problem, tau, budget, rng, track=track, **params)
        del problem   # free its caches (GBs at large N) before evaluate builds two more
    if rule_addrs is not None:
        res["best"]["addresses"] = [list(a) for a in rule_addrs]
    if job.get("evaluate", True):
        threads = int(job.get("threads", 1))
        cache = job.get("thal_cache")
        t_eval = time.time()
        res["evaluation"] = evaluate(res["best"]["sequences"], res["best"]["addresses"], cond,
                                     threads, thal_cache=cache)
        if cache:
            print(f"evaluation {time.time() - t_eval:.0f}s", flush=True)
        if job.get("evaluate_initial", False):
            res["initial_evaluation"] = evaluate(initial["sequences"], initial["addresses"], cond,
                                                 threads, thal_cache=cache)
    res["job"] = {k: v for k, v in job.items() if k not in ("source", "resume")}
    res["job"]["track"] = {k: v for k, v in track.items() if k != "resume"}
    res["job"]["conditions"] = asdict(cond)
    res["job"]["rules"] = asdict(rules)
    if "source" in job:
        res["job"]["source_alg"] = job["source"]["job"]["alg"]
    return res


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        sys.exit("usage: python -m primersim.design.run job.json result.json")
    with open(argv[0]) as fh:
        job = json.load(fh)
    if isinstance(job.get("source"), str):
        with open(job["source"]) as fh:
            job["source"] = json.load(fh)
    if isinstance(job.get("resume"), str):
        job["resume"] = load_checkpoint(job["resume"])
    res = run_job(job)
    with open(argv[1], "w") as fh:
        json.dump(res, fh)


if __name__ == "__main__":
    main()
