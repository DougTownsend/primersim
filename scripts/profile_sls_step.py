"""Profile where one batched SLS step (arm B) spends its time.

1. Real run_sls steps (batch=True) with timers wrapped around the problem's
   Python-side pieces: unit_moves, the per-candidate validity check,
   evaluate_seq_batch (C++ evaluate_candidates + conversion), apply_batch
   (C++ apply_candidate), q(), snapshot(), commit(). The remainder is
   tracker/softmin/loop overhead.
2. Phase split of evaluate_candidates / apply_candidate: the same candidate
   sets on a second Design without addresses do only phase 1 (thal) +
   hairpins (and only the cache install), so full - bare = phase 2
   (target runs, off-target weights, row sums) / refresh_pairs.
Run as a Slurm job: python scripts/profile_sls_step.py --N 3200 --threads 192
"""
import argparse
import random
import resource
import time
from collections import defaultdict

from primersim import _core
from primersim.design import Conditions
from primersim.design.problems import PairProblem, unique_addresses
from primersim.design.run import initial_sequences
from primersim.design.search import run_sls
from primersim.design.seqs import SeqRules


def cpu_s():
    r = resource.getrusage(resource.RUSAGE_SELF)
    return r.ru_utime + r.ru_stime


T = defaultdict(float)   # seconds per piece
C = defaultdict(float)   # cpu seconds per piece
K = defaultdict(int)     # calls


def timed(name, fn):
    def wrapper(*a, **kw):
        w, c = time.perf_counter(), cpu_s()
        try:
            return fn(*a, **kw)
        finally:
            T[name] += time.perf_counter() - w
            C[name] += cpu_s() - c
            K[name] += 1
    return wrapper


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--threads", type=int, required=True)
    ap.add_argument("--steps", type=int, default=20)
    ap.add_argument("--m", type=int, default=16)
    args = ap.parse_args()
    rules = SeqRules(length=16, gc_min=6, gc_max=10)
    cond = Conditions(ta=56.5)
    N, th = args.N, args.threads
    seqs = initial_sequences(N, 0, rules)

    w = time.perf_counter()
    prob = PairProblem(seqs, unique_addresses(N), cond, rules, allow_seq=True,
                       threads=th, allow_pointer=False)
    print(f"N={N} threads={th} m={args.m}; build {time.perf_counter() - w:.1f} s", flush=True)

    # ---- 1. real steps with Python-side timers
    prob._seq_move_ok = timed("validity check (per candidate, Python)", prob._seq_move_ok)
    eval_inner = prob.evaluate_seq_batch
    P = defaultdict(float)   # C++ phase timers (new builds only)

    def eval_and_phases(moves):
        out = eval_inner(moves)
        if hasattr(prob.design, "batch_timing") and any(o is not None for o in out):
            for k, v in prob.design.batch_timing().items():
                P[k] += v
        return out
    prob.evaluate_seq_batch = timed("evaluate_seq_batch (incl. validity)", eval_and_phases)
    prob.apply_batch = timed("apply_batch (C++ apply_candidate)", prob.apply_batch)
    prob.q = timed("q()", prob.q)
    prob.snapshot = timed("snapshot()", prob.snapshot)
    prob.commit = timed("commit()", prob.commit)
    prob.unit_moves = timed("unit_moves()", prob.unit_moves)
    run_sls(prob, 0.15, 1e9, random.Random(5), m=args.m, noise=0.1, batch=True, max_steps=2)  # warm-up
    T.clear(); C.clear(); K.clear(); P.clear()
    w, c = time.perf_counter(), cpu_s()
    res = run_sls(prob, 0.15, 1e9, random.Random(7), m=args.m, noise=0.1, batch=True,
                  max_steps=args.steps)
    wall, cpu = time.perf_counter() - w, cpu_s() - c
    steps = res["accepted"]
    print(f"\n{steps} steps, {res['evals']} evals: {1e3 * wall / steps:.0f} ms/step, "
          f"{res['evals'] / wall:.1f} evals/s, {cpu / wall:.1f} cores busy on average", flush=True)
    T["evaluate_seq_batch (excl. validity)"] = (T["evaluate_seq_batch (incl. validity)"]
                                                - T["validity check (per candidate, Python)"])
    C["evaluate_seq_batch (excl. validity)"] = (C["evaluate_seq_batch (incl. validity)"]
                                                - C["validity check (per candidate, Python)"])
    K["evaluate_seq_batch (excl. validity)"] = K["evaluate_seq_batch (incl. validity)"]
    accounted = 0.0
    print(f"{'piece':42s} {'ms/step':>8s} {'share':>6s} {'cores':>6s} {'calls/step':>10s}")
    for name in ("unit_moves()", "validity check (per candidate, Python)",
                 "evaluate_seq_batch (excl. validity)", "apply_batch (C++ apply_candidate)",
                 "commit()", "q()", "snapshot()"):
        t = T[name]
        accounted += t
        print(f"{name:42s} {1e3 * t / steps:8.1f} {100 * t / wall:5.1f}% "
              f"{(C[name] / t if t else 0):6.1f} {K[name] / steps:10.1f}")
    rest = wall - accounted
    print(f"{'rest (tracker, softmin, loop)':42s} {1e3 * rest / steps:8.1f} {100 * rest / wall:5.1f}%")
    if P:
        print("evaluate_candidates phases (C++ timers):")
        for ph in ("prep", "thal", "score"):
            wt, ct = P[ph + "_wall"], P[ph + "_cpu"]
            print(f"  {ph:6s} {1e3 * wt / steps:8.1f} ms/step  {(ct / wt if wt else 0):6.1f} cores")

    if P:   # builds with C++ phase timers: the split below is not needed
        return
    # ---- 2. phase split: same candidates on a Design without addresses
    bare = _core.Design(list(prob.sequences()), cond.mv, cond.dv, cond.dntp, cond.profile(),
                        cond.address_conc, cond.primer_conc, cond.primer_conc, th, -1)
    rng = random.Random(11)
    full_e = bare_e = full_a = bare_a = 0.0
    cf = cb = 0.0
    reps = 10
    design = prob.design
    for _ in range(reps):
        u = rng.randrange(N)
        moves = [mv for mv in PairProblem.unit_moves(prob, u, rng, m=args.m)
                 if PairProblem._seq_move_ok(prob, mv)]
        cands = [(mv[1], mv[2]) for mv in moves]
        if not cands:
            continue
        for d, kind in ((design, "full"), (bare, "bare")):
            w, c = time.perf_counter(), cpu_s()
            d.evaluate_candidates(cands)
            we, ce = time.perf_counter() - w, cpu_s() - c
            w = time.perf_counter()
            d.apply_candidate(0)
            wa = time.perf_counter() - w
            d.rollback()
            if kind == "full":
                full_e += we; full_a += wa; cf += ce
            else:
                bare_e += we; bare_a += wa; cb += ce
    print(f"\nevaluate_candidates, {len(cands)} candidates, mean of {reps}:")
    print(f"  phase 1 (thal, all candidates) + hairpins: {1e3 * bare_e / reps:7.1f} ms "
          f"({cb / bare_e:.1f} cores)")
    print(f"  phase 2 (scoring, <= {args.m} candidates at once): "
          f"{1e3 * (full_e - bare_e) / reps:7.1f} ms ({(cf - cb) / max(full_e - bare_e, 1e-9):.1f} cores)")
    print(f"apply_candidate: cache install {1e3 * bare_a / reps:.1f} ms, "
          f"refresh_pairs (1 thread) {1e3 * (full_a - bare_a) / reps:.1f} ms", flush=True)


if __name__ == "__main__":
    main()
