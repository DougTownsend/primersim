#!/usr/bin/env python3
"""Per-move time of a primer-sequence change vs threads per search.

Usage: python scripts/bench_threads.py N threads[,threads...] [arms, e.g. B,A]
"""
import random
import sys
import time

from primersim.design.problems import Conditions, PairProblem, PrimerProblem, unique_addresses
from primersim.design.run import initial_sequences
from primersim.design.seqs import SeqRules, mutate

N = int(sys.argv[1])
THREADS = [int(x) for x in sys.argv[2].split(",")]
ARMS = sys.argv[3].split(",") if len(sys.argv) > 3 else ["B", "A"]
rules, cond = SeqRules(), Conditions()
seqs = initial_sequences(N, 0, rules)
for arm in ARMS:
    base = None
    for t in THREADS:
        t0 = time.perf_counter()
        if arm == "B":
            pr = PairProblem(seqs, unique_addresses(N), cond, rules, allow_seq=True, threads=t)
        else:
            pr = PrimerProblem(seqs, cond, rules, threads=t)
        build = time.perf_counter() - t0
        rng = random.Random(1)
        n, tt = 0, 0.0
        while n < 40:
            if arm == "B":
                p = rng.randrange(2 * N)
                mv = ("seq", p, mutate(pr.design.sequence(p), rng, rules, 1))
            else:
                mv = pr.random_move(rng)
            t0 = time.perf_counter()
            if not pr.apply(mv):
                continue
            pr.q()
            tt += time.perf_counter() - t0
            pr.rollback()
            n += 1
        ms = 1000 * tt / n
        base = base or ms
        print(f"arm {arm} N={N} threads={t:2d}: {ms:7.1f} ms/move  speedup {base / ms:5.1f}x  "
              f"(build {build:.1f}s)", flush=True)
