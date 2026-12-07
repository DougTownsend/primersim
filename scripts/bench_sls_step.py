"""Benchmark one SLS step (arm B or A): serial vs parallel candidate evaluation.

Builds the problem from the arm's usual random start (16-mer rules, seed 0),
then runs --steps SLS steps with batch=False (candidates one at a time) and
--steps with batch=True (all candidates together), continuing from the same
state, and reports time per step, evaluations per second and cores used.
Run as a Slurm job: python scripts/bench_sls_step.py --N 3200 --threads 32
"""
import argparse
import random
import resource
import time

from primersim.design import Conditions
from primersim.design.problems import PairProblem, PrimerProblem, unique_addresses
from primersim.design.run import initial_sequences
from primersim.design.search import run_sls
from primersim.design.seqs import SeqRules


def cpu_s():
    r = resource.getrusage(resource.RUSAGE_SELF)
    return r.ru_utime + r.ru_stime


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--arm", choices=("B", "A"), default="B")
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--threads", type=int, required=True)
    ap.add_argument("--steps", type=int, default=10)
    ap.add_argument("--serial-steps", type=int, default=None,
                    help="steps for the serial path (default --steps)")
    ap.add_argument("--m", type=int, default=16, help="candidates per step (production: 16)")
    args = ap.parse_args()
    rules = SeqRules(length=16, gc_min=6, gc_max=10)
    cond = Conditions(ta=56.5)
    N = args.N
    print(f"arm {args.arm} N={N} threads={args.threads} m={args.m}", flush=True)

    w0, c0 = time.perf_counter(), cpu_s()
    if args.arm == "B":
        seqs = initial_sequences(N, 0, rules)
        prob = PairProblem(seqs, unique_addresses(N), cond, rules, allow_seq=True,
                           threads=args.threads, allow_pointer=False)
        tau = 0.15
    else:
        seqs = initial_sequences(N, 0, rules)
        prob = PrimerProblem(seqs, cond, rules, score_kind=0, threads=args.threads)
        tau = 0.35
    w, c = time.perf_counter() - w0, cpu_s() - c0
    print(f"BUILD wall {w:.1f} s cpu {c:.0f} s ({c / w:.1f} cores) primers {len(seqs)}", flush=True)

    rows = {}
    for label, batch, steps in (("serial", False, args.serial_steps or args.steps),
                                ("batch", True, args.steps)):
        w0, c0 = time.perf_counter(), cpu_s()
        res = run_sls(prob, tau, 1e9, random.Random(7), m=args.m, noise=0.1,
                      batch=batch, max_steps=steps)
        w, c = time.perf_counter() - w0, cpu_s() - c0
        rows[label] = (w / res["accepted"], res["evals"] / w)
        print(f"{label.upper():6s} {res['accepted']} steps {res['evals']} evals: "
              f"{1e3 * w / res['accepted']:.0f} ms/step, {res['evals'] / w:.1f} evals/s, "
              f"cpu {c / w:.1f} cores", flush=True)
    s, b = rows["serial"], rows["batch"]
    print(f"RESULT arm={args.arm} N={N} threads={args.threads} "
          f"serial_ms_per_step={1e3 * s[0]:.0f} batch_ms_per_step={1e3 * b[0]:.0f} "
          f"speedup={s[0] / b[0]:.2f} batch_evals_per_s={b[1]:.1f}", flush=True)


if __name__ == "__main__":
    main()
