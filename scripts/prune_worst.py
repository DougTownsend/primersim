"""Greedy worst-address pruning of a finished design.

Start from a result's best design (e.g. 16-mer B at N = 1600), repeatedly
remove the address with the worst log10 ratio (its two primers go with it),
re-score the remaining set, and stop at --to addresses. Records the
worst/median log10 ratio at every size from N down to --to.

Scoring: predict_ratio's weight matrix W (Design.weights, N x N), built once.
W[a][i] (off-target product of address i / target product in a's run)
depends only on addresses a and i (target_run uses only a's pairing,
offtarget_conc only (a, i)), so the ratio of a in any subset S is
-log10(sum_{i in S} W[a][i]): removing an address only drops a column.
Checked at --check sizes against the reference evaluation
(primersim.design.run.evaluate: simulate_all on the subset alone).

Run as a Slurm job (the N = 1600 cache build is heavy):
  python scripts/prune_worst.py results/explore16/explore_B_sls_N1600_s0.json \
      --to 25 --threads 32 --out results/prune16/prune_B_N1600.json
"""
import argparse
import json
import os
import time

import numpy as np

from primersim import _core
from primersim.design import Conditions
from primersim.design.run import evaluate


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("result")
    ap.add_argument("--to", type=int, default=25)
    ap.add_argument("--threads", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--check", type=int, nargs="*", default=[800, 400, 200, 100, 50, 25],
                    help="sizes at which the pruned set is re-evaluated from scratch")
    args = ap.parse_args()

    r = json.load(open(args.result))
    job = r["job"]
    c = job["conditions"]
    cond = Conditions(mv=c["mv"], dv=c["dv"], dntp=c["dntp"], ta=c["ta"], cycles=c["cycles"],
                      address_conc=c["address_conc"], primer_conc=c["primer_conc"])
    seqs = list(r["best"]["sequences"])
    addrs = [tuple(a[:2]) for a in r["best"]["addresses"]]
    N = len(addrs)
    print(f"{job['label']}: N={N}, {len(seqs)} primers, reported worst "
          f"{r['evaluation']['worst_log10_ratio']:.6f}", flush=True)

    t0 = time.perf_counter()
    d = _core.Design(seqs, cond.mv, cond.dv, cond.dntp, cond.profile(), cond.address_conc,
                     cond.primer_conc, cond.primer_conc, args.threads, -1)
    d.set_addresses([(f, rr, False, False) for f, rr in addrs])
    W = np.asarray(d.weights(), dtype=float).reshape(N, N)
    q_design = np.asarray(d.address_log10_ratios())
    q_w = -np.log10(W.sum(axis=1))
    print(f"W built in {time.perf_counter() - t0:.0f} s; max |ratio from W - Design| "
          f"{np.max(np.abs(q_w - q_design)):.2e}; worst {q_w.min():.6f}", flush=True)

    alive = np.ones(N, dtype=bool)
    curve, removed, checks = [], [], []
    for n in range(N, args.to - 1, -1):
        idx = np.flatnonzero(alive)
        rs = W[np.ix_(idx, idx)].sum(axis=1)       # exact row sums over the subset
        q = -np.log10(rs)
        k = int(np.argmin(q))
        curve.append({"n": n, "worst": float(q[k]), "median": float(np.median(q)),
                      "p10": float(np.percentile(q, 10)), "worst_address": int(idx[k])})
        if n in args.check:
            sub = [addrs[i] for i in idx]
            used = sorted({p for a in sub for p in a})
            remap = {p: j for j, p in enumerate(used)}
            t1 = time.perf_counter()
            ev = evaluate([seqs[p] for p in used], [(remap[f], remap[rr]) for f, rr in sub],
                          cond, threads=args.threads)
            ref = np.asarray(ev["log10_ratios"])
            checks.append({"n": n, "worst_W": float(q.min()), "worst_sim": ev["worst_log10_ratio"],
                           "max_abs_diff": float(np.max(np.abs(ref - q))),
                           "addresses": [list(addrs[i]) for i in idx]})
            print(f"check n={n}: worst from W {q.min():.6f}, simulate_all {ev['worst_log10_ratio']:.6f}, "
                  f"max |diff| over addresses {checks[-1]['max_abs_diff']:.2e} "
                  f"({time.perf_counter() - t1:.0f} s)", flush=True)
        if n == args.to:
            break
        alive[idx[k]] = False
        removed.append(int(idx[k]))
        if n % 100 == 0:
            print(f"n={n}: worst {q[k]:.4f} median {np.median(q):.4f}", flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    final = [addrs[i] for i in np.flatnonzero(alive)]
    json.dump({"source": os.path.abspath(args.result), "job": job, "N": N, "to": args.to,
               "curve": curve, "removed_order": removed, "checks": checks,
               "final_addresses": [list(a) for a in final],
               "final_sequences": [[seqs[f], seqs[rr]] for f, rr in final]},
              open(args.out, "w"))
    print(f"wrote {args.out}; worst at n={args.to}: {curve[-1]['worst']:.4f}", flush=True)


if __name__ == "__main__":
    main()
