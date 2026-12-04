#!/usr/bin/env python3
"""Summarize the long pilot (pilot 2) from whatever result JSONs exist.

Works on partial results, so it can be run as each Slurm job finishes.

  1. Final results per (N, arm, algorithm, variant tag): worst-case log10
     ratio from simulate_all, median, distinct primers, throughput.
  2. Anytime curves: mean best search objective F at fractions of the
     budget L, read from the traces. SLS and primergen are anytime, so this
     is what a shorter budget would have given. (SA's schedule depends on
     its budget, so SA is compared at L/2 vs L as separate runs instead.)
     F is kcal/mol for arm A and log10 ratio for A'/B. B-sym (descent,
     variant "sym") uses tau = 1/ln 10, so its F is on the same log10 scale
     but softer than the other B rows (tau = 0.095): compare its final
     simulate_all column, not its curve values, with them.
  3. A' gain over its own A source (paired by seed).

Run:  python3 scripts/phase3_summarize2.py [results/phase3_pilot2]
"""
from __future__ import annotations

import collections
import glob
import json
import math
import os
import statistics
import sys

FRACTIONS = (1 / 16, 1 / 8, 1 / 4, 1 / 2, 3 / 4, 1.0)


def ms(xs):
    if not xs:
        return "-"
    bad = sum(1 for x in xs if not math.isfinite(x))
    if bad:
        return f"{bad} non-finite!"
    if len(xs) == 1:
        return f"{xs[0]:.2f}"
    return f"{statistics.mean(xs):.2f} ± {statistics.stdev(xs):.2f}"


def best_at(trace, t):
    b = None
    for row in trace:
        if row["t"] > t:
            break
        b = row["best_F"]
    return b if b is not None else trace[0]["best_F"]


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "phase3_pilot2")
    groups, initial, errors = collections.defaultdict(list), collections.defaultdict(list), []
    for path in sorted(glob.glob(os.path.join(d, "main_*.json"))):
        with open(path) as fh:
            r = json.load(fh)
        if "error" in r:
            errors.append(f"{os.path.basename(path)}: {r['error']}")
            continue
        j = r["job"]
        groups[(j["N"], j["arm"], j["alg"], j.get("tag", ""))].append(r)
        if "initial_evaluation" in r:
            initial[j["N"]].append(r["initial_evaluation"]["worst_log10_ratio"])

    out = []
    if errors:
        out += ["ERRORS:"] + [f"  {e}" for e in errors]
    arm_order = {"A": 0, "Aprime": 1, "B": 2}
    for N in sorted({k[0] for k in groups}):
        keys = sorted((k for k in groups if k[0] == N), key=lambda k: (arm_order[k[1]], k[2], k[3]))
        out.append(f"\n=== N = {N}: final worst-case log10 ratio from simulate_all (mean ± sd over seeds) ===")
        if initial[N]:
            out.append(f"  random starting sets: {ms(initial[N])}")
        out.append(f"{'arm':7} {'alg':10} {'variant':12} {'n':>2} {'worst log10':>14} {'median':>13} "
                   f"{'distinct':>8} {'evals/s':>8} {'budget':>7}")
        for k in keys:
            rs = groups[k]
            ev = [r["evaluation"] for r in rs]
            rate = statistics.mean(r["evals"] / max(r["elapsed_s"], 1e-9) for r in rs)
            out.append(f"{k[1]:7} {k[2]:10} {k[3].lstrip('_') or '-':12} {len(rs):>2} "
                       f"{ms([e['worst_log10_ratio'] for e in ev]):>14} "
                       f"{ms([e['median_log10_ratio'] for e in ev]):>13} "
                       f"{statistics.mean(e['distinct_primers'] for e in ev):>8.1f} "
                       f"{rate:>8.1f} {rs[0]['job']['budget_s'] / 60:>5.0f}m")

        out.append(f"\n  anytime curves, N = {N}: mean best F at fraction of budget "
                   f"(A: kcal/mol; A'/B: log10 ratio)")
        out.append(f"  {'arm':7} {'alg':10} {'variant':12} " + " ".join(f"{f:>7.3g}" for f in FRACTIONS)
                   + "   gain in last half")
        for k in keys:
            if k[2] not in ("sls", "primergen", "unitdescent", "descent"):
                continue
            rs = groups[k]
            row = [statistics.mean(best_at(r["trace"], f * r["job"]["budget_s"]) for r in rs)
                   for f in FRACTIONS]
            out.append(f"  {k[1]:7} {k[2]:10} {k[3].lstrip('_') or '-':12} "
                       + " ".join(f"{v:>7.3f}" for v in row) + f"   {row[-1] - row[3]:+.3f}")

        gains = []
        for k in keys:
            if k[1] != "Aprime":
                continue
            src_tag = k[3].replace("_from", "")
            src = {r["job"]["seed"]: r for r in groups.get((N, "A", k[2], src_tag), [])}
            for r in groups[k]:
                s = src.get(r["job"]["seed"])
                if s:
                    gains.append(r["evaluation"]["worst_log10_ratio"] - s["evaluation"]["worst_log10_ratio"])
        if gains:
            out.append(f"\n  A' gain over its A source: mean {statistics.mean(gains):+.2f} decades "
                       f"(min {min(gains):+.2f}, max {max(gains):+.2f}, n={len(gains)})")

        # B started from A'-SLS: gain over that source, paired by seed.
        ap_src = {}
        for k in keys:
            if k[1] == "Aprime" and k[2] == "sls":
                ap_src.update({r["job"]["seed"]: r for r in groups[k]})
        for k in keys:
            if k[1] != "B" or not k[3].startswith("_fromAp"):
                continue
            g = [r["evaluation"]["worst_log10_ratio"] - ap_src[r["job"]["seed"]]["evaluation"]["worst_log10_ratio"]
                 for r in groups[k] if r["job"]["seed"] in ap_src]
            if g:
                out.append(f"  B ({k[2]} {k[3].lstrip('_')}) gain over its A'-SLS source: mean "
                           f"{statistics.mean(g):+.2f} decades (min {min(g):+.2f}, max {max(g):+.2f}, n={len(g)})")
    text = "\n".join(out)
    print(text)
    with open(os.path.join(d, "summary_table.txt"), "w") as fh:
        fh.write(text + "\n")


if __name__ == "__main__":
    main()
