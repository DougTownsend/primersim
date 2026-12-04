#!/usr/bin/env python3
"""Summarize phase-three runs (pilot or sweep) from their result JSONs.

Run:  python3 scripts/phase3_summarize.py [results/phase3_pilot]
"""
from __future__ import annotations

import collections
import glob
import json
import os
import statistics
import sys


def load(d):
    runs = []
    for path in sorted(glob.glob(os.path.join(d, "main_*.json"))):
        with open(path) as fh:
            r = json.load(fh)
        if "error" in r:
            print(f"ERROR in {os.path.basename(path)}: {r['error']}")
            continue
        runs.append(r)
    return runs


def ms(xs):
    """mean ± sd; non-finite values are shown, not hidden."""
    import math
    if not xs:
        return "      -      "
    bad = sum(1 for x in xs if not math.isfinite(x))
    good = [x for x in xs if math.isfinite(x)]
    if bad:
        return f"{bad} non-finite!"
    if len(good) == 1:
        return f"{good[0]:6.2f}       "
    return f"{statistics.mean(good):6.2f} ± {statistics.stdev(good):4.2f}"


def last_improvement_fraction(r):
    """Fraction of the budget at which the best F was last improved."""
    best, t_best = None, 0.0
    for row in r["trace"]:
        if best is None or row["best_F"] > best + 1e-12:
            best, t_best = row["best_F"], row["t"]
    return t_best / max(r["job"]["budget_s"], 1e-9)


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "phase3_pilot")
    runs = load(d)
    groups = collections.defaultdict(list)
    initial = collections.defaultdict(list)
    for r in runs:
        j = r["job"]
        key = (j["N"], j["arm"], j.get("variant") or "-", j["alg"])
        groups[key].append(r)
        if "initial_evaluation" in r:
            initial[(j["N"], j["arm"], j.get("variant") or "-")].append(
                r["initial_evaluation"]["worst_log10_ratio"])

    out = []
    sizes = sorted({k[0] for k in groups})
    for N in sizes:
        out.append(f"\n=== N = {N} addresses: worst-case log10 ratio from simulate_all (mean ± sd over seeds) ===")
        out.append(f"{'arm':8}{'variant':8}{'algorithm':11}{'worst log10 ratio':>18}{'median':>16}"
                   f"{'worst primer score':>20}{'distinct':>9}{'last impr.':>11}{'evals':>9}")
        for arm, variant in (("A", "unique"), ("A", "shared"), ("Aprime", "unique"),
                             ("Aprime", "shared"), ("B", "-")):
            ini = initial.get((N, arm, variant))
            if ini:
                out.append(f"{arm:8}{variant:8}{'(random)':11}{ms(ini):>18}")
            for alg in ("descent", "sa", "sls", "primergen"):
                rs = groups.get((N, arm, variant, alg))
                if not rs:
                    continue
                ev = [r["evaluation"] for r in rs]
                out.append(
                    f"{arm:8}{variant:8}{alg:11}"
                    f"{ms([e['worst_log10_ratio'] for e in ev]):>18}"
                    f"{ms([e['median_log10_ratio'] for e in ev]):>16}"
                    f"{ms([e['worst_primer_score'] for e in ev]):>20}"
                    f"{statistics.mean(e['distinct_primers'] for e in ev):>9.1f}"
                    f"{statistics.mean(last_improvement_fraction(r) for r in rs):>11.2f}"
                    f"{statistics.mean(r['evals'] for r in rs):>9.0f}")

        # Best per arm (best algorithm by mean worst ratio; arm A = better variant).
        def best_of(arm, variants):
            best = None
            for v in variants:
                for alg in ("descent", "sa", "sls"):
                    rs = groups.get((N, arm, v, alg))
                    if rs:
                        m = statistics.mean(r["evaluation"]["worst_log10_ratio"] for r in rs)
                        if best is None or m > best[0]:
                            best = (m, v, alg)
            return best
        out.append("  best per arm (mean worst log10 ratio):")
        for arm, variants in (("A", ("unique", "shared")), ("Aprime", ("unique", "shared")), ("B", ("-",))):
            b = best_of(arm, variants)
            if b:
                out.append(f"    {arm:7} {b[0]:6.2f}   ({b[1]}, {b[2]})")

        # A' gain over its own source, paired by seed.
        gains = []
        for (n, arm, v, alg), rs in groups.items():
            if n != N or arm != "Aprime":
                continue
            for r in rs:
                src = groups.get((N, "A", v, alg), [])
                s = [x for x in src if x["job"]["seed"] == r["job"]["seed"]]
                if s:
                    gains.append(r["evaluation"]["worst_log10_ratio"] - s[0]["evaluation"]["worst_log10_ratio"])
        if gains:
            out.append(f"  A' gain over its A source: mean {statistics.mean(gains):+.2f} decades "
                       f"(min {min(gains):+.2f}, max {max(gains):+.2f}, n={len(gains)})")

        # Search objective vs evaluation for the predict_ratio arms.
        dev = [abs(r["best_qmin"] - r["evaluation"]["worst_log10_ratio"])
               for (n, arm, v, alg), rs in groups.items() if n == N and arm in ("B", "Aprime") for r in rs]
        if dev:
            out.append(f"  arms A'/B: |predicted worst - simulated worst| max {max(dev):.1e} decades")
    text = "\n".join(out)
    print(text)
    with open(os.path.join(d, "summary_table.txt"), "w") as fh:
        fh.write(text + "\n")


if __name__ == "__main__":
    main()
