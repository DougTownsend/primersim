"""Summarize results/explore16: worst-case log10 ratio per arm and N, with
search time, stop reason, and how fast best_F levelled off."""
import json, glob, os, re, sys

d = sys.argv[1] if len(sys.argv) > 1 else "results/explore16"
rows = {}
for f in glob.glob(os.path.join(d, "explore_*.json")):
    r = json.load(open(f))
    j = r["job"]
    tr = r["trace"]
    best = r["best_F"]; f0 = tr[0]["best_F"]
    def t_frac(fr):  # first time best_F reached f0 + fr*(best-f0)
        tgt = f0 + fr * (best - f0)
        return next(p["t"] for p in tr if p["best_F"] >= tgt) / 60
    def t_within(delta):
        return next(p["t"] for p in tr if p["best_F"] >= best - delta) / 60
    rows[(j["arm_label"] if "arm_label" in j else j["arm"], j["N"], j["alg"])] = dict(
        worst=r["evaluation"]["worst_log10_ratio"],
        primer=r["evaluation"]["worst_primer_score"],
        distinct=r["evaluation"]["distinct_primers"],
        el=r["elapsed_s"] / 60, last=r["last_improvement_s"] / 60,
        stop=r["stop_reason"], t95=t_frac(0.95), t01=t_within(0.1), f=f)
print(f"{'arm':10} {'alg':4} {'N':>4} {'worst log10':>11} {'distinct':>8} {'min run':>7} "
      f"{'last impr':>9} {'95% gain':>8} {'≤0.1 of best':>12}  stop")
for k in sorted(rows, key=lambda k: (k[1], k[0], k[2] != "sls")):
    v = rows[k]
    print(f"{k[0]:10} {k[2]:4} {k[1]:>4} {v['worst']:>11.3f} {v['distinct']:>8} {v['el']:>7.1f} "
          f"{v['last']:>9.1f} {v['t95']:>8.1f} {v['t01']:>12.1f}  {v['stop']}")
