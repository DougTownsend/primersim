"""Summarize results/primer_thermo/*.csv: F vs R per set (see primer_thermo.py).

Per (length, arm, N): mean and SD of the intended-duplex dG for F and R
primers, the mean within-address difference F - R with its paired z
(mean / (sd / sqrt(n))), the F-R correlation within addresses, and (N <= 400)
the same for the specificity score. Also the correlation of an address's
log10 ratio with its weaker (less negative) duplex dG.
Run: python scripts/primer_thermo_summary.py [results/primer_thermo_nogc]
"""
import csv
import os
from collections import defaultdict

import numpy as np

import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(REPO, "results", "primer_thermo")


def paired(a, b):
    d = a - b
    sd = d.std(ddof=1) if len(d) > 1 else 0.0
    return d.mean(), (d.mean() / (sd / np.sqrt(len(d))) if sd > 0 else float("nan"))


def main():
    groups = defaultdict(list)
    for r in csv.DictReader(open(os.path.join(D, "addresses.csv"))):
        groups[(int(r["mer"]), r["arm"], int(r["N"]))].append(r)
    order = {"random": 0, "A": 1, "Aprime": 2, "B": 3}
    cols = ["mer", "arm", "N", "dgF", "dgR", "sdF", "sdR", "d_FR", "z_FR", "r_FR", "r_weak",
            "sF", "sR", "ds_FR", "zs_FR"]
    out = []
    for key in sorted(groups, key=lambda k: (k[0], k[2], order[k[1]])):
        g = groups[key]
        f = lambda c: np.array([float(r[c]) for r in g])
        dF, dR, q = f("dg_F"), f("dg_R"), f("log10_ratio")
        dm, dz = paired(dF, dR)
        row = dict(mer=key[0], arm=key[1], N=key[2], dgF=dF.mean(), dgR=dR.mean(),
                   sdF=dF.std(ddof=1), sdR=dR.std(ddof=1), d_FR=dm, z_FR=dz,
                   r_FR=np.corrcoef(dF, dR)[0, 1], r_weak=np.corrcoef(q, np.maximum(dF, dR))[0, 1])
        if g[0]["score_F"] != "":
            sF, sR = f("score_F"), f("score_R")
            sm, sz = paired(sF, sR)
            row.update(sF=sF.mean(), sR=sR.mean(), ds_FR=sm, zs_FR=sz)
        out.append(row)
    print(" ".join(f"{c:>7s}" for c in cols))
    for r in out:
        print(" ".join(f"{r[c]:7.3f}" if isinstance(r.get(c), float) else f"{str(r.get(c, '')):>7s}" for c in cols))
    with open(os.path.join(D, "summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main()
