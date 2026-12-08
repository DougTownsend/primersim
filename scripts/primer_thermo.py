"""Per-primer thermodynamics of finished exploration sets, by role (F / R).

For every finished SLS result (arms A, Aprime, B) and the random start, per
primer used by an address: intended-duplex dG (primer vs its complement) at
the run's anneal temperature, hairpin and self-dimer dG, GC count overall and
in the 3'-most 5 bases, and, for N <= --score-max-n, the specificity score
(primergen's: -RT ln(mean K over the set's unintended interactions) - dG
intended, kcal/mol; higher = more specific), from a Design over the set.
F/R roles come from the result's address list (F = first, R = second).

Writes results/primer_thermo/primers.csv (one row per primer per set) and
results/primer_thermo/addresses.csv (one row per address: F and R values and
the address's log10 ratio).
Run:  python scripts/primer_thermo.py [--score-max-n 400] [--threads 4]
      [--dirs explore16_nogc --out-dir results/primer_thermo_nogc]
"""
import argparse
import csv
import glob
import json
import os

from primersim import _core
from primersim.design import Conditions
from primersim.design.run import initial_state
from primersim.design.seqs import SeqRules

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def single(seq, cond):
    d = _core.Design([seq], cond.mv, cond.dv, cond.dntp, cond.profile(), cond.address_conc,
                     cond.primer_conc, cond.primer_conc, 1, -1)
    T = cond.ta + 273.15
    g = lambda e: (e[0] - T * e[1]) / 1000.0
    return {"dg_duplex": g(d.cache_total(0, 1)), "dg_hairpin": g(d.hairpin(0)),
            "dg_self": g(d.cache_total(0, 0))}


def scores(seqs, cond, threads):
    d = _core.Design(list(seqs), cond.mv, cond.dv, cond.dntp, cond.profile(), cond.address_conc,
                     cond.primer_conc, cond.primer_conc, threads, 0)
    return list(d.primer_scores())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--score-max-n", type=int, default=400)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--dirs", nargs="+", default=["explore16", "explore20"],
                    help="result directories under results/")
    ap.add_argument("--out-dir", default=os.path.join(REPO, "results", "primer_thermo"))
    args = ap.parse_args()
    OUT = args.out_dir
    os.makedirs(OUT, exist_ok=True)
    prow, arow = [], []
    for rd in args.dirs:
        for f in sorted(glob.glob(os.path.join(REPO, "results", rd, "explore_*_sls_*.json"))):
            r = json.load(open(f))
            job = r["job"]
            mer = job["rules"]["length"]
            arm = job.get("arm_label", job["arm"])
            if arm not in ("A", "Aprime", "B"):
                continue
            c = job["conditions"]
            cond = Conditions(mv=c["mv"], dv=c["dv"], dntp=c["dntp"], ta=c["ta"], cycles=c["cycles"],
                              address_conc=c["address_conc"], primer_conc=c["primer_conc"])
            sets = [(arm, r["best"]["sequences"], r["best"]["addresses"], r["evaluation"]["log10_ratios"])]
            if arm == "B":   # random start: same N, seed, rules
                rules = SeqRules(**job["rules"])
                s0, a0 = initial_state(job, rules)
                sets.append(("random", s0, a0, r["initial_evaluation"]["log10_ratios"]))
            for label, seqs, addrs, ratios in sets:
                N = len(addrs)
                sc = scores(seqs, cond, args.threads) if N <= args.score_max_n else None
                th = [single(s, cond) for s in seqs]
                role = {}
                for k, a in enumerate(addrs):
                    role.setdefault(a[0], []).append(("F", k))
                    role.setdefault(a[1], []).append(("R", k))
                for p, s in enumerate(seqs):
                    for rl, k in role.get(p, []):
                        prow.append(dict(mer=mer, arm=label, N=N, primer=p, role=rl, address=k, seq=s,
                                         gc=sum(ch in "GC" for ch in s),
                                         gc3=sum(ch in "GC" for ch in s[-5:]),
                                         score=("" if sc is None else sc[p]), **th[p]))
                for k, a in enumerate(addrs):
                    F, R = th[a[0]], th[a[1]]
                    arow.append(dict(mer=mer, arm=label, N=N, address=k, log10_ratio=ratios[k],
                                     dg_F=F["dg_duplex"], dg_R=R["dg_duplex"],
                                     score_F=("" if sc is None else sc[a[0]]),
                                     score_R=("" if sc is None else sc[a[1]])))
                print(f"{mer}-mer {label:6s} N={N:5d}{' (+scores)' if sc else ''}", flush=True)
    for name, rows in (("primers.csv", prow), ("addresses.csv", arow)):
        with open(os.path.join(OUT, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    print(f"wrote {OUT}/primers.csv ({len(prow)} rows), addresses.csv ({len(arow)} rows)")


if __name__ == "__main__":
    main()
