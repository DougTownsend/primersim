"""Correctness tests for the incremental design state (primersim._core.Design).

Run:  python3 tests/test_design.py   (from any directory but the repo root)

Checks that every incremental path agrees with a from-scratch computation:
  * thermodynamic caches after set_sequence == a freshly built engine
  * rollback restores caches, scores and weights exactly
  * pair weights == Simulator.predict_ratio on the same sequences/addresses
  * primer scores == an independent numpy implementation of primergen's score
"""
import math
import os
import random
import sys

import numpy as np

from primersim import Simulator
from primersim import _core

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MV, DV, DNTP, TA = 50.0, 1.5, 0.8, 63.0
CONC, PRIMER, CYCLES = 6e-17, 250e-9, 30
R_GAS = 1.98720425864083

SEQS = [l.strip() for l in open(os.path.join(REPO, "primers.csv")) if l.strip()][:24]
ADDRS = [(2 * k, 2 * k + 1, False, False) for k in range(10)] + [(0, 3, False, False), (5, 2, False, False)]


def relerr(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


def mutate(seq, rng, n=2):
    s = list(seq)
    for pos in rng.sample(range(len(s)), n):
        s[pos] = rng.choice([c for c in "ACGT" if c != s[pos]])
    return "".join(s)


def make_design(seqs, score_kind):
    return _core.Design(seqs, MV, DV, DNTP, [TA] * CYCLES, CONC, PRIMER, PRIMER, 4, score_kind)


def cache_snapshot(d):
    M = 2 * d.num_primers()
    tot = [d.cache_total(a, b) for a in range(M) for b in range(a, M)]
    p3 = [d.cache_3p(a, b) for a in range(M) for b in range(M)]
    hp = [d.hairpin(s) for s in range(M)]
    return tot, p3, hp


def numpy_scores(d):
    """primergen's score from the cache, written independently."""
    P = d.num_primers(); M = 2 * P; T = TA + 273.15
    K = np.zeros((M, M))
    for a in range(M):
        for b in range(M):
            dh, ds = d.cache_total(a, b)
            K[a, b] = math.exp(-(dh - T * ds) / (R_GAS * T)) if math.isfinite(dh) else 0.0
    out = []
    for p in range(P):
        f, r = 2 * p, 2 * p + 1
        unintended = [K[f, s] for s in range(M) if s != r] + [K[r, s] for s in range(M) if s != f]
        assert len(unintended) == 4 * P - 2
        nonspec = -R_GAS * T * math.log(sum(unintended) / len(unintended))
        dh, ds = d.cache_total(f, r)
        out.append((nonspec - (dh - T * ds)) / 1000.0)
    return out


def test_cache_incremental_matches_fresh():
    rng = random.Random(1)
    full, score_only = make_design(SEQS, -1), make_design(SEQS, 0)
    seqs = list(SEQS)
    for _ in range(4):
        p = rng.randrange(len(seqs))
        seqs[p] = mutate(seqs[p], rng)
        for d in (full, score_only):
            d.set_sequence(p, seqs[p])
            d.commit()
    fresh = make_design(seqs, -1)
    assert cache_snapshot(full) == cache_snapshot(fresh), "incremental cache != fresh build"
    assert all(full.sequence(p) == seqs[p] for p in range(len(seqs)))
    # Score-only mode keeps just the total cache current (all its score reads).
    assert cache_snapshot(score_only)[0] == cache_snapshot(fresh)[0]
    try:
        score_only.set_addresses(ADDRS)
    except RuntimeError:
        pass
    else:
        raise AssertionError("set_addresses accepted a stale 3' cache")
    print("  4 mutations: incremental total/3'/hairpin caches identical to a fresh build; "
          "score-only mode keeps the total cache exact and refuses pair use")


def test_rollback_exact():
    rng = random.Random(2)
    d = make_design(SEQS, 0)
    d.set_addresses(ADDRS)
    before = (cache_snapshot(d), list(d.primer_scores()), d.weights().copy(),
              [d.address(k) for k in range(d.num_addresses())])
    d.set_sequence(3, mutate(SEQS[3], rng))
    d.set_address(4, (7, 2, False, False))
    d.set_sequence(2, mutate(SEQS[2], rng))
    assert d.pending() > 0
    d.rollback()
    after = (cache_snapshot(d), list(d.primer_scores()), d.weights().copy(),
             [d.address(k) for k in range(d.num_addresses())])
    assert before[0] == after[0] and before[1] == after[1] and before[3] == after[3]
    assert np.array_equal(before[2], after[2])
    assert d.sequence(3) == SEQS[3] and d.sequence(2) == SEQS[2]
    print("  3 moves then rollback: caches, scores, weights, addresses bit-identical")


def predict_weights(seqs, addrs):
    sim = Simulator(seqs, mv=MV, dv=DV, dntp=DNTP, num_cpu=4)
    sim.set_addresses([(f, r) for f, r, _, _ in addrs])
    sim.set_address_conc(CONC); sim.set_primer_conc(PRIMER); sim.set_temperature(TA)
    return sim.predict_ratio(cycles=CYCLES)


def test_pair_weights_match_predict_ratio():
    rng = random.Random(3)
    d = make_design(SEQS, -1)
    d.set_addresses(ADDRS)
    ref = predict_weights(SEQS, ADDRS)
    worst = float(np.max(np.abs(d.weights() - ref.weights) / np.maximum(ref.weights, 1e-300)))
    assert worst < 1e-12, worst
    # After incremental moves.
    seqs = list(SEQS); addrs = list(ADDRS)
    for step in range(5):
        if step % 2 == 0:
            p = rng.randrange(len(seqs)); seqs[p] = mutate(seqs[p], rng)
            d.set_sequence(p, seqs[p])
        else:
            k = rng.randrange(len(addrs))
            f, r = rng.sample(range(len(seqs)), 2)
            addrs[k] = (f, r, False, False); d.set_address(k, addrs[k])
        d.commit()
    ref = predict_weights(seqs, addrs)
    w = d.weights()
    worst = float(np.max(np.abs(w - ref.weights) / np.maximum(ref.weights, 1e-300)))
    q = np.array(d.address_log10_ratios())
    qref = np.log10(np.array(ref.ratios))
    print(f"  weights after 5 mixed moves vs fresh predict_ratio: worst relerr {worst:.1e}; "
          f"log10 ratio max diff {np.max(np.abs(q - qref)):.1e}")
    assert worst < 1e-12 and np.max(np.abs(q - qref)) < 1e-12


def test_primer_scores():
    rng = random.Random(4)
    d = make_design(SEQS, 0)
    # 1e-9, not 1e-10: an independent numpy recompute differs in rounding order
    # (and -march=native builds use FMA); observed 9.6e-11 locally, 1.0e-10 on Broadwell.
    got, want = d.primer_scores(), numpy_scores(d)
    assert max(relerr(a, b) for a, b in zip(got, want)) < 1e-9
    p = 5; d.set_sequence(p, mutate(SEQS[p], rng, 3)); d.commit()
    got, want = d.primer_scores(), numpy_scores(d)
    worst = max(relerr(a, b) for a, b in zip(got, want))
    print(f"  primer scores vs independent numpy recompute (after a mutation): worst relerr {worst:.1e}")
    assert worst < 1e-9
    d3 = make_design(SEQS, 1)
    assert len(d3.primer_scores()) == len(SEQS) and all(math.isfinite(x) for x in d3.primer_scores())


def test_homopolymer_limit():
    """Every arm uses the default SeqRules, which caps homopolymer runs at 3
    (GGG allowed, GGGG rejected). Sequence moves must respect it."""
    from primersim.design.seqs import SeqRules, random_valid, mutate as smut
    rules = SeqRules()
    assert rules.max_homopolymer == 3
    assert rules.is_valid("GGGTGGTTGGGTTGGGTTGT")
    assert not rules.is_valid("GGGGTGGTTGGGTTGGTTGT")
    rng = random.Random(5)
    seqs = [random_valid(rng, rules) for _ in range(200)]
    seqs += [t for s in seqs for t in [smut(s, rng, rules, 3)] if t]
    assert not any(b * 4 in s for s in seqs for b in "ACGT")
    print(f"  {len(seqs)} generated/mutated sequences, none with a run > 3")


def test_resume_from_checkpoint():
    """An SLS search stopped part-way resumes from its checkpoint: the clock,
    counters, improvement history, trace and best state carry over, and a
    final checkpoint goes straight to the result without searching."""
    import json, tempfile
    from primersim.design.run import run_job
    from primersim.design.search import load_checkpoint
    rules = {"length": 16, "gc_min": 6, "gc_max": 10}
    with tempfile.TemporaryDirectory() as tmp:
        for arm, tau in (("B", 0.15), ("A", 0.35)):
            ckpt = os.path.join(tmp, f"ckpt_{arm}.json")
            job = dict(arm=arm, variant="unique" if arm == "A" else None, alg="sls", N=6, seed=3,
                       budget_s=2.0, tau=tau, params={"m": 4, "noise": 0.1, "w": 0.2},
                       rules=rules, threads=2, evaluate=False, label=f"resume-{arm}",
                       track={"checkpoint_path": ckpt, "checkpoint_min_interval_s": 0.0,
                              "checkpoint_max_interval_s": 0.5})
            first = run_job(job)
            ck = load_checkpoint(ckpt)
            assert ck["final"] and ck["evals"] == first["evals"]
            assert len(ck["trace"]) == len(first["trace"]) == ck["trace_len"]
            assert ck["hist_F"] == sorted(ck["hist_F"]) and ck["hist_F"][-1] == first["best_F"]
            # Pretend the job was killed: an unfinished checkpoint 30 s old.
            ck["final"], ck["stop_reason"], ck["wall_time"] = False, None, ck["wall_time"] - 30
            again = run_job(dict(job, budget_s=4.0, resume=ck))
            assert again["elapsed_s"] >= 4.0 and again["stop_reason"] == "budget"
            assert again["evals"] > ck["evals"] and again["accepted"] >= ck["accepted"]
            assert again["best_F"] >= ck["best_F"] - 1e-9
            assert again["initial"] == first["initial"]
            assert again["trace"][:len(ck["trace"])] == ck["trace"]
            ts = [e["t"] for e in again["trace"]]
            assert ts == sorted(ts) and ts[len(ck["trace"])] >= ck["t"]
            assert len(again["resumes"]) == 1 and again["resumes"][0]["lost_s"] >= 30
            ck2 = load_checkpoint(ckpt)
            assert ck2["final"] and ck2["hist_t"][:len(ck["hist_t"])] == ck["hist_t"]
            assert len(ck2["trace"]) == len(again["trace"])
            if arm == "A":
                assert again["best"]["addresses"] == first["best"]["addresses"]
            # A final checkpoint: no search, same best state.
            done = run_job(dict(job, resume=ck2))
            assert done.get("from_checkpoint") and done["best"] == again["best"]
            assert done["evals"] == again["evals"]
            print(f"  arm {arm}: {ck['evals']} evals in {ck['t']:.1f} s, resumed to "
                  f"{again['evals']} in {again['elapsed_s']:.1f} s; best F {ck['best_F']:.3f} -> "
                  f"{again['best_F']:.3f}")


def test_plateau_stop_is_sticky():
    """A plateau rule that is met stops every algorithm promptly, including A'
    (hundreds of candidates per step, so the stop is first seen inside the
    candidate loop). Regression: the stop used to be seen once and lost."""
    from primersim.design.run import run_job
    rules = {"length": 16, "gc_min": 6, "gc_max": 10}
    base = dict(variant="unique", alg="sls", N=8, seed=1, budget_s=2.0, tau=0.35,
                params={"m": 16, "noise": 0.1, "w": 0.2}, rules=rules, threads=2, evaluate=False)
    a = run_job(dict(base, arm="A"))
    track = {"plateau": {"frac": 0.25, "eps": 1e9, "min_s": 1.0}}
    for arm, extra in (("A", {}), ("B", {"variant": None}), ("Aprime", {"source": a})):
        r = run_job(dict(base, arm=arm, budget_s=30.0, track=track, **extra))
        print(f"  {arm}: stopped at {r['elapsed_s']:.2f} s ({r['stop_reason']})")
        assert r["stop_reason"] == "plateau" and r["elapsed_s"] < 3.0


def main():
    failures = 0
    for name in ("test_cache_incremental_matches_fresh", "test_rollback_exact",
                 "test_pair_weights_match_predict_ratio", "test_primer_scores",
                 "test_homopolymer_limit", "test_resume_from_checkpoint",
                 "test_plateau_stop_is_sticky"):
        print(f"[{name}]")
        try:
            globals()[name]()
            print("  PASS\n")
        except AssertionError as e:
            failures += 1
            print(f"  FAIL: {e}\n")
    print("all tests passed" if not failures else f"{failures} test(s) failed")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
