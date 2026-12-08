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


def test_rowsum_incremental_matches_fresh():
    """Incremental row sums (with the periodic full recompute) after many
    committed and rolled-back moves equal a fresh build's."""
    rng = random.Random(4)
    d = make_design(SEQS, -1)
    d.set_addresses(ADDRS)
    seqs, addrs = list(SEQS), list(ADDRS)
    n_moves = 3 * len(ADDRS) + 5               # crosses several full recomputes
    for _ in range(n_moves):
        if rng.random() < 0.7:
            p = rng.randrange(len(seqs))
            s = mutate(seqs[p], rng)
            d.set_sequence(p, s)
            if rng.random() < 0.6:
                d.commit(); seqs[p] = s
            else:
                d.rollback()
        else:
            k = rng.randrange(len(addrs))
            f, r = rng.sample(range(len(seqs)), 2)
            d.set_address(k, (f, r, False, False))
            if rng.random() < 0.6:
                d.commit(); addrs[k] = (f, r, False, False)
            else:
                d.rollback()
    fresh = make_design(seqs, -1)
    fresh.set_addresses(addrs)
    assert np.array_equal(d.weights(), fresh.weights()), "weights differ from a fresh build"
    q, qf = np.array(d.address_log10_ratios()), np.array(fresh.address_log10_ratios())
    worst = float(np.max(np.abs(q - qf)))
    assert worst < 1e-10, worst
    print(f"  {n_moves} mixed moves (commit/rollback): weights identical to a fresh build, "
          f"log10 ratios within {worst:.1e}")


def test_seq_conflicts():
    """seq_conflicts(p, seq) is true exactly when p taking seq would make
    some address's F and R sequences equal (brute force over addresses);
    and repeated candidate batches of varying size (the persistent worker
    pool, reused overlay buffers) still match set_sequence."""
    d = make_design(SEQS, -1)
    d.set_addresses(ADDRS)
    rng = random.Random(9)
    seqs = list(SEQS)
    n_true = 0
    for p in range(len(seqs)):
        for q in range(len(seqs)):
            want = any((f == p and seqs[r] == seqs[q]) or (r == p and seqs[f] == seqs[q])
                       for f, r, _, _ in ADDRS)
            assert d.seq_conflicts(p, seqs[q]) == want, (p, q)
            n_true += want
    assert n_true > 0
    b = make_design(SEQS, -1)
    b.set_addresses(ADDRS)
    for size in (1, 7, 2, 12, 3):
        cands = [(p, mutate(seqs[p], rng)) for p in (rng.randrange(len(seqs)) for _ in range(size))]
        got = d.evaluate_candidates(cands)
        t = d.batch_timing()
        assert set(t) == {"prep_wall", "prep_cpu", "thal_wall", "thal_cpu", "score_wall", "score_cpu"}
        for (p, sq), q in zip(cands, got):
            b.set_sequence(p, sq)
            assert np.array_equal(np.asarray(q), np.array(b.address_log10_ratios())), (size, p)
            b.rollback()
    print(f"  {n_true} conflicting (p, seq) pairs found exactly; batch sizes 1-12 match")


def test_candidates_match_set_sequence():
    """evaluate_candidates gives, per candidate, exactly the objective that
    set_sequence would produce (bitwise), and apply_candidate leaves the
    design in exactly set_sequence's state. Covers pair ratios (crossing the
    periodic full row-sum recompute), total-K scores and 3'-K scores."""
    rng = random.Random(6)
    cases = [(-1, True), (0, False), (1, False)]
    for score_kind, with_addrs in cases:
        a, b = make_design(SEQS, score_kind), make_design(SEQS, score_kind)
        if with_addrs:
            a.set_addresses(ADDRS); b.set_addresses(ADDRS)
        read = (lambda d: np.array(d.address_log10_ratios())) if with_addrs \
            else (lambda d: np.array(d.primer_scores()))
        seqs = list(SEQS)
        steps = 2 * len(ADDRS) + 3
        for step in range(steps):
            cands = []
            for _ in range(5):
                p = rng.randrange(len(seqs))
                cands.append((p, mutate(seqs[p], rng, rng.choice([1, 2, 3]))))
            got = a.evaluate_candidates(cands)
            for (p, sq), q in zip(cands, got):
                b.set_sequence(p, sq)
                want = read(b)
                b.rollback()
                assert np.array_equal(np.asarray(q), want), \
                    (score_kind, step, float(np.max(np.abs(np.asarray(q) - want))))
            c = rng.randrange(len(cands))
            a.apply_candidate(c); a.commit()
            b.set_sequence(*cands[c]); b.commit()
            seqs[cands[c][0]] = cands[c][1]
            assert np.array_equal(read(a), read(b))
        assert cache_snapshot(a) == cache_snapshot(b)
        if with_addrs:
            assert np.array_equal(a.weights(), b.weights())
        else:
            assert list(a.primer_scores()) == list(b.primer_scores())
        # Batch is invalidated by any state change.
        a.evaluate_candidates([(0, mutate(seqs[0], rng))])
        a.set_sequence(1, mutate(seqs[1], rng)); a.rollback()
        try:
            a.apply_candidate(0)
        except RuntimeError:
            pass
        else:
            raise AssertionError("stale candidate batch was applied")
    print(f"  score_kind -1 (pairs), 0, 1: every candidate bit-identical to set_sequence; "
          f"{steps} applied candidates leave identical caches and objectives")


def test_sls_batch_matches_serial():
    """run_sls with parallel candidate evaluation follows exactly the serial
    trajectory (same moves, same F), for arm B and arm A."""
    from primersim.design import Conditions
    from primersim.design.problems import PairProblem, PrimerProblem
    from primersim.design.search import run_sls
    from primersim.design.seqs import SeqRules
    L = len(SEQS[0])
    rules = SeqRules(length=L, gc_min=0, gc_max=L)
    cond = Conditions(ta=TA)
    addrs = [(2 * k, 2 * k + 1) for k in range(len(SEQS) // 2)]
    for arm in ("B", "A"):
        out = []
        for batch in (False, True):
            if arm == "B":
                prob = PairProblem(SEQS, addrs, cond, rules, allow_seq=True, threads=4,
                                   allow_pointer=False)
                tau = 0.15
            else:
                prob = PrimerProblem(SEQS, cond, rules, score_kind=0, threads=4)
                tau = 0.35
            res = run_sls(prob, tau, 1e9, random.Random(11), m=8, noise=0.1,
                          batch=batch, max_steps=30)
            out.append((res["best_F"], res["evals"], res["accepted"],
                        res["best"]["sequences"], prob.sequences(), list(prob.q())))
        assert out[0] == out[1], f"arm {arm}: batch and serial trajectories differ"
        print(f"  arm {arm}: 30 SLS steps, {out[0][1]} evaluations: batch == serial "
              f"(best_F {out[0][0]:.6f})")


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


def test_stop_signal_saves_and_resumes():
    """SIGUSR1 / SIGTERM during a search (time-limit warning, preemption,
    scancel): an unfinished checkpoint is written at once, SearchInterrupted
    is raised (no result), and a resume continues from that checkpoint."""
    import signal, tempfile, threading, time
    from primersim.design.run import run_job
    from primersim.design.search import (load_checkpoint, install_stop_signals,
                                         clear_stop_signal, SearchInterrupted)
    rules = {"length": 16, "gc_min": 6, "gc_max": 10}
    old = {sg: signal.getsignal(sg) for sg in (signal.SIGTERM, signal.SIGUSR1)}
    try:
        install_stop_signals()
        with tempfile.TemporaryDirectory() as tmp:
            for arm, tau, sig in (("B", 0.15, signal.SIGUSR1), ("A", 0.35, signal.SIGTERM)):
                ckpt = os.path.join(tmp, f"ckpt_sig_{arm}.json")
                job = dict(arm=arm, variant="unique" if arm == "A" else None, alg="sls", N=6,
                           seed=3, budget_s=60.0, tau=tau, params={"m": 4, "noise": 0.1, "w": 0.2},
                           rules=rules, threads=2, evaluate=False, label=f"sig-{arm}",
                           track={"checkpoint_path": ckpt, "checkpoint_min_interval_s": 10.0,
                                  "checkpoint_max_interval_s": 300.0})
                timer = threading.Timer(1.0, os.kill, (os.getpid(), sig))
                t0 = time.time()
                timer.start()
                try:
                    run_job(job)
                except SearchInterrupted as e:
                    assert e.args[0] == sig.name
                else:
                    raise AssertionError("search was not interrupted")
                finally:
                    timer.cancel()
                took = time.time() - t0
                assert took < 10, took
                clear_stop_signal()
                ck = load_checkpoint(ckpt)
                assert not ck["final"] and ck["stop_reason"] is None
                assert ck["evals"] > 0 and abs(ck["t"] - took) < 2.0
                again = run_job(dict(job, budget_s=ck["t"] + 1.0, resume=ck))
                assert again["stop_reason"] == "budget" and again["evals"] > ck["evals"]
                assert again["best_F"] >= ck["best_F"] - 1e-9
                assert load_checkpoint(ckpt)["final"]
                print(f"  arm {arm}: {sig.name} after {took:.1f} s -> unfinished checkpoint "
                      f"({ck['evals']} evals), resumed to {again['evals']} evals")
    finally:
        clear_stop_signal()
        for sg, h in old.items():
            signal.signal(sg, h)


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


def test_thal_cache_file():
    """A thal-cache file reproduces the thal sweep exactly: same pool, a
    reordered subset, and a pool with a few new primers (recomputed); it is
    refused at other cations, when most primers are new, and (for a file
    whose 3' cache is stale) wherever the 3' cache is needed."""
    import tempfile
    rng = random.Random(7)
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "thal.bin")
        d0 = make_design(SEQS, -1)
        d0.save_thal_cache(path)
        assert not os.path.exists(path + ".tmp")

        def load(seqs, score_kind=-1, mv=MV, f=path):
            return _core.Design(seqs, mv, DV, DNTP, [TA] * CYCLES, CONC, PRIMER, PRIMER, 3,
                                score_kind, f)

        d1 = load(SEQS)
        assert d1.cache_loaded() and d1.cache_repaired() == 0
        assert cache_snapshot(d1) == cache_snapshot(d0)
        d0.set_addresses(ADDRS); d1.set_addresses(ADDRS)
        assert np.array_equal(np.asarray(d1.weights()), np.asarray(d0.weights()))

        # Same order with a few new primers (a resume): bit-identical.
        same_order = list(SEQS)
        for p in (3, 15):
            same_order[p] = mutate(same_order[p], rng)
        d = load(same_order)
        assert d.cache_loaded() and d.cache_repaired() == 2
        assert cache_snapshot(d) == cache_snapshot(make_design(same_order, -1))
        # Reordered pools: thal_any is symmetric only up to rounding, so a
        # pair whose argument order flips may differ in the last bit.
        changed = list(reversed(SEQS))
        for p in (1, 8, 20):
            changed[p] = mutate(changed[p], rng)
        subset = [SEQS[i] for i in (9, 2, 17, 4, 11, 0)]
        for seqs, repaired in ((changed, 3), (subset, 0)):
            d = load(seqs)
            assert d.cache_loaded() and d.cache_repaired() == repaired, (d.cache_repaired(), repaired)
            (tot, p3, hp), (tot0, p30, hp0) = cache_snapshot(d), cache_snapshot(make_design(seqs, -1))
            assert p3 == p30 and hp == hp0
            assert all(relerr(x, y) < 1e-12 for e, e0 in zip(tot, tot0) for x, y in zip(e, e0)
                       if math.isfinite(y))
            assert all((x == y) for e, e0 in zip(tot, tot0) for x, y in zip(e, e0)
                       if not math.isfinite(y))

        assert not load([mutate(x, rng) for x in SEQS]).cache_loaded()   # mostly new
        assert not load(SEQS, mv=MV + 1).cache_loaded()                  # other cations
        assert not load(SEQS, f=os.path.join(tmp, "missing.bin")).cache_loaded()

        # Arm A's score-only state: 3' cache stale after set_sequence.
        a = make_design(SEQS, 0)
        a.set_sequence(5, mutate(SEQS[5], rng))
        with_pending = True
        try:
            a.save_thal_cache(os.path.join(tmp, "x.bin"))
        except RuntimeError:
            with_pending = False
        assert not with_pending, "save must refuse uncommitted changes"
        a.commit()
        stale = os.path.join(tmp, "stale.bin")
        a.save_thal_cache(stale)
        a_seqs = [a.sequence(p) for p in range(a.num_primers())]
        assert not load(a_seqs, -1, f=stale).cache_loaded()
        d = load(a_seqs, 0, f=stale)
        assert d.cache_loaded() and d.cache_repaired() == 0
        assert cache_snapshot(d)[0] == cache_snapshot(make_design(a_seqs, 0))[0]
        assert np.array_equal(np.asarray(d.primer_scores()), np.asarray(make_design(a_seqs, 0).primer_scores()))
        assert not Simulator(a_seqs, mv=MV, dv=DV, dntp=DNTP, num_cpu=2,
                             thal_cache=stale).thal_cache_info[0]

        # Simulator: loads the Design's file; simulate_all unchanged.
        def ratios(sim):
            sim.set_addresses([(f, r) for f, r, _, _ in ADDRS])
            sim.set_address_conc(CONC); sim.set_primer_conc(PRIMER); sim.set_temperature(TA)
            return sim.simulate_all(cycles=CYCLES, threads=2).ratios
        sim = Simulator(same_order, mv=MV, dv=DV, dntp=DNTP, num_cpu=2, thal_cache=path)
        assert sim.thal_cache_info == (True, 2)
        assert ratios(sim) == ratios(Simulator(same_order, mv=MV, dv=DV, dntp=DNTP, num_cpu=2))
        sim = Simulator(changed, mv=MV, dv=DV, dntp=DNTP, num_cpu=2, thal_cache=path)
        assert sim.thal_cache_info == (True, 3)
        r, r0 = ratios(sim), ratios(Simulator(changed, mv=MV, dv=DV, dntp=DNTP, num_cpu=2))
        assert max(relerr(x, y) for x, y in zip(r, r0)) < 1e-9
        print(f"  file {os.path.getsize(path)} bytes for {len(SEQS)} primers")


def test_run_job_thal_cache():
    """run_job writes the thal cache after setup and as sequences change,
    a resume loads it, and the evaluation it feeds is unchanged."""
    import contextlib, io, tempfile
    from primersim.design.run import run_job, evaluate
    from primersim.design.problems import Conditions
    from primersim.design.search import load_checkpoint
    rules = {"length": 16, "gc_min": 6, "gc_max": 10}
    with tempfile.TemporaryDirectory() as tmp:
        ckpt, cache = os.path.join(tmp, "ckpt.json"), os.path.join(tmp, "thal.bin")
        job = dict(arm="B", variant=None, alg="sls", N=6, seed=3, budget_s=2.0, tau=0.15,
                   params={"m": 4, "noise": 0.1, "w": 0.2}, rules=rules, threads=2,
                   label="cache-B", thal_cache=cache,
                   track={"checkpoint_path": ckpt, "checkpoint_min_interval_s": 0.0,
                          "checkpoint_max_interval_s": 0.5, "thal_cache_interval_s": 0.0})
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            first = run_job(job)
        log = out.getvalue()
        assert "full thal sweep" in log and "thal cache saved" in log, log
        assert os.path.exists(cache) and not os.path.exists(cache + ".tmp")
        def same_eval(e, ref):   # the primer-score Design is a reordered subset: rounding
            assert e["log10_ratios"] == ref["log10_ratios"]
            assert relerr(e["worst_primer_score"], ref["worst_primer_score"]) < 1e-12
            assert {k: v for k, v in e.items() if k != "worst_primer_score"} == \
                {k: v for k, v in ref.items() if k != "worst_primer_score"}
        same_eval(first["evaluation"], evaluate(first["best"]["sequences"],
                                                first["best"]["addresses"], Conditions(), 2))
        # A' (sequences fixed) from that result: its resume loads the file
        # with nothing to recompute. (B's resume starts from its best state,
        # which may differ from the saved current state in many primers.)
        ckpt2, cache2 = os.path.join(tmp, "ckpt_ap.json"), os.path.join(tmp, "thal_ap.bin")
        apj = dict(job, arm="Aprime", variant="unique", tau=0.15, source=first, label="cache-Ap",
                   params={"m": 4, "noise": 0.1, "w": 0.2}, thal_cache=cache2,
                   track=dict(job["track"], checkpoint_path=ckpt2))
        with contextlib.redirect_stdout(io.StringIO()):
            ap = run_job(apj)
        ck = load_checkpoint(ckpt2)
        ck["final"], ck["stop_reason"] = False, None
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            again = run_job(dict(apj, budget_s=3.0, resume=ck))
        assert f"loaded from {cache2}, 0 primers recomputed" in out.getvalue(), out.getvalue()
        assert again["best"]["sequences"] == ap["best"]["sequences"] == first["best"]["sequences"]
        same_eval(again["evaluation"], evaluate(again["best"]["sequences"],
                                                again["best"]["addresses"], Conditions(), 2))
        # cache_only: build and save, no search; the search after it loads the file.
        cache3 = os.path.join(tmp, "thal_ap3.bin")
        apj3 = dict(apj, thal_cache=cache3, cache_only=True,
                    track=dict(job["track"], checkpoint_path=os.path.join(tmp, "ckpt_ap3.json")))
        with contextlib.redirect_stdout(io.StringIO()):
            r = run_job(apj3)
        assert r == {"cache_only": True, "thal_cache": cache3} and os.path.exists(cache3)
        assert not os.path.exists(apj3["track"]["checkpoint_path"])
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            run_job(dict(apj3, cache_only=False))
        assert f"loaded from {cache3}, 0 primers recomputed" in out.getvalue(), out.getvalue()


def main():
    failures = 0
    for name in ("test_cache_incremental_matches_fresh", "test_rollback_exact",
                 "test_rowsum_incremental_matches_fresh",
                 "test_seq_conflicts",
                 "test_candidates_match_set_sequence", "test_sls_batch_matches_serial",
                 "test_pair_weights_match_predict_ratio", "test_primer_scores",
                 "test_homopolymer_limit", "test_resume_from_checkpoint",
                 "test_stop_signal_saves_and_resumes",
                 "test_plateau_stop_is_sticky", "test_thal_cache_file",
                 "test_run_job_thal_cache"):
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
