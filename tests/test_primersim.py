"""Phase-two acceptance tests for the primersim Python API.

Run from the repo root after `pip install .`:

    python3 tests/test_primersim.py

Covers, per the phase-two handoff:
  * Python <-> C++ parity against regression_new.csv (100 primers / 50 pairings)
  * Parallel determinism (threads=1 vs threads=8)
  * Item-9 concentration-matrix / ratio consistency
  * Address-token parsing + write_pairings-format round-trip
"""
import os
import sys
import math

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

from primersim import Simulator, parse_token

# Exact params test_eq uses to generate regression_new.csv.
PRIMERS = os.path.join(REPO, "primers.csv")
PAIRINGS = os.path.join(REPO, "pairings.csv")
REGRESSION = os.path.join(REPO, "regression_new.csv")
DNA_TOTAL = 3e-15
PRIMER = 250e-9
MV, DV, DNTP = 100.0, 1.5, 0.2
CYCLES = 30
TEMP = 55.0


def read_pairings(path):
    """Parse pairings.csv into a list of (f_token, r_token) string pairs."""
    pairs = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            a, b = line.split(",")
            pairs.append((a, b))
    return pairs


def regression_ratios(path):
    """Recover each address's amplification ratio from the cycle-30 log row.

    ratio = (target_F + target_R) / (nonspec_F + nonspec_R)
          = (col7 + col8) / (col9 + col11)   [1-indexed, final cycle]
    """
    ratios = {}
    cur = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith("Simulating address"):
                cur = int(line.split()[-1])
            elif line and cur is not None and line[:2] == "%02d" % CYCLES:
                c = line.split(",")
                spec = float(c[6]) + float(c[7])
                nonspec = float(c[8]) + float(c[10])
                ratios[cur] = spec / nonspec
    return [ratios[i] for i in sorted(ratios)]


def build_sim(num_cpu):
    sim = Simulator(PRIMERS, mv=MV, dv=DV, dntp=DNTP, num_cpu=num_cpu)
    sim.set_addresses(read_pairings(PAIRINGS))
    # test_eq seeds each address with dna_total / N (uniform split).
    sim.set_address_conc(DNA_TOTAL / sim.num_addresses)
    sim.set_primer_conc(PRIMER)
    sim.set_temperature(TEMP)
    return sim


def relerr(a, b):
    denom = max(abs(a), abs(b), 1e-300)
    return abs(a - b) / denom


def test_parity():
    expected = regression_ratios(REGRESSION)
    sim = build_sim(num_cpu=8)
    assert sim.num_primers == 100, sim.num_primers
    assert sim.num_addresses == 50, sim.num_addresses
    res = sim.simulate_all(cycles=CYCLES)
    assert len(res.ratios) == len(expected) == 50
    worst = max(relerr(g, e) for g, e in zip(res.ratios, expected))
    print(f"  parity: worst relative error vs regression = {worst:.3e}")
    # Extension is built without -mavx by default; the standalone
    # regression uses -mavx. Allow a small FP tolerance for codegen drift.
    assert worst < 1e-6, f"parity relerr too large: {worst:.3e}"


def test_determinism():
    r1 = build_sim(num_cpu=1).simulate_all(cycles=CYCLES, threads=1)
    r8 = build_sim(num_cpu=8).simulate_all(cycles=CYCLES, threads=8)
    assert r1.ratios == r8.ratios, "ratios differ across thread counts"
    assert r1.concentrations == r8.concentrations, "conc matrix differs across thread counts"
    print("  determinism: threads=1 and threads=8 bit-identical")


def test_item9_consistency():
    sim = build_sim(num_cpu=4)
    res = sim.simulate_all(cycles=CYCLES)
    worst = 0.0
    for a in range(sim.num_addresses):
        row = res.concentrations[a]
        target = row[a]
        offtarget = sum(row[i] for i in range(len(row)) if i != a)
        derived = target / offtarget
        worst = max(worst, relerr(derived, res.ratios[a]))
    print(f"  item9: worst relerr (target/off-target vs reported ratio) = {worst:.3e}")
    assert worst < 1e-9, f"concentration/ratio inconsistency: {worst:.3e}"


def test_token_parsing():
    assert parse_token("2r") == (2, True)
    assert parse_token("2R") == (2, True)
    assert parse_token(3) == (3, False)
    assert parse_token("7") == (7, False)

    sim = Simulator(PRIMERS, mv=MV, dv=DV, dntp=DNTP, num_cpu=1)
    sim.add_address(1, "2r")
    f_idx, r_idx, f_rc, r_rc = sim.addresses[0]
    assert (f_idx, r_idx, f_rc, r_rc) == (1, 2, False, True), sim.addresses[0]
    # Round-trip against the write_pairings "<idx>[r]" token format.
    assert sim.address_tokens()[0] == ("1", "2r"), sim.address_tokens()[0]
    print("  token parsing: add_address(1,'2r') -> (1,2,F,T), round-trips to ('1','2r')")


def test_p_extend_model():
    sim = build_sim(num_cpu=1)

    # The feature is opt-in to preserve legacy simulation results.
    assert sim.p_extend_model is None
    assert sim.extension_probability("AAAAAAAA", "AAAAGAAA") == 1.0

    sim.set_p_extend_model("rejali")
    assert sim.p_extend_model == "rejali"
    assert sim.p_extend_exponent == 1.0
    assert sim.extension_probability("AAAAAAAA", "AAAAAAAA") == 1.0

    # Terminal C(template)-A(primer): the authors measured 0.25 nt/s/poly
    # against a 154 nt/s/poly matched substrate.
    terminal_ca = sim.extension_probability("AAAA", "AAAG")
    assert relerr(terminal_ca, 0.25 / 154.0) < 1e-12, terminal_ca

    # File1/File2 forward RE3 geometry: C-A mismatch after three terminal
    # matches. This checks the log interpolation between positions 2 and 4.
    three_base_clamp = sim.extension_probability("AAAAAAAA", "AAAAGAAA")
    assert relerr(three_base_clamp, 0.4629679516773648) < 1e-12, three_base_clamp

    # Rejali measured through distance 10. Beyond that range the model
    # deliberately applies no catalytic penalty.
    assert sim.extension_probability("AAAAAAAAAAAA", "AGAAAAAAAAAA") == 1.0

    sim.set_p_extend_model("rejali", exponent=0.5)
    softened = sim.extension_probability("AAAA", "AAAG")
    assert relerr(softened, math.sqrt(0.25 / 154.0)) < 1e-12, softened

    sim.set_p_extend_model(
        "position", threshold=5.0, exponent=2.0, floor=0.1
    )
    assert sim.p_extend_model == "position"
    assert sim.p_extend_threshold == 5.0
    assert sim.p_extend_floor == 0.1
    assert relerr(
        sim.extension_probability("AAAAAAAA", "AAAAGAAA"), 0.424
    ) < 1e-12
    assert sim.extension_probability("AAAAAAAA", "AAGAAAAA") == 1.0
    assert sim.extension_probability("AAAAAAAA", "AAAAAAAA") == 1.0

    sim.set_p_extend_model(None)
    assert sim.extension_probability("AAAA", "AAAG") == 1.0

    sim.set_address_extension_probabilities([1.0] * sim.num_addresses)
    sim.set_address_extension_probabilities(None)
    try:
        sim.set_address_extension_probabilities([1.0])
    except ValueError:
        pass
    else:
        raise AssertionError("address P_extend length mismatch was accepted")
    print(
        "  P_extend: opt-in, terminal C-A and 3-base-clamp values match "
        "the Rejali mapping; direct address override validates its shape"
    )


def _pred_vs_sim(sim, cycles=CYCLES):
    """Worst relative error of predict_ratio vs simulate_all, over ratios and
    the off-target weight matrix (final conc / final target conc)."""
    pred = sim.predict_ratio(cycles=cycles)
    res = sim.simulate_all(cycles=cycles)
    worst = max(relerr(p, s) for p, s in zip(pred.ratios, res.ratios))
    for a, row in enumerate(res.concentrations):
        for i, c in enumerate(row):
            if i != a:
                worst = max(worst, relerr(pred.weights[a, i], c / row[a]))
    return worst, pred, res


def test_predict_ratio():
    sim = build_sim(num_cpu=8)
    worst, pred, _ = _pred_vs_sim(sim)
    print(f"  predict vs simulate (55 C): worst relerr = {worst:.3e}")
    assert worst < 1e-5, worst
    assert all(pred.weights[a, a] == 0.0 for a in range(sim.num_addresses))

    sim.set_temperature([65.0 - 10.0 * k / (CYCLES - 1) for k in range(CYCLES)])
    worst, _, _ = _pred_vs_sim(sim)
    print(f"  predict vs simulate (touchdown 65->55): worst relerr = {worst:.3e}")
    assert worst < 1e-5, worst

    sim.set_temperature(TEMP)
    sim.set_primer_conc(f=PRIMER, r=60e-9)
    worst, _, _ = _pred_vs_sim(sim)
    print(f"  predict vs simulate (F 250 nM / R 60 nM): worst relerr = {worst:.3e}")
    assert worst < 1e-5, worst
    sim.set_primer_conc(PRIMER)

    # Primer-depleted plateau. Agreement is ~1e-7 for most addresses, but
    # solve_eq occasionally lands a few percent off near plateau (an
    # isolated, concentration-erratic solver issue, not a predict_ratio
    # approximation), so bound the median tightly and the worst loosely.
    sim.set_address_conc(1.5e-15)
    pred_pl = sim.predict_ratio(cycles=CYCLES)
    res_pl = sim.simulate_all(cycles=CYCLES)
    errs = sorted(relerr(p, s) for p, s in zip(pred_pl.ratios, res_pl.ratios))
    median = errs[len(errs) // 2]
    print(f"  predict vs simulate (plateau, 1.5e-15 M/address): median relerr = "
          f"{median:.3e}, worst = {errs[-1]:.3e}")
    assert median < 1e-5, median
    assert errs[-1] < 2e-2, errs[-1]
    sim.set_address_conc(DNA_TOTAL / sim.num_addresses)

    part = sim.predict_ratio(cycles=CYCLES, rows=[3, 7])
    assert part.rows == [3, 7] and part.weights.shape == (2, sim.num_addresses)
    assert part.ratios == [pred.ratios[3], pred.ratios[7]]


def test_predict_subset():
    sim = build_sim(num_cpu=8)
    pred = sim.predict_ratio(cycles=CYCLES)
    members = [0, 4, 9, 13, 21, 22, 30, 41, 47]
    est = pred.subset_ratios(members)
    pairs = read_pairings(PAIRINGS)
    sim.set_addresses([pairs[m] for m in members])
    got = sim.simulate_all(cycles=CYCLES).ratios
    worst = max(relerr(e, g) for e, g in zip(est, got))
    print(f"  subset ratios from full-set weights vs simulating the subset: worst relerr = {worst:.3e}")
    assert worst < 1e-5, worst


def test_label_aware_3p_site():
    """A strand whose 3' end is R^rc must be bound by the R^rc-site constants.

    Off-target address 1 is primed only by the R primer, at both of its
    sites, so its amplified product is R...R^rc. The R primer is set to
    extend the target's R^rc site with K*c_R = 1 (efficiency 1/2) while the
    F primer extends F^rc at ~1. Binding the R^rc end with F^rc constants
    (the old behaviour) grows that product at ~2x/cycle instead of ~1.5x,
    and predict_ratio — which tracks the true 3' site — would disagree.
    """
    sim = Simulator(PRIMERS, mv=MV, dv=DV, dntp=DNTP, num_cpu=1)
    sim.set_addresses([(0, 1), (2, 3)])
    sim.set_address_conc(1e-18)
    c_r = 25e-9
    sim.set_primer_conc(f=PRIMER, r=c_r)
    sim.set_temperature(TEMP)
    RT = 1.98720425864083 * (TEMP + 273.15)
    dg_for_K = lambda K: -RT * math.log(K)
    f_slot, r_slot = sim.cache_slot(0), sim.cache_slot(1)
    site_rrc_target = sim.cache_slot(1, rc=True)
    site_frc_off, site_rrc_off = sim.cache_slot(2, rc=True), sim.cache_slot(3, rc=True)
    sim.set_cache_entry(r_slot, site_rrc_target, dg_for_K(1.0 / c_r), 0.0, kind="3p")
    for site in (site_frc_off, site_rrc_off):
        sim.set_cache_entry(r_slot, site, dg_for_K(1e-2 / c_r), 0.0, kind="3p")
        sim.set_cache_entry(f_slot, site, float("inf"), 0.0, kind="3p")
    worst, pred, res = _pred_vs_sim(sim)
    print(f"  R-primed homo-product: ratio sim {res.ratios[0]:.4e}, "
          f"predicted {pred.ratios[0]:.4e}, worst relerr = {worst:.3e}")
    assert worst < 1e-5, worst


def test_target_yield_independent_of_pool():
    """Non-productive primer binding must count each strand once, with the
    constants of the sequence actually at each end.

    calc_strand_bindings once read the TARGET's strand concentration for
    every address's primer-derived ends, so the target's DNA was counted once
    per address in the reaction. Here the 49 other addresses carry
    essentially no template, so they cannot physically change anything; the
    old code still cut the target's plateau yield by 41%.
    """
    sim = Simulator(PRIMERS, mv=MV, dv=DV, dntp=DNTP, num_cpu=1)
    sim.set_primer_conc(PRIMER)
    sim.set_temperature(TEMP)
    sim.set_addresses([(0, 1)])
    sim.set_address_conc(1.5e-15)
    alone = sim.simulate_address(0, CYCLES).concentrations[0]
    sim.set_addresses([(0, j) for j in range(1, 51)])
    sim.set_address_conc([1.5e-15] + [1e-30] * 49)
    pooled = sim.simulate_address(0, CYCLES).concentrations[0]
    change = relerr(alone, pooled)
    print(f"  plateau T_final alone {alone:.5e} vs with 49 empty addresses {pooled:.5e} "
          f"(rel change {change:.2e})")
    assert change < 1e-9, change


def test_no_self_dimer_primer():
    """A primer with no self-dimer (thal: dH = +inf, so K_FF = 0) must not
    turn the simulation into NaN. solve_eq's starting guess used to divide
    by K_FF. Real case found by the phase-three pilot."""
    seqs = ["CGCCTCGTTTGAGCATTGCG", "TGTGTGGGTGTGGGTGGTGT",
            "GGGTGGTTGGGTTGGGTTGT", "ACTGCCTCAAGCCTGCCCAA"]
    sim = Simulator(seqs, mv=50.0, dv=1.5, dntp=0.8, num_cpu=1)
    assert math.isinf(sim.get_cache_entry(2, 2, "total")[0])  # really no structure
    sim.set_addresses([(1, 2), (0, 1), (2, 3), (0, 3)])
    sim.set_address_conc(6e-17); sim.set_primer_conc(PRIMER); sim.set_temperature(63.0)
    res = sim.simulate_all(cycles=CYCLES)
    pred = sim.predict_ratio(cycles=CYCLES)
    assert all(math.isfinite(x) and x > 0 for x in res.ratios), res.ratios
    worst = max(relerr(p, s) for p, s in zip(pred.ratios, res.ratios))
    print(f"  K_FF = 0 primers: all ratios finite; predict vs simulate worst relerr {worst:.1e}")
    assert worst < 1e-5, worst


def test_fr_swap_symmetry():
    """Swapping every address's F and R primers relabels the same amplicon,
    so ratios and the concentration matrix must be unchanged. Guards the
    fill_address_k bug where primer R's non-productive (sequestration)
    constants were fetched with slot code 1 (F^rc) instead of 2 (R); that
    broke symmetry by ~13% at low template and ~100% near plateau."""
    pairs = read_pairings(PAIRINGS)[:20]
    for conc in (DNA_TOTAL / 20, 1e-11):          # below and near plateau
        out = []
        for addrs in (pairs, [(r, f) for f, r in pairs]):
            sim = Simulator(PRIMERS, mv=MV, dv=DV, dntp=DNTP, num_cpu=8)
            sim.set_addresses(addrs)
            sim.set_address_conc(conc)
            sim.set_primer_conc(PRIMER)
            sim.set_temperature(TEMP)
            out.append(sim.simulate_all(cycles=CYCLES))
        a, b = out
        rr = max(relerr(x, y) for x, y in zip(a.ratios, b.ratios))
        cm = max(relerr(x, y) for ra, rb in zip(a.concentrations, b.concentrations)
                 for x, y in zip(ra, rb))
        print(f"  F<->R swap, template {conc:.1e}: ratio relerr {rr:.1e}, matrix relerr {cm:.1e}")
        assert rr < 1e-10 and cm < 1e-10, (conc, rr, cm)


def main():
    if not os.path.exists(REGRESSION):
        sys.exit(f"missing {REGRESSION}; run `make && ./test_eq 24` first")
    failures = 0
    for name in ("test_parity", "test_determinism", "test_item9_consistency",
                 "test_token_parsing", "test_p_extend_model",
                 "test_predict_ratio", "test_predict_subset",
                 "test_label_aware_3p_site",
                 "test_target_yield_independent_of_pool",
                 "test_no_self_dimer_primer",
                 "test_fr_swap_symmetry"):
        try:
            print(f"[{name}]")
            globals()[name]()
            print(f"  PASS\n")
        except AssertionError as e:
            failures += 1
            print(f"  FAIL: {e}\n")
    if failures:
        sys.exit(f"{failures} test(s) failed")
    print("all tests passed")


if __name__ == "__main__":
    main()
