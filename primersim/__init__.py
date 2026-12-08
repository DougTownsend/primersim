"""primersim — Python interface to the C++ PCR equilibrium simulator.

The heavy lifting (thermodynamics + parallel numerics) lives in the
compiled ``primersim._core`` extension. This module owns the *experiment
description*: address tokens, binom(N, 2) enumeration, touchdown temperature
profiles, scalar->vector broadcasting, output shaping, and validation.

Example
-------
    from primersim import Simulator

    sim = Simulator("primers.csv", mv=100, dv=1.5, dntp=0.2, num_cpu=8)
    sim.add_address(1, "2r")          # primer 1 fwd, RC of primer 2 reverse
    sim.add_address(3, 4)
    sim.set_address_conc(3e-15 / 2)   # per-address initial template conc
    sim.set_primer_conc(250e-9)
    sim.set_temperature(55.0)         # constant; pass a list for touchdown
    res = sim.simulate_all(cycles=30)
    print(res.ratios)                 # one amplification ratio per address
    print(res.concentrations)         # N x N final F+R totals
"""

from __future__ import annotations

import itertools
import math
import warnings
from typing import Iterable, List, Optional, Sequence, Tuple, Union

from . import _core

__all__ = [
    "Simulator",
    "AddressResult",
    "BatchResult",
    "PredictResult",
    "parse_token",
]

Token = Union[int, str]


def parse_token(tok: Token) -> Tuple[int, bool]:
    """Parse a primer-slot token into ``(primer_index, is_reverse_complement)``.

    An ``int`` (or a bare digit string) names the primer's literal sequence.
    A ``"<idx>r"`` token (e.g. ``"2r"``) names that primer's reverse
    complement — the same convention as ``pairings.csv`` (``"0r,4"``).
    """
    if isinstance(tok, bool):  # bool is an int subclass; reject to avoid surprises
        raise TypeError(f"invalid primer token: {tok!r}")
    if isinstance(tok, int):
        if tok < 0:
            raise ValueError(f"primer index must be non-negative: {tok}")
        return tok, False
    if isinstance(tok, str):
        s = tok.strip()
        rc = False
        if s and s[-1] in ("r", "R"):
            rc = True
            s = s[:-1]
        if not s or not s.isdigit():
            raise ValueError(f"invalid primer token: {tok!r}")
        return int(s), rc
    raise TypeError(f"primer token must be int or str, got {type(tok).__name__}")


class AddressResult:
    """Result of :meth:`Simulator.simulate_address`.

    Attributes
    ----------
    ratio : float
        target concentration / sum of off-target concentrations.
    concentrations : list[float]
        Final total DNA (F-strand + R-strand) of every address present in
        this run — one float per address.
    """

    __slots__ = ("ratio", "concentrations")

    def __init__(self, ratio: float, concentrations: List[float]):
        self.ratio = ratio
        self.concentrations = concentrations

    def __repr__(self) -> str:
        return f"AddressResult(ratio={self.ratio!r}, concentrations=[{len(self.concentrations)} values])"


class BatchResult:
    """Result of :meth:`Simulator.simulate_all`.

    Attributes
    ----------
    ratios : list[float]
        One amplification ratio per address.
    concentrations : list[list[float]]
        N x N matrix. Row ``a`` is address ``a``'s simulation; entry
        ``[a][i]`` is the final F+R total of address ``i`` in that run.
    """

    __slots__ = ("ratios", "concentrations")

    def __init__(self, ratios: List[float], concentrations: List[List[float]]):
        self.ratios = ratios
        self.concentrations = concentrations

    def __repr__(self) -> str:
        n = len(self.ratios)
        return f"BatchResult(ratios=[{n} values], concentrations={n}x{n})"


class PredictResult:
    """Result of :meth:`Simulator.predict_ratio`.

    Attributes
    ----------
    rows : list[int]
        Address indices whose runs were predicted (row ``r`` of ``ratios`` /
        ``weights`` belongs to address ``rows[r]``).
    ratios : list[float]
        Predicted amplification ratio for each row's address, i.e. what
        ``simulate_all(...).ratios`` would return for it.
    weights : numpy.ndarray
        ``len(rows) x N`` array. ``weights[r, i]`` is the final F+R total of
        address ``i`` divided by the final target total in the run of address
        ``rows[r]`` (0 on the diagonal). ``ratios[r] == 1 / weights[r].sum()``.

    Each weight depends only on the two addresses involved, so the ratio an
    address would have within any subset of the configured addresses is
    ``1 / weights[r, subset].sum()`` — see :meth:`subset_ratios`. This makes
    the matrix a precomputed, additive "distance" for set optimization.
    """

    __slots__ = ("rows", "ratios", "weights")

    def __init__(self, rows: List[int], ratios: List[float], weights):
        self.rows = rows
        self.ratios = ratios
        self.weights = weights

    def subset_ratios(self, members: Sequence[int]) -> List[float]:
        """Predicted ratio of each address in ``members`` if only the
        addresses in ``members`` were in the reaction. Every member must be
        one of :attr:`rows`."""
        members = list(dict.fromkeys(int(m) for m in members))
        pos = {a: r for r, a in enumerate(self.rows)}
        out = []
        for a in members:
            if a not in pos:
                raise ValueError(f"address {a} was not among the predicted rows")
            s = float(self.weights[pos[a], members].sum())
            out.append(1.0 / s if s > 0.0 else math.inf)
        return out

    def __repr__(self) -> str:
        n = self.weights.shape[1] if self.weights.ndim == 2 else 0
        return f"PredictResult(ratios=[{len(self.ratios)} values], weights={len(self.rows)}x{n})"


class Simulator:
    """Stateful wrapper around the compiled PCR simulator.

    Parameters
    ----------
    primers_file : str or sequence of str
        Path to a primer pool file (one ACGT sequence per line), or the
        primer sequences themselves.
    mv, dv, dntp : float
        Monovalent cation, divalent cation, and dNTP concentrations. These
        are baked into the dH/dS cache at construction; changing them later
        via :meth:`set_cations` rebuilds the (expensive) cache.
    num_cpu : int
        Default worker-thread count for :meth:`simulate_all`.
    thal_cache : str, optional
        A file written by :meth:`save_thal_cache` (or ``Design.save_thal_cache``)
        at the same cations. The dH/dS cache is filled from it instead of the
        full pairwise thal sweep; primers it lacks are recomputed. A missing
        or unusable file falls back to the sweep (see :attr:`thal_cache_info`).
    """

    def __init__(self, primers_file: Union[str, Sequence[str]], mv: float, dv: float, dntp: float,
                 num_cpu: int, dh_3p_offset: float = 0.0,
                 p_extend_model: Optional[str] = None,
                 p_extend_exponent: float = 1.0,
                 p_extend_threshold: float = 10.0,
                 p_extend_floor: float = 0.0,
                 thal_cache: Optional[str] = None):
        tc = [str(thal_cache)] if thal_cache else []   # (older builds lack the argument)
        if isinstance(primers_file, (str, bytes)) or hasattr(primers_file, "__fspath__"):
            self._engine = _core.Engine(str(primers_file), float(mv), float(dv),
                                        float(dntp), int(num_cpu), *tc)
        else:
            self._engine = _core.Engine([str(x) for x in primers_file], float(mv),
                                        float(dv), float(dntp), int(num_cpu), *tc)
        self._num_cpu = int(num_cpu)
        self._mv, self._dv, self._dntp = float(mv), float(dv), float(dntp)
        if dh_3p_offset:
            self._engine.set_3p_dh_offset(float(dh_3p_offset))
        self._dh_3p_offset = float(dh_3p_offset)
        self._p_extend_model: Optional[str] = None
        self._p_extend_exponent = float(p_extend_exponent)
        self._p_extend_threshold = float(p_extend_threshold)
        self._p_extend_floor = float(p_extend_floor)
        if p_extend_model is not None:
            self.set_p_extend_model(
                p_extend_model,
                exponent=p_extend_exponent,
                threshold=p_extend_threshold,
                floor=p_extend_floor,
            )

        # Experiment description, filled via the setters below.
        self._addresses: List[Tuple[int, int, bool, bool]] = []
        self._address_conc: Optional[Union[float, List[float]]] = None
        self._primer_f: Optional[float] = None
        self._primer_r: Optional[float] = None
        self._temperature: Optional[Union[float, List[float]]] = None

    # ---- introspection -------------------------------------------------

    @property
    def num_primers(self) -> int:
        return self._engine.num_primers()

    @property
    def num_addresses(self) -> int:
        return len(self._addresses)

    @property
    def addresses(self) -> List[Tuple[int, int, bool, bool]]:
        """Current addresses as ``(f_idx, r_idx, f_rc, r_rc)`` tuples."""
        return list(self._addresses)

    def address_tokens(self) -> List[Tuple[str, str]]:
        """Addresses rendered back to ``("<idx>[r]", "<idx>[r]")`` tokens.

        Round-trips against the ``pairings.csv`` / ``write_pairings`` format.
        """
        def tok(idx: int, rc: bool) -> str:
            return f"{idx}r" if rc else f"{idx}"
        return [(tok(f, frc), tok(r, rrc)) for (f, r, frc, rrc) in self._addresses]

    # ---- address configuration ----------------------------------------

    def add_address(self, f: Token, r: Token) -> None:
        """Append one address = (forward slot, reverse slot).

        Each slot is a primer index (literal sequence) or a ``"<idx>r"``
        token (that primer's reverse complement). e.g. ``add_address(1, "2r")``.
        """
        f_idx, f_rc = parse_token(f)
        r_idx, r_rc = parse_token(r)
        self._check_index(f_idx)
        self._check_index(r_idx)
        self._addresses.append((f_idx, r_idx, f_rc, r_rc))

    def set_addresses(self, addresses: Iterable[Sequence[Token]]) -> None:
        """Bulk-replace all addresses. Each element is an ``(f, r)`` pair of
        tokens (see :meth:`add_address`)."""
        new: List[Tuple[int, int, bool, bool]] = []
        for pair in addresses:
            if len(pair) != 2:
                raise ValueError(f"each address must be an (f, r) pair, got {pair!r}")
            f_idx, f_rc = parse_token(pair[0])
            r_idx, r_rc = parse_token(pair[1])
            self._check_index(f_idx)
            self._check_index(r_idx)
            new.append((f_idx, r_idx, f_rc, r_rc))
        self._addresses = new

    def enumerate_pairs(self, indices: Optional[Sequence[int]] = None) -> None:
        """Set addresses to every binom(N, 2) unordered pair of primers.

        Enumeration is done here in Python (``itertools.combinations``), not
        in C++. ``indices`` defaults to all primers; both slots use each
        primer's literal (forward) sequence.
        """
        if indices is None:
            indices = range(self._engine.num_primers())
        self.set_addresses(list(itertools.combinations(indices, 2)))

    # ---- concentrations / cations / temperature ------------------------

    def set_address_conc(self, conc: Union[float, Sequence[float]]) -> None:
        """Initial template concentration seeded into each address.

        A scalar applies the same value to every address; a sequence gives a
        per-address value (length must equal the address count at simulate
        time).
        """
        if _is_scalar(conc):
            self._address_conc = float(conc)
        else:
            self._address_conc = [float(x) for x in conc]

    def set_primer_conc(self, x: Optional[float] = None, *,
                        f: Optional[float] = None,
                        r: Optional[float] = None) -> None:
        """Set forward/reverse primer concentrations.

        ``set_primer_conc(x)`` sets both F and R to ``x``.
        ``set_primer_conc(f=..., r=...)`` sets them independently — F and R
        are distinct, independently-depleted species in the engine.
        """
        if x is not None:
            if f is not None or r is not None:
                raise ValueError("pass either a positional scalar or f=/r=, not both")
            self._primer_f = self._primer_r = float(x)
        else:
            if f is None or r is None:
                raise ValueError("set_primer_conc needs either x, or both f= and r=")
            self._primer_f = float(f)
            self._primer_r = float(r)

    def set_cations(self, mv: float, dv: float, dntp: float) -> None:
        """Change cations and **rebuild the dH/dS cache** (expensive)."""
        warnings.warn(
            "set_cations rebuilds the dimer cache (full pairwise thal sweep) — "
            "this is expensive; avoid calling it in a loop.",
            stacklevel=2,
        )
        self._engine.set_cations(float(mv), float(dv), float(dntp))
        self._mv, self._dv, self._dntp = float(mv), float(dv), float(dntp)

    def set_3p_dh_offset(self, dh: float) -> None:
        """Constant enthalpy offset (dH, cal/mol) added to the 3'-anchored
        (productive/extending) bindings only — a model for the extra
        stability the polymerase provides at the primer 3' junction.

        Applied per-simulate at K computation; it does **not** rebuild the
        dH/dS cache, so it is cheap to sweep. Negative values stabilize the
        productive complex. The non-amplifying remainder of each duplex is
        unaffected.
        """
        self._engine.set_3p_dh_offset(float(dh))
        self._dh_3p_offset = float(dh)

    @property
    def dh_3p_offset(self) -> float:
        return self._dh_3p_offset

    def set_p_extend_model(self, model: Optional[str],
                           *, exponent: float = 1.0,
                           threshold: float = 10.0,
                           floor: float = 0.0) -> None:
        """Configure the empirical probability of extension.

        ``model="rejali"`` uses the nearest 3'-mismatch position and
        mismatch identity to scale productively bound primer according to
        Rejali, Moric, and Wittwer (Clinical Chemistry 2018, 64:801-809).
        The position curve is interpolated in log relative-rate space.

        ``model="position"`` ignores mismatch identity and uses
        ``floor + (1-floor)*(distance/threshold)**exponent`` below
        ``threshold``, where distance is the matched 3' tail length. At or
        above the threshold, extension probability is 1.

        For the Rejali model, ``exponent=1`` uses the rate mapping directly;
        values between 0 and 1 soften it, and 0 removes its penalty. The
        position model requires an exponent greater than zero. Pass ``None``
        or ``"off"`` to restore the legacy assumption that every productively
        bound primer extends.

        Both sequence-derived models use only the mismatch nearest the 3' end;
        Primer3 thermodynamics continue to account for all mismatches in
        binding.
        """
        exponent = float(exponent)
        threshold = float(threshold)
        floor = float(floor)
        if not math.isfinite(exponent) or exponent < 0:
            raise ValueError("p_extend exponent must be finite and >= 0")
        if not math.isfinite(threshold) or threshold <= 0:
            raise ValueError("p_extend threshold must be finite and > 0")
        if not math.isfinite(floor) or not 0 <= floor <= 1:
            raise ValueError("p_extend floor must be finite and in [0, 1]")
        normalized = None if model is None else str(model).strip().lower()
        if normalized in (None, "", "off", "none"):
            self._engine.set_rejali_p_extend(False, exponent)
            self._engine.set_position_p_extend(
                False, threshold, max(exponent, 1.0), floor)
            self._p_extend_model = None
        elif normalized == "rejali":
            self._engine.set_rejali_p_extend(True, exponent)
            self._engine.set_position_p_extend(
                False, threshold, max(exponent, 1.0), floor)
            self._p_extend_model = "rejali"
        elif normalized in ("position", "3p_position"):
            if exponent <= 0:
                raise ValueError(
                    "position-model exponent must be finite and > 0")
            self._engine.set_rejali_p_extend(False, exponent)
            self._engine.set_position_p_extend(
                True, threshold, exponent, floor)
            self._p_extend_model = "position"
        else:
            raise ValueError(
                "p_extend model must be None/'off', 'rejali', or 'position'")
        self._p_extend_exponent = exponent
        self._p_extend_threshold = threshold
        self._p_extend_floor = floor

    @property
    def p_extend_model(self) -> Optional[str]:
        return self._p_extend_model

    @property
    def p_extend_exponent(self) -> float:
        return self._p_extend_exponent

    @property
    def p_extend_threshold(self) -> float:
        return self._p_extend_threshold

    @property
    def p_extend_floor(self) -> float:
        return self._p_extend_floor

    def extension_probability(self, primer: str, target_site: str) -> float:
        """Return the configured sequence-derived extension probability.

        ``primer`` and ``target_site`` are both written 5'->3' in primer
        identity orientation. A perfect match returns 1. If the model is off,
        every input returns 1.
        """
        return float(self._engine.configured_extension_probability(
            str(primer).upper(), str(target_site).upper()))

    def set_address_extension_probabilities(
            self, probabilities: Optional[Sequence[float]]) -> None:
        """Override ``P_extend`` directly for each configured address.

        ``probabilities[i]`` is applied to every productive primer/end
        interaction with target address ``i``. This address-level override
        takes precedence over the sequence-derived Rejali model and is meant
        for calibration and sensitivity analysis. Pass ``None`` to clear it.
        """
        if probabilities is None:
            self._engine.set_address_p_extend([])
            return
        values = [float(value) for value in probabilities]
        if len(values) != len(self._addresses):
            raise ValueError(
                "extension probability count must equal number of addresses")
        if any(not math.isfinite(value) or not 0.0 <= value <= 1.0
               for value in values):
            raise ValueError(
                "address extension probabilities must be finite and in [0, 1]")
        self._engine.set_address_p_extend(values)

    # ---- thal-cache files ------------------------------------------------

    def save_thal_cache(self, path: str) -> None:
        """Write the dH/dS cache (with the primer sequences and cations) to
        ``path`` (atomically, via ``path.tmp``), for ``thal_cache=`` later."""
        self._engine.save_thal_cache(str(path))

    @property
    def thal_cache_info(self) -> Tuple[bool, int]:
        """(loaded from ``thal_cache``, primers recomputed while loading)."""
        return bool(self._engine.cache_loaded()), int(self._engine.cache_repaired())

    # ---- manual thermodynamic-cache control ----------------------------
    #
    # By default the engine fills its dH/dS cache with primer3's `thal`. These
    # methods let you overwrite it with values from any external predictor
    # (ViennaRNA, oxDNA, NUPACK, a lookup table, ...), so primersim's PCR
    # equilibrium runs on that predictor's thermodynamics instead of thal.
    #
    # The cache is keyed by SLOT = 2*primer_index + kind, where kind 0 is the
    # primer's literal sequence and kind 1 its reverse complement. There are
    # `num_cache_slots` = 2*num_primers slots. Two caches, mirroring what
    # primersim consumes:
    #   * "total" (thal_any)   — the full/most-stable interaction (symmetric)
    #   * "3p"    (thal_end1)   — slot a's 3' end anchored (productive/amplifying)
    # dH is cal/mol, dS is cal/mol/K; the engine forms K(T) = exp(-(dH - T*dS)
    # / (R*T)) each cycle. Construction and set_cations() repopulate from thal,
    # so call these AFTER them.

    @property
    def num_cache_slots(self) -> int:
        """Number of cache slots (= 2 * num_primers)."""
        return self._engine.num_slots()

    def cache_slot(self, primer_idx: int, rc: bool = False) -> int:
        """Slot index for a primer's sequence (``rc=False``) or its reverse
        complement (``rc=True``): ``2*primer_idx + int(rc)``."""
        self._check_index(primer_idx)
        return 2 * primer_idx + (1 if rc else 0)

    def get_cache_entry(self, a: int, b: int, kind: str = "total") -> Tuple[float, float]:
        """Return ``(dH, dS)`` for the interaction between slots ``a`` and ``b``.
        ``kind`` is ``"total"`` (thal_any) or ``"3p"`` (thal_end1, slot ``a``'s
        3' end anchored)."""
        if kind == "total":
            return self._engine.get_cache_total(a, b)
        if kind in ("3p", "three_prime"):
            return self._engine.get_cache_3p(a, b)
        raise ValueError("kind must be 'total' or '3p'")

    def set_cache_entry(self, a: int, b: int, dh: float, ds: float,
                        kind: str = "total") -> None:
        """Overwrite one cache entry (see :meth:`get_cache_entry`)."""
        if kind == "total":
            self._engine.set_cache_total(a, b, float(dh), float(ds))
        elif kind in ("3p", "three_prime"):
            self._engine.set_cache_3p(a, b, float(dh), float(ds))
        else:
            raise ValueError("kind must be 'total' or '3p'")

    def set_dimer_cache(self, total_fn=None, three_prime_fn=None) -> None:
        """Fill the cache from external predictors, over every slot pair.

        ``total_fn(seq_a, seq_b) -> (dH, dS)`` supplies the total (thal_any)
        interaction; ``three_prime_fn(seq_a, seq_b) -> (dH, dS)`` supplies the
        3'-anchored (thal_end1) interaction with **seq_a's 3' end anchored**.
        Either may be omitted to leave that cache at its thal values. dH is
        cal/mol, dS cal/mol/K.

        Single-temperature predictors: if your tool only gives a ΔG at the
        anneal temperature ``T`` you plan to run, return ``(dG, 0.0)`` — the
        engine then uses ``K = exp(-dG/(R*T))`` (ΔG held constant in ``T``); run
        the simulation at that ``T``. For temperature-dependent K, supply real
        dH/dS (e.g. from a van't Hoff fit across two temperatures).
        """
        n = self._engine.num_primers()
        seqs = [self._engine.primer_seq(i) for i in range(n)]

        def slot_seq(s: int) -> str:
            base = seqs[s // 2]
            return base if s % 2 == 0 else _reverse_complement(base)

        M = self._engine.num_slots()
        for a in range(M):
            sa = slot_seq(a)
            for b in range(M):
                sb = slot_seq(b)
                if three_prime_fn is not None:
                    dh, ds = three_prime_fn(sa, sb)
                    self._engine.set_cache_3p(a, b, float(dh), float(ds))
                if total_fn is not None and b >= a:   # symmetric: canonical half
                    dh, ds = total_fn(sa, sb)
                    self._engine.set_cache_total(a, b, float(dh), float(ds))

    def set_temperature(self, temp: Union[float, Sequence[float]]) -> None:
        """Set the anneal temperature (deg C).

        A scalar is a constant-temperature run; a sequence is a per-cycle
        profile (touchdown PCR) whose length must equal ``cycles`` at
        simulate time.
        """
        if _is_scalar(temp):
            self._temperature = float(temp)
        else:
            self._temperature = [float(t) for t in temp]

    # ---- simulation ----------------------------------------------------

    def simulate_address(self, addr: int, cycles: int) -> AddressResult:
        """Simulate a single address by index; see :class:`AddressResult`."""
        self._require_ready()
        if not (0 <= addr < len(self._addresses)):
            raise IndexError(f"address index {addr} out of range [0, {len(self._addresses)})")
        profile = self._build_profile(cycles)
        conc = self._build_address_conc()
        ratio, concs = self._engine.simulate_address(
            self._addresses, int(addr), profile, conc,
            self._primer_f, self._primer_r)
        return AddressResult(ratio, list(concs))

    def simulate_all(self, cycles: int,
                     threads: Optional[int] = None) -> BatchResult:
        """Simulate every address; see :class:`BatchResult`.

        ``threads`` defaults to the constructor's ``num_cpu``.
        """
        self._require_ready()
        profile = self._build_profile(cycles)
        conc = self._build_address_conc()
        nthreads = self._num_cpu if threads is None else int(threads)
        if nthreads < 1:
            raise ValueError("threads must be >= 1")
        ratios, mat = self._engine.simulate_all(
            self._addresses, profile, conc,
            self._primer_f, self._primer_r, nthreads)
        return BatchResult(list(ratios), [list(row) for row in mat])

    def predict_ratio(self, cycles: int, threads: Optional[int] = None,
                      rows: Optional[Sequence[int]] = None) -> PredictResult:
        """Predict :meth:`simulate_all` ratios without simulating off-targets.

        For each address ``a`` the target is simulated alone (giving its
        final concentration and the per-cycle free-primer trace, so plateau,
        touchdown profiles, P_extend models and unequal primers carry over).
        Every other address is then propagated through the simulator's own
        strand-update rules collapsed to a 10-state linear recursion: two
        original strands, four strands with one primer-derived end, and four
        fully converted strands that copy exactly like the target.

        The only approximation is that off-target DNA does not perturb the
        free primer pool, which holds while off-target product is a tiny
        fraction of the target. Cost is O(N * cycles) per address instead of
        a full N-address simulation, and ``rows`` restricts which addresses'
        runs are computed (default: all).

        Returns a :class:`PredictResult`; its ``weights`` matrix lets you
        score any subset of the configured addresses without recomputing.
        """
        self._require_ready()
        profile = self._build_profile(cycles)
        conc = self._build_address_conc()
        nthreads = self._num_cpu if threads is None else int(threads)
        if nthreads < 1:
            raise ValueError("threads must be >= 1")
        n = len(self._addresses)
        if rows is None:
            row_list = list(range(n))
        else:
            row_list = [int(r) for r in rows]
            for r in row_list:
                if not (0 <= r < n):
                    raise IndexError(f"address index {r} out of range [0, {n})")
        if not row_list:
            raise ValueError("rows must not be empty")
        ratios, weights = self._engine.predict(
            self._addresses, profile, conc,
            self._primer_f, self._primer_r, nthreads, row_list)
        return PredictResult(row_list, list(ratios), weights)

    # ---- helpers -------------------------------------------------------

    def _check_index(self, idx: int) -> None:
        n = self._engine.num_primers()
        if not (0 <= idx < n):
            raise IndexError(f"primer index {idx} out of range [0, {n})")

    def _require_ready(self) -> None:
        if not self._addresses:
            raise RuntimeError("no addresses set; call add_address / set_addresses first")
        if self._address_conc is None:
            raise RuntimeError("address concentration not set; call set_address_conc")
        if self._primer_f is None or self._primer_r is None:
            raise RuntimeError("primer concentration not set; call set_primer_conc")
        if self._temperature is None:
            raise RuntimeError("temperature not set; call set_temperature")

    def _build_profile(self, cycles: int) -> List[float]:
        cycles = int(cycles)
        if cycles < 1:
            raise ValueError("cycles must be >= 1")
        temp = self._temperature
        if _is_scalar(temp):
            return [float(temp)] * cycles
        if len(temp) != cycles:
            raise ValueError(
                f"temperature profile has {len(temp)} entries but cycles={cycles}; "
                "a per-cycle profile must match the cycle count")
        return list(temp)

    def _build_address_conc(self) -> List[float]:
        n = len(self._addresses)
        conc = self._address_conc
        if _is_scalar(conc):
            return [float(conc)] * n
        if len(conc) != n:
            raise ValueError(
                f"address_conc has {len(conc)} entries but there are {n} addresses")
        return list(conc)


def _is_scalar(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool)


_COMP = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}


def _reverse_complement(s: str) -> str:
    return "".join(_COMP[c] for c in reversed(s))
