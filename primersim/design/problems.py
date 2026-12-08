"""Search problems for the three arms, over the incremental C++ Design state.

Arm A   PrimerProblem   units = primers,   quality = primergen score (kcal/mol)
Arm A'  PairProblem     units = addresses, quality = log10 ratio; pointer moves only
Arm B   PairProblem     units = addresses, quality = log10 ratio; pointer + sequence moves

Moves are tuples:
  ("seq",   p, new_seq)             replace primer p's sequence
  ("point", k, end, prim)           address k's end (0 = F, 1 = R) -> primer prim
  ("swap",  k1, end1, k2, end2)     exchange two address ends (k1 == k2 reverses k1)
apply() returns False (and changes nothing) for a move that would be invalid.
"""
from __future__ import annotations

import math
import random
from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

import numpy as np

from .. import _core
from .seqs import SeqRules, mutate, neighbors_at, random_depth

Address = Tuple[int, int]


@dataclass
class Conditions:
    """Reaction conditions used for design and for the primary evaluation."""
    mv: float = 50.0          # mM K+
    dv: float = 1.5           # mM Mg2+
    dntp: float = 0.8         # mM total dNTP (0.2 mM each)
    ta: float = 63.0          # anneal temperature, deg C
    cycles: int = 30
    address_conc: float = 6e-17
    primer_conc: float = 250e-9

    def profile(self) -> List[float]:
        return [self.ta] * self.cycles


# ---------------------------------------------------------------- address rules

def unique_addresses(n: int) -> List[Address]:
    """A-unique: address k = (primer 2k, primer 2k+1)."""
    return [(2 * k, 2 * k + 1) for k in range(n)]


def shared_primer_count(n: int) -> int:
    """Fewest primers whose unordered pairs give at least n addresses."""
    p = 2
    while p * (p - 1) // 2 < n:
        p += 1
    return p


def shared_addresses(n: int) -> List[Address]:
    """A-shared: the first n unordered primer pairs, ordered so the number
    of primers used grows as slowly as possible: (0,1),(0,2),(1,2),(0,3)..."""
    out = []
    j = 1
    while len(out) < n:
        for i in range(j):
            out.append((i, j))
            if len(out) == n:
                break
        j += 1
    return out


# ---------------------------------------------------------------- base

class Problem:
    rules: SeqRules
    design: "_core.Design"

    def q(self) -> np.ndarray:
        raise NotImplementedError

    def n_units(self) -> int:
        raise NotImplementedError

    def commit(self) -> None:
        self.design.commit()

    def rollback(self) -> None:
        self.design.rollback()

    def sequences(self) -> List[str]:
        return [self.design.sequence(p) for p in range(self.design.num_primers())]

    # Thal-cache file: save_thal_cache writes the caches of the current
    # committed state; thal_cache_info() says how the constructor filled
    # them: (loaded from the file, primers recomputed while loading).
    def save_thal_cache(self, path: str) -> None:
        self.design.save_thal_cache(str(path))

    def thal_cache_info(self) -> Tuple[bool, int]:
        return bool(self.design.cache_loaded()), int(self.design.cache_repaired())

    # Parallel candidate evaluation (sequence moves only). evaluate_seq_batch
    # returns, per move, the q() the move would produce, or None where
    # apply() would refuse it; nothing is applied. apply_batch(j) then
    # applies move j of that batch (same state change and undo record as
    # apply(), without repeating its thal calls).
    def _seq_move_ok(self, move) -> bool:
        raise NotImplementedError

    def evaluate_seq_batch(self, moves) -> List[Optional[np.ndarray]]:
        ok = [self._seq_move_ok(mv) for mv in moves]
        cands = [(mv[1], mv[2]) for mv, o in zip(moves, ok) if o]
        qs = list(self.design.evaluate_candidates(cands)) if cands else []
        self._batch_index, out, c = {}, [], 0
        for j, o in enumerate(ok):
            if o:
                self._batch_index[j] = c
                out.append(qs[c])
                c += 1
            else:
                out.append(None)
        return out

    def apply_batch(self, j: int) -> None:
        self.design.apply_candidate(self._batch_index[j])


class PrimerProblem(Problem):
    """Arm A: design P primer sequences against primergen's per-primer score."""

    def __init__(self, seqs: Sequence[str], cond: Conditions, rules: SeqRules,
                 score_kind: int = 0, threads: int = 1, thal_cache: Optional[str] = None):
        self.rules, self.cond = rules, cond
        self.design = _core.Design(list(seqs), cond.mv, cond.dv, cond.dntp,
                                   cond.profile(), cond.address_conc,
                                   cond.primer_conc, cond.primer_conc,
                                   threads, score_kind, *([thal_cache] if thal_cache else []))

    def q(self) -> np.ndarray:
        return np.asarray(self.design.primer_scores())

    def n_units(self) -> int:
        return self.design.num_primers()

    def _seq_move_ok(self, move) -> bool:
        kind, p, seq = move
        return not (kind != "seq" or seq is None or seq == self.design.sequence(p)
                    or not self.rules.is_valid(seq))

    def apply(self, move) -> bool:
        if not self._seq_move_ok(move):
            return False
        self.design.set_sequence(move[1], move[2])
        return True

    def random_move(self, rng: random.Random):
        p = rng.randrange(self.n_units())
        return ("seq", p, mutate(self.design.sequence(p), rng, self.rules, random_depth(rng)))

    def unit_moves(self, u: int, rng: random.Random, depth: Optional[int] = None,
                   m: Optional[int] = None, cap: Optional[int] = None):
        seq = self.design.sequence(u)
        if depth is not None:
            return [("seq", u, s) for s in neighbors_at(seq, depth, self.rules, rng, cap)]
        return [("seq", u, mutate(seq, rng, self.rules, random_depth(rng))) for _ in range(m)]

    def snapshot(self) -> dict:
        return {"sequences": self.sequences()}


class PairProblem(Problem):
    """Arms A' and B: an address list over a primer pool, scored by
    predict_ratio. allow_seq=False freezes the sequences (arm A');
    allow_pointer=False freezes the pairing (arm B: sequence moves only)."""

    def __init__(self, seqs: Sequence[str], addresses: Sequence[Address],
                 cond: Conditions, rules: SeqRules, allow_seq: bool,
                 p_seq: float = 0.5, threads: int = 1, allow_pointer: bool = True,
                 max_pointer_moves: Optional[int] = None, thal_cache: Optional[str] = None):
        if not (allow_seq or allow_pointer):
            raise ValueError("PairProblem needs sequence moves, pointer moves, or both")
        self.rules, self.cond = rules, cond
        self.allow_seq, self.p_seq = allow_seq, p_seq
        self.allow_pointer = allow_pointer
        # Cap on re-point/swap candidates per unit_moves call (random sample);
        # None = all of them (about 8N, evaluated one at a time).
        self.max_pointer_moves = max_pointer_moves
        self.design = _core.Design(list(seqs), cond.mv, cond.dv, cond.dntp,
                                   cond.profile(), cond.address_conc,
                                   cond.primer_conc, cond.primer_conc, threads, -1,
                                   *([thal_cache] if thal_cache else []))
        for f, r in addresses:
            if f == r:
                raise ValueError("an address may not use the same primer as F and R")
        self.design.set_addresses([(f, r, False, False) for f, r in addresses])

    def q(self) -> np.ndarray:
        return np.asarray(self.design.address_log10_ratios())

    def n_units(self) -> int:
        return self.design.num_addresses()

    def addresses(self) -> List[Address]:
        return [self.design.address(k)[:2] for k in range(self.n_units())]

    def _ok(self, f: int, r: int) -> bool:
        return f != r and self.design.sequence(f) != self.design.sequence(r)

    def _seq_move_ok(self, move) -> bool:
        if move[0] != "seq":
            return False
        _, p, seq = move
        if not self.allow_seq or seq is None or seq == self.design.sequence(p) \
                or not self.rules.is_valid(seq):
            return False
        return not self.design.seq_conflicts(p, seq)   # F and R must stay distinct

    def apply(self, move) -> bool:
        kind = move[0]
        if kind == "seq":
            if not self._seq_move_ok(move):
                return False
            self.design.set_sequence(move[1], move[2])
            return True
        if kind in ("point", "swap") and not self.allow_pointer:
            return False
        if kind == "point":
            _, k, end, prim = move
            f, r = self.design.address(k)[:2]
            nf, nr = (prim, r) if end == 0 else (f, prim)
            if (nf, nr) == (f, r) or not self._ok(nf, nr):
                return False
            self.design.set_address(k, (nf, nr, False, False))
            return True
        if kind == "swap":
            _, k1, e1, k2, e2 = move
            a1 = list(self.design.address(k1)[:2])
            if k1 == k2:
                if e1 == e2:
                    return False
                self.design.set_address(k1, (a1[1], a1[0], False, False))
                return True
            a2 = list(self.design.address(k2)[:2])
            a1[e1], a2[e2] = a2[e2], a1[e1]
            if not (self._ok(*a1) and self._ok(*a2)):
                return False
            if tuple(a1) == self.design.address(k1)[:2]:
                return False
            self.design.set_address(k1, (a1[0], a1[1], False, False))
            self.design.set_address(k2, (a2[0], a2[1], False, False))
            return True
        return False

    def _random_pointer_move(self, rng: random.Random, k: Optional[int] = None):
        N, P = self.n_units(), self.design.num_primers()
        if k is None:
            k = rng.randrange(N)
        if rng.random() < 0.5:
            return ("point", k, rng.randrange(2), rng.randrange(P))
        return ("swap", k, rng.randrange(2), rng.randrange(N), rng.randrange(2))

    def random_move(self, rng: random.Random):
        if self.allow_seq and (not self.allow_pointer or rng.random() < self.p_seq):
            k = rng.randrange(self.n_units())
            p = self.design.address(k)[rng.randrange(2)]
            return ("seq", p, mutate(self.design.sequence(p), rng, self.rules, random_depth(rng)))
        return self._random_pointer_move(rng)

    def unit_moves(self, u: int, rng: random.Random, depth: Optional[int] = None,
                   m: Optional[int] = None, cap: Optional[int] = None):
        """Moves that change address u. Pointer moves are cheap, so all of
        them are always included: every re-point of either end and every
        swap with another address end. Sequence moves (arm B only) are the
        distance-`depth` neighbours of its two primers (descent) or m random
        mutations (SLS)."""
        N, P = self.n_units(), self.design.num_primers()
        f, r = self.design.address(u)[:2]
        moves = []
        if self.allow_pointer:
            moves += [("point", u, e, p) for e in (0, 1) for p in range(P)]
            moves += [("swap", u, e1, k, e2) for e1 in (0, 1) for k in range(N) for e2 in (0, 1)]
            if self.max_pointer_moves is not None and len(moves) > self.max_pointer_moves:
                moves = rng.sample(moves, self.max_pointer_moves)
        if self.allow_seq:
            if depth is not None:
                for p in (f, r):
                    moves += [("seq", p, s) for s in
                              neighbors_at(self.design.sequence(p), depth, self.rules, rng, cap)]
            else:
                for _ in range(m):
                    p = (f, r)[rng.randrange(2)]
                    moves.append(("seq", p, mutate(self.design.sequence(p), rng,
                                                   self.rules, random_depth(rng))))
        return moves

    def snapshot(self) -> dict:
        return {"sequences": self.sequences(), "addresses": [list(a) for a in self.addresses()]}
