"""Sequence validity rules and sequence-level moves (primergen's rules)."""
from __future__ import annotations

import itertools
import random
from dataclasses import dataclass
from typing import List, Optional

BASES = "ACGT"


@dataclass(frozen=True)
class SeqRules:
    """Validity rules for a designed primer (defaults match ../primergen)."""
    length: int = 20
    gc_min: int = 8
    gc_max: int = 12
    max_homopolymer: int = 3

    def is_valid(self, s: str) -> bool:
        if len(s) != self.length:
            return False
        gc = s.count("G") + s.count("C")
        if gc < self.gc_min or gc > self.gc_max:
            return False
        run = 1
        for a, b in zip(s, s[1:]):
            run = run + 1 if a == b else 1
            if run > self.max_homopolymer:
                return False
        return True


def random_valid(rng: random.Random, rules: SeqRules) -> str:
    while True:
        s = "".join(rng.choice(BASES) for _ in range(rules.length))
        if rules.is_valid(s):
            return s


# Probability of making 1, 2 or 3 substitutions in a random sequence move.
SUBST_WEIGHTS = (0.6, 0.3, 0.1)


def random_depth(rng: random.Random) -> int:
    return rng.choices((1, 2, 3), weights=SUBST_WEIGHTS)[0]


def mutate(seq: str, rng: random.Random, rules: SeqRules, n: int,
           tries: int = 200) -> Optional[str]:
    """A random valid sequence at Hamming distance exactly n from seq."""
    for _ in range(tries):
        s = list(seq)
        for pos in rng.sample(range(len(s)), n):
            s[pos] = rng.choice([b for b in BASES if b != s[pos]])
        t = "".join(s)
        if rules.is_valid(t):
            return t
    return None


def hamming_neighbors(seq: str, d: int, rules: SeqRules) -> List[str]:
    """Every valid sequence at Hamming distance exactly d (primergen's
    gen_adjacent / gen_2hd / gen_3hd)."""
    out = []
    for positions in itertools.combinations(range(len(seq)), d):
        alts = [[b for b in BASES if b != seq[p]] for p in positions]
        for choice in itertools.product(*alts):
            s = list(seq)
            for p, b in zip(positions, choice):
                s[p] = b
            t = "".join(s)
            if rules.is_valid(t):
                out.append(t)
    return out


def neighbors_at(seq: str, d: int, rules: SeqRules, rng: random.Random,
                 cap: Optional[int]) -> List[str]:
    """All valid distance-d neighbours, or `cap` distinct random ones when
    the full set is larger than cap (exhaustive d >= 2 is infeasible)."""
    if d == 1 or cap is None:
        full = hamming_neighbors(seq, d, rules)
        if cap is None or len(full) <= cap:
            return full
        return rng.sample(full, cap)
    seen = set()
    for _ in range(cap * 20):
        t = mutate(seq, rng, rules, d)
        if t is not None:
            seen.add(t)
            if len(seen) >= cap:
                break
    return list(seen)
