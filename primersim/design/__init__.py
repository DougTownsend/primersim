"""Primer-set design search (phase three; see phase_three_plan.md).

  seqs      sequence validity rules and sequence moves
  problems  arm A (PrimerProblem) and arms A'/B (PairProblem)
  search    descent, simulated annealing, stochastic local search
  run       one job end to end, including the simulate_all evaluation
"""
from .problems import (Conditions, PairProblem, PrimerProblem, shared_addresses,
                       shared_primer_count, unique_addresses)
from .run import evaluate, initial_sequences, run_job
from .search import ALGORITHMS, run_descent, run_sa, run_sls, softmin
from .seqs import SeqRules

__all__ = [
    "Conditions", "PairProblem", "PrimerProblem", "SeqRules", "ALGORITHMS",
    "evaluate", "initial_sequences", "run_job", "run_descent", "run_sa",
    "run_sls", "shared_addresses", "shared_primer_count", "softmin",
    "unique_addresses",
]
