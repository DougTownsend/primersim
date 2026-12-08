"""Search algorithms shared by every arm.

All of them maximize the same per-arm soft minimum of unit quality,

    F = -tau * ln sum_u exp(-q_u / tau)

and differ only in how they move (see phase_three_plan.md):

  descent  primergen's loop: units in turn, full 1-substitution neighbourhood
           (2-/3-substitution depths sampled), best improving move, depth
           widened after a pass with no improvement. accept="unit" reproduces
           primergen's own-score acceptance (historical reference).
  sa       random moves, Metropolis acceptance, time-based geometric cooling,
           T0 calibrated from the starting state.
  sls      Tulpan-style: pick the weakest unit (or a random one with prob. w),
           sample candidate changes, apply the best (or a random one with
           prob. noise) unconditionally.

Every run is bounded by a wall-clock budget and keeps the best state seen.
Optional tracking (the `track` argument of every algorithm, passed to
Tracker): a progress line on stdout every `progress_every_s`, a checkpoint
of the best state written on improvement (at most once per
`checkpoint_min_interval_s`, atomically), and a plateau stop for anytime
searches: stop once best F gained less than `eps` over the last `frac` of
the elapsed time (not before `min_s`).

Checkpoints and resume: the checkpoint is also rewritten at least every
`checkpoint_max_interval_s` without an improvement (a heartbeat), so a killed
search loses at most that much elapsed time. It holds the best state, the
counters, the full best-F improvement history (which the plateau rule needs)
and the number of trace entries; the trace itself is appended to
`<checkpoint>.trace.jsonl`. `Tracker(..., resume=load_checkpoint(path))`
continues a search: the problem must already hold the checkpoint's best
state; elapsed time, counters, history and trace carry over. Search time
after the last checkpoint is not counted; each resume is recorded in the
`resumes` list with its elapsed time `t` and `lost_s`, the wall time from
the last checkpoint to the resume (so it includes the downtime and restart). The search restarts from the best state, not from the
state the walk had wandered to.
"""
from __future__ import annotations

import bisect
import json
import math
import os
import random
import time
from typing import Callable, Dict, List, Optional

import numpy as np


# ------------------------------------------------------------ stop signals
# Slurm sends SIGTERM on preemption, scancel and the time limit (then SIGKILL
# after KillWait, 30 s; 5 min grace for scavenger preemption), and SIGUSR1
# when asked with --signal=B:USR1@<s>. A driver that calls
# install_stop_signals() gets a clean stop: the next Tracker.out_of_time()
# writes an unfinished checkpoint and raises SearchInterrupted, so a requeue
# or the next segment resumes with nothing lost. Not installed by default.

class SearchInterrupted(Exception):
    """A stop signal arrived; the (unfinished) checkpoint has been written."""


_STOP = {"signal": None}


def install_stop_signals(names=("SIGTERM", "SIGUSR1")) -> None:
    import signal

    def handler(signum, frame):
        _STOP["signal"] = signal.Signals(signum).name

    for n in names:
        signal.signal(getattr(signal, n), handler)


def stop_requested() -> Optional[str]:
    return _STOP["signal"]


def clear_stop_signal() -> None:
    _STOP["signal"] = None


def load_checkpoint(path: str) -> Dict:
    """Read a checkpoint and the trace entries it covers (key "trace")."""
    with open(path) as fh:
        ck = json.load(fh)
    trace = []
    tpath = path + ".trace.jsonl"
    n = ck.get("trace_len", 0)
    if n and os.path.exists(tpath):
        with open(tpath) as fh:
            for line in fh:
                if len(trace) >= n:
                    break
                trace.append(json.loads(line))
    ck["trace"] = trace
    return ck


def softmin(q: np.ndarray, tau: float) -> float:
    m = float(np.min(q))
    if not math.isfinite(m):
        return m
    return m - tau * math.log(float(np.sum(np.exp(-(q - m) / tau))))


class Tracker:
    """Budget, best-so-far state and a sparse trace."""

    def __init__(self, problem, tau: float, budget_s: float, trace_every_s: float,
                 label: str = "", progress_every_s: Optional[float] = None,
                 checkpoint_path: Optional[str] = None,
                 checkpoint_min_interval_s: float = 10.0,
                 plateau: Optional[Dict] = None,
                 checkpoint_max_interval_s: float = 300.0,
                 resume: Optional[Dict] = None,
                 thal_cache_path: Optional[str] = None,
                 thal_cache_interval_s: float = 3600.0):
        self.problem, self.tau, self.budget = problem, tau, budget_s
        # Thal-cache file (kept apart from the checkpoint: it is GBs and never
        # leaves the cluster). The caller has made it match the starting
        # state; it is rewritten with a checkpoint when the sequences have
        # changed since the last write, at most every thal_cache_interval_s
        # (and with the final checkpoint), so a resume recomputes few primers.
        self.thal_cache_path = thal_cache_path
        self.thal_cache_interval = thal_cache_interval_s
        self.cache_seqs = problem.sequences() if thal_cache_path else None
        self.cache_saved_t = 0.0
        self.label = label
        self.progress_every = progress_every_s
        self.checkpoint_path = checkpoint_path
        self.checkpoint_min_interval = checkpoint_min_interval_s
        self.checkpoint_max_interval = checkpoint_max_interval_s
        self.trace_path = checkpoint_path + ".trace.jsonl" if checkpoint_path else None
        self.plateau = plateau          # {"frac": 0.25, "eps": 0.01, "min_s": ...} or None
        self.stop_reason = "budget"
        self.stopped = False
        self.t0 = time.perf_counter()
        self.trace_every = trace_every_s
        self.next_trace = 0.0
        self.evals = 0
        self.accepted = 0
        self.trace: List[Dict] = []
        q = problem.q()
        self.best_F = softmin(q, tau)
        self.best_qmin = float(np.min(q))
        self.best_snapshot = problem.snapshot()
        self.initial = {"F": self.best_F, "qmin": self.best_qmin}
        self.cur_F, self.cur_qmin = self.best_F, self.best_qmin
        self.hist_t, self.hist_F = [0.0], [self.best_F]   # every best-F improvement
        self.last_impr_t = 0.0
        self.next_progress = 0.0 if progress_every_s else math.inf
        self.ckpt_dirty, self.last_ckpt_t = checkpoint_path is not None, -math.inf
        self.next_plateau_check = 0.0
        self.resumes: List[Dict] = []
        self.trace_written = 0
        if resume is not None:
            self._restore(resume, q)
        elif self.trace_path:
            open(self.trace_path, "w").close()
        self.log(self.best_F, q, force=True)
        self._tick(self.elapsed())

    def _restore(self, ck: Dict, q: np.ndarray) -> None:
        if abs(ck.get("tau", self.tau) - self.tau) > 1e-12:
            raise ValueError(f"checkpoint tau {ck['tau']} != job tau {self.tau}")
        F_ck = ck["best_F"]
        if abs(self.best_F - F_ck) > 1e-6 * max(1.0, abs(F_ck)):
            print(f"warning: rebuilt best state scores F {self.best_F:.6f}, checkpoint says "
                  f"{F_ck:.6f}", flush=True)
        self.trace = list(ck.get("trace", []))
        # Trace times are rounded to 1 ms: never restart the clock behind the last one.
        t = max(float(ck["t"]), self.trace[-1]["t"] if self.trace else 0.0)
        self.t0 = time.perf_counter() - t
        self.evals, self.accepted = int(ck["evals"]), int(ck["accepted"])
        self.initial = ck["initial"]
        self.last_impr_t = float(ck["last_improvement_t"])
        if "hist_t" in ck:
            self.hist_t, self.hist_F = list(ck["hist_t"]), list(ck["hist_F"])
        else:   # checkpoint written before histories were saved: two-point approximation
            print("warning: checkpoint has no improvement history; plateau rule uses "
                  "(0, initial F) and (last improvement, best F)", flush=True)
            self.hist_t = [0.0, self.last_impr_t]
            self.hist_F = [self.initial["F"], F_ck]
        self.next_trace = (self.trace[-1]["t"] + self.trace_every) if self.trace else t
        lost = time.time() - ck["wall_time"] if "wall_time" in ck else None
        self.resumes = list(ck.get("resumes", [])) + [{"t": round(t, 3), "lost_s": lost}]
        if self.trace_path:   # drop entries the checkpoint does not cover
            with open(self.trace_path, "w") as fh:
                for e in self.trace:
                    fh.write(json.dumps(e) + "\n")
            self.trace_written = len(self.trace)
        self.next_progress = t if self.progress_every else math.inf
        self.next_plateau_check = t
        print(f"resumed {self.label} at {self._hms(t)} elapsed: evals {self.evals}, best_F "
              f"{self.best_F:.4f}, {len(self.hist_t) - 1} improvements"
              + (f", {lost / 60:.1f} min since the checkpoint not counted" if lost is not None else ""),
              flush=True)

    def elapsed(self) -> float:
        return time.perf_counter() - self.t0

    def out_of_time(self) -> bool:
        # Sticky: algorithms call this both inside their candidate loops and in
        # their main loop, and the plateau rule is only evaluated once a second,
        # so a stop seen in an inner loop must still stop the main loop.
        if self.stopped:
            return True
        if _STOP["signal"] is not None:
            # Save everything (the best state is what a resume restarts from)
            # and leave without a final checkpoint or a result.
            t = self.elapsed()
            if self.checkpoint_path is not None:
                self.write_checkpoint(t)
            self.progress(t, tag=f" INTERRUPTED ({_STOP['signal']}; checkpoint saved)")
            raise SearchInterrupted(_STOP["signal"])
        t = self.elapsed()
        if t >= self.budget:
            self.stopped = True
            return True
        if self._tick(t):
            self.stop_reason = "plateau"
            self.stopped = True
            return True
        return False

    def _best_at(self, t: float) -> float:
        return self.hist_F[bisect.bisect_right(self.hist_t, t) - 1]

    def _tick(self, t: float) -> bool:
        """Periodic work; returns True if the plateau rule says stop."""
        if t >= self.next_progress:
            self.progress(t)
            self.next_progress = t + self.progress_every
        if self.checkpoint_path is not None and (
                (self.ckpt_dirty and t - self.last_ckpt_t >= self.checkpoint_min_interval)
                or t - self.last_ckpt_t >= self.checkpoint_max_interval):
            self.write_checkpoint(t)
        if self.plateau and t >= self.next_plateau_check:
            self.next_plateau_check = t + 1.0
            if t >= max(self.plateau.get("min_s", 0.0), 1.0):
                gain = self.best_F - self._best_at(t * (1.0 - self.plateau.get("frac", 0.25)))
                if gain < self.plateau.get("eps", 0.01):
                    return True
        return False

    @staticmethod
    def _hms(t: float) -> str:
        t = int(t)
        return f"{t // 3600:02d}:{t % 3600 // 60:02d}:{t % 60:02d}"

    def progress(self, t: float, tag: str = "") -> None:
        rate = self.evals / t if t > 0 else 0.0
        print(f"[{self._hms(t)}] {self.label}{tag} evals {self.evals} ({rate:.1f}/s) "
              f"accepted {self.accepted}  F {self.cur_F:.4f}  best_F {self.best_F:.4f}  "
              f"best_qmin {self.best_qmin:.4f}  last improvement {self._hms(t - self.last_impr_t)} ago",
              flush=True)

    def write_checkpoint(self, t: float, final: bool = False) -> None:
        if self.checkpoint_path is None:
            return
        if self.trace_written < len(self.trace):
            with open(self.trace_path, "a") as fh:
                for e in self.trace[self.trace_written:]:
                    fh.write(json.dumps(e) + "\n")
            self.trace_written = len(self.trace)
        data = {"label": self.label, "t": t, "final": final,
                "stop_reason": self.stop_reason if final else None,
                "wall_time": time.time(), "tau": self.tau,
                "evals": self.evals, "accepted": self.accepted,
                "best_F": self.best_F, "best_qmin": self.best_qmin,
                "initial": self.initial, "n_improvements": len(self.hist_t) - 1,
                "last_improvement_t": self.last_impr_t,
                "hist_t": self.hist_t, "hist_F": self.hist_F,
                "trace_len": self.trace_written, "resumes": self.resumes,
                "best": self.best_snapshot}
        tmp = f"{self.checkpoint_path}.tmp"
        with open(tmp, "w") as fh:
            json.dump(data, fh)
        os.replace(tmp, self.checkpoint_path)
        self.ckpt_dirty, self.last_ckpt_t = False, t
        self.save_thal_cache(t, force=final)

    def save_thal_cache(self, t: float, force: bool = False) -> None:
        if self.thal_cache_path is None:
            return
        if not force and t - self.cache_saved_t < self.thal_cache_interval:
            return
        if self.problem.design.pending():   # mid-move: wait for a committed state
            return
        seqs = self.problem.sequences()
        if seqs == self.cache_seqs:
            return
        t0 = time.time()
        try:
            self.problem.save_thal_cache(self.thal_cache_path)
        except RuntimeError as e:   # e.g. uncommitted move: try at the next checkpoint
            print(f"warning: thal cache not saved: {e}", flush=True)
            return
        self.cache_seqs, self.cache_saved_t = seqs, t
        print(f"{self.label}: thal cache saved ({time.time() - t0:.0f}s)", flush=True)

    def log(self, F: float, q: np.ndarray, force: bool = False) -> None:
        t = self.elapsed()
        if force or t >= self.next_trace:
            self.trace.append({"t": round(t, 3), "F": F, "qmin": float(np.min(q)),
                               "best_F": self.best_F, "evals": self.evals})
            self.next_trace = t + self.trace_every

    def update(self, F: float, q: np.ndarray) -> None:
        self.cur_F, self.cur_qmin = F, float(np.min(q))
        if F > self.best_F:
            self.best_F, self.best_qmin = F, float(np.min(q))
            self.best_snapshot = self.problem.snapshot()
            t = self.elapsed()
            self.hist_t.append(t)
            self.hist_F.append(F)
            self.last_impr_t = t
            self.ckpt_dirty = self.checkpoint_path is not None
            self.log(F, q, force=True)
        else:
            self.log(F, q)

    def result(self, **extra) -> Dict:
        t = self.elapsed()
        if self.progress_every:
            self.progress(t, tag=f" DONE ({self.stop_reason})")
        self.write_checkpoint(t, final=True)
        return {"best_F": self.best_F, "best_qmin": self.best_qmin,
                "initial": self.initial, "evals": self.evals,
                "accepted": self.accepted, "elapsed_s": t,
                "stop_reason": self.stop_reason,
                "last_improvement_s": self.last_impr_t,
                "trace": self.trace, "best": self.best_snapshot,
                "resumes": self.resumes, **extra}


def result_from_checkpoint(ck: Dict) -> Dict:
    """The result dict of a search whose final checkpoint exists (for a job
    killed after the search ended, e.g. during evaluation)."""
    return {"best_F": ck["best_F"], "best_qmin": ck["best_qmin"], "initial": ck["initial"],
            "evals": ck["evals"], "accepted": ck["accepted"], "elapsed_s": ck["t"],
            "stop_reason": ck.get("stop_reason") or "unknown",
            "last_improvement_s": ck["last_improvement_t"], "trace": ck.get("trace", []),
            "best": ck["best"], "resumes": ck.get("resumes", []), "from_checkpoint": True}


def _evaluate(problem, move, tau):
    """Apply a move and return (F, q), or None if the move is invalid.
    The caller must commit or roll back."""
    if not problem.apply(move):
        return None
    q = problem.q()
    return softmin(q, tau), q


# ---------------------------------------------------------------- descent

def run_descent(problem, tau: float, budget_s: float, rng: random.Random,
                accept: str = "global", max_depth: int = 3, cap: int = 100,
                trace_every_s: float = 5.0, track: Optional[Dict] = None) -> Dict:
    tr = Tracker(problem, tau, budget_s, trace_every_s, **(track or {}))
    q = problem.q()
    F = softmin(q, tau)
    max_d = 1
    converged = False
    while not tr.out_of_time():
        improved_pass = False
        for u in range(problem.n_units()):
            if tr.out_of_time():
                break
            cur = F if accept == "global" else float(q[u])
            best_val, best_move = cur, None
            for d in range(1, max_d + 1):
                for mv in problem.unit_moves(u, rng, depth=d, cap=None if d == 1 else cap):
                    if tr.out_of_time():
                        break
                    res = _evaluate(problem, mv, tau)
                    if res is None:
                        continue
                    tr.evals += 1
                    val = res[0] if accept == "global" else float(res[1][u])
                    problem.rollback()
                    if val > best_val:
                        best_val, best_move = val, mv
                if best_move is not None or tr.out_of_time():
                    break
            if best_move is not None:
                res = _evaluate(problem, best_move, tau)
                problem.commit()
                F, q = res
                tr.accepted += 1
                improved_pass = True
                tr.update(F, q)
        if not improved_pass and not tr.out_of_time():
            if max_d >= max_depth:
                converged = True
                break
            max_d += 1
    tr.log(F, q, force=True)
    return tr.result(converged=converged, final_depth=max_d)


# ---------------------------------------------------------------- SA

def run_sa(problem, tau: float, budget_s: float, rng: random.Random,
           p0: float = 0.6, final_ratio: float = 1e-3, calib: int = 30,
           trace_every_s: float = 5.0, track: Optional[Dict] = None) -> Dict:
    # SA's cooling schedule is tied to its budget: a plateau stop would cut it short.
    track = {k: v for k, v in (track or {}).items() if k != "plateau"}
    q = problem.q()
    F = softmin(q, tau)
    # Calibrate T0 so a typical worsening move is accepted with prob p0.
    worse = []
    for _ in range(calib * 4):
        if len(worse) >= calib:
            break
        res = _evaluate(problem, problem.random_move(rng), tau)
        if res is None:
            continue
        problem.rollback()
        if res[0] < F:
            worse.append(F - res[0])
    mean_worse = float(np.mean(worse)) if worse else 1e-3
    T0 = -mean_worse / math.log(p0)
    Tf = T0 * final_ratio
    tr = Tracker(problem, tau, budget_s, trace_every_s, **track)
    while not tr.out_of_time():
        frac = min(tr.elapsed() / budget_s, 1.0)
        T = T0 * (Tf / T0) ** frac
        res = _evaluate(problem, problem.random_move(rng), tau)
        if res is None:
            continue
        tr.evals += 1
        Fn, qn = res
        dF = Fn - F
        if dF >= 0 or rng.random() < math.exp(dF / T):
            problem.commit()
            F, q = Fn, qn
            tr.accepted += 1
            tr.update(F, q)
        else:
            problem.rollback()
    tr.log(F, q, force=True)
    return tr.result(T0=T0, Tf=Tf, calib_mean_worse=mean_worse)


# ---------------------------------------------------------------- SLS

def run_sls(problem, tau: float, budget_s: float, rng: random.Random,
            w: float = 0.2, m: int = 8, noise: float = 0.05,
            trace_every_s: float = 5.0, track: Optional[Dict] = None,
            batch: bool = True, max_steps: Optional[int] = None) -> Dict:
    """Each step scores the candidate moves of one unit and takes the best
    (or, with probability `noise`, a random one). batch=True evaluates a
    step's candidates together when they are all sequence moves and the
    problem supports it (Problem.evaluate_seq_batch: all thal calls in one
    thread pool, candidates scored concurrently); the trajectory is
    identical to batch=False, which evaluates them one at a time.
    max_steps (tests): also stop after that many accepted moves."""
    tr = Tracker(problem, tau, budget_s, trace_every_s, **(track or {}))
    q = problem.q()
    F = softmin(q, tau)
    # Only if the loaded C++ module has it (new Python with an old build falls back).
    can_batch = batch and hasattr(problem, "evaluate_seq_batch") \
        and hasattr(getattr(problem, "design", None), "evaluate_candidates")
    while not tr.out_of_time() and (max_steps is None or tr.accepted < max_steps):
        u = rng.randrange(problem.n_units()) if rng.random() < w else int(np.argmin(q))
        moves = problem.unit_moves(u, rng, m=m)
        if can_batch and moves and all(mv[0] == "seq" for mv in moves):
            scored = []
            for j, (mv, qc) in enumerate(zip(moves, problem.evaluate_seq_batch(moves))):
                if qc is None:
                    continue
                tr.evals += 1
                scored.append((softmin(qc, tau), mv, j))
            if not scored:
                continue
            pick = rng.choice(scored) if rng.random() < noise else max(scored, key=lambda x: x[0])
            problem.apply_batch(pick[2])
            problem.commit()
            q = problem.q()
            F = softmin(q, tau)
            tr.accepted += 1
            tr.update(F, q)
            continue
        scored = []
        for mv in moves:
            if tr.out_of_time():
                break
            res = _evaluate(problem, mv, tau)
            if res is None:
                continue
            tr.evals += 1
            problem.rollback()
            scored.append((res[0], mv))
        if not scored:
            continue
        mv = rng.choice(scored)[1] if rng.random() < noise else max(scored, key=lambda x: x[0])[1]
        res = _evaluate(problem, mv, tau)
        problem.commit()
        F, q = res
        tr.accepted += 1
        tr.update(F, q)
    tr.log(F, q, force=True)
    return tr.result()


ALGORITHMS: Dict[str, Callable] = {"descent": run_descent, "sa": run_sa, "sls": run_sls}
