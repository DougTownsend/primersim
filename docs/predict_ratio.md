# Closed-form ratio prediction (`predict_ratio`)

`Simulator.predict_ratio` returns the same per-address amplification ratios as
`Simulator.simulate_all`, without simulating every off-target species for every
cycle. It also returns a matrix of pairwise **weights**. A weight depends only
on two addresses, so the ratio of any subset of addresses is a sum over that
matrix. This makes it suitable as an additive distance for set optimization,
such as simulated annealing over primer pairs.

This document derives the method. For the API, see the README section
"Fast prediction".

## 1. What the simulator does to a strand

`sim_pcr` tracks every strand of every address by its two ends.
`fstrand[end5][end3]` and `rstrand[end5][end3]` hold concentrations, and each
end label says what sequence is there:

| label | meaning |
|---|---|
| 0 | the address's own (native) end |
| 1, 3 | the active F / R primer (only ever at a 5' end) |
| 2, 4 | F^rc / R^rc, the complement of an active primer (only ever at a 3' end) |

In each cycle `k`, `solve_eq` first finds the free primer concentrations
$c_F(k)$ and $c_R(k)$. Every strand is then extended independently. Primer
$X \in \{F, R\}$ extends a strand whose 3' end is site $s$ with probability

$$
e_{X,s}(k) \;=\; p_{X,s}\,\frac{K_{X,s}\,c_X(k)}{1 + K_{F,s}\,c_F(k) + K_{R,s}\,c_R(k)},
\qquad
K_{X,s} = \exp\!\left(-\frac{\Delta H_{X,s} + \delta - T_k\,\Delta S_{X,s}}{R\,T_k}\right)
$$

- $\Delta H$, $\Delta S$ are the 3'-anchored (`thal_end1`, `"3p"` cache) values
  for primer $X$ on site $s$.
- $\delta$ is `dh_3p_offset`.
- $p_{X,s}$ is the optional `p_extend` factor, which is 1 by default.
- This is exactly `calc_cx` / `calc_bound_concs` followed by the `p_extend`
  multiply in `update_strand_concs`.

The product's 5' end is the extending primer. Its 3' end is the complement of
the template's 5' end. The new strands are added only after the whole cycle has
been computed.

The 3' site $s$ is determined by the end label:

- **Native end (label 0):** the address's own site — F^rc of that address for an
  R-strand, R^rc for an F-strand — bound with that address's constants.
- **Primer-derived end (label 2 or 4):** the target's F^rc or R^rc site, bound
  with the target's constants, whatever the strand's orientation.

## 2. Why it is linear

Within a cycle, $c_F$ and $c_R$ are fixed before any strand is extended. So each
strand's extension probability does not depend on any other strand's
concentration. The only coupling between strands is through $c_F(k)$ and
$c_R(k)$, which `solve_eq` computes from the primer pool and all the DNA.

Off-target DNA is a vanishing fraction of the DNA, typically less than $10^{-6}$
of the target. So the free-primer trajectory is set by the target alone.
**Given that trajectory, the off-target dynamics are a linear, time-varying
recursion.** That is the single approximation `predict_ratio` makes (§7).

## 3. Step 1: simulate the target alone

For each address $a$ (each "run"), `predict_all` calls the real `sim_pcr` on a
one-address set containing only $a$. This gives:

- $T_{\text{final}}$, the target's final F+R concentration; and
- the free-primer trace $c_F(k)$, $c_R(k)$ after each cycle's `solve_eq`.

Everything that shapes the reaction carries over exactly, because it is the
same code: primer dimers and hairpins, primer depletion and plateau,
touchdown profiles, unequal primer concentrations, `p_extend` models and
`dh_3p_offset`.

From the trace, it also computes the target-site efficiencies $g_{X,P}(k)$:
primer $X$ extending a strand whose 3' end is $P^{rc}$, using the target's own
constants. These are the efficiencies of any fully converted strand (§4).

## 4. Step 2: the 10-state off-target recursion

Take an off-target address $i$ at initial concentration $O_i$ per strand. It
has two native primer sites: $f$ (F$_i^{rc}$, at the 3' end of its R-strand)
and $r$ (R$_i^{rc}$, at the 3' end of its F-strand). Write $a_{X,s}(k)$ for
$e_{X,s}(k)$ at those native sites; these are the **mispriming
probabilities**. The strands of $i$ fall into three groups:

| group | states | description |
|---|---|---|
| **O**, original | 2 | both ends native. Templates are never consumed, so each stays at $O_i$. |
| **H**, half-converted | 4: $H_{P,s}$ | 5' end is primer $P$; 3' end is still native site $s$. One mispriming event deep. |
| **C**, converted | 4: $C_{Q,P}$ | 5' end is primer $Q$; 3' end is $P^{rc}$. Both ends primer-derived. |

The transitions come straight from the rules in §1:

$$
\begin{aligned}
\Delta H_{P,r} &= a_{P,f}\,O_i &&\text{(original R-strand primed at } f\text{; copy ends in } r)\\
\Delta H_{P,f} &= a_{P,r}\,O_i &&\text{(original F-strand primed at } r\text{; copy ends in } f)\\
\Delta C_{Q,P} &\mathrel{+}= a_{Q,f}\,H_{P,f} + a_{Q,r}\,H_{P,r} &&\text{(second mispriming converts the strand)}\\
\Delta C_{X,Q} &\mathrel{+}= g_{X,P}\,C_{Q,P} &&\text{(converted strands copy exactly like target)}
\end{aligned}
$$

All increments are computed from start-of-cycle values and applied together,
as in `sim_pcr`. After the last cycle:

$$
\text{off}_i = 2\,O_i + \sum H + \sum C
$$

This is exact for the simulator's rules, given the target's free-primer trace.
It costs $O(\text{cycles})$ per pair, with only four exponentials per pair per
distinct temperature.

## 5. Weights, ratios and subsets

$$
W_{a,i} = \frac{\text{off}_i}{T_{\text{final}}(a)}\quad (W_{a,a}=0),
\qquad
\text{ratio}_a = \frac{1}{\sum_{i\neq a} W_{a,i}}
$$

$W_{a,i}$ depends only on addresses $a$ and $i$:

- $T_{\text{final}}(a)$ and the primer trace come from $a$ alone;
- $\text{off}_i$ depends only on $i$'s sites and $a$'s primers.

So the ratio of $a$ within **any** subset $S$ of the configured addresses is

$$
\text{ratio}_a(S) = \frac{1}{\sum_{i\in S,\,i\neq a} W_{a,i}}
$$

`PredictResult.subset_ratios(S)` computes this. Each weight includes the
concentrations $O_i$ and $O_a$, so score subsets with the same per-address
concentrations used to build $W$.

## 6. What the recursion means: the asymptotic closed form

The code runs the exact recursion. Its behaviour, and the question "can the
ratio be read off the ΔGs?", becomes clear in the simplest regime: constant
temperature, primers in excess, so every $a$ and $g$ is constant. Assume also
that converted strands copy with efficiency $e$, so they grow by
$\lambda = 1 + e$ per cycle, like the target.

Let $a_f = a_{F,f} + a_{R,f}$ and $a_r = a_{F,r} + a_{R,r}$ be the total
mispriming probabilities at $i$'s two sites. Then:

- **H grows linearly.** Original strands never deplete, so after $n$ cycles
  $\sum H = n\,(a_f + a_r)\,O_i$. The H strands ending in site $r$ come from
  priming at $f$, and vice versa.
- **C is fed at a linearly growing rate,** $2\,a_f\,a_r\,n\,O_i$ per cycle.
  Every conversion needs one mispriming event at each site.
- **C then grows at the target's rate.** So the off-target's overall growth rate
  rises over the first cycles but **never overtakes** the target's; it only
  catches up. The per-cycle transfer matrix is triangular with eigenvalues
  $1, 1, \lambda$: the repeated eigenvalue 1 gives H's linear growth.

Summing the conversions, each one amplified from the cycle it happened:

$$
\frac{C_N}{T_N}
= \frac{O_i}{O_a}\,a_f\,a_r \sum_{n=0}^{N-1} n\,\lambda^{-(n+1)}
\;\xrightarrow{\,N\to\infty\,}\;
\frac{O_i}{O_a}\,\frac{a_f\,a_r}{e^2}
$$

The sum converges within about 10 cycles. So **the ratio is fixed early and
does not depend on the cycle count.** With $e \approx 1$ (the usual case), each
off-target behaves exactly like target DNA seeded at $a_f\,a_r$ times its real
concentration.

Adding the H and O strands, which are never amplified:

$$
\frac{1}{\text{ratio}_a} \;\approx\; \sum_{i\neq a}\left[
\frac{O_i}{O_a}\,\frac{a_{f,i}\,a_{r,i}}{e^2}
\;+\; \frac{O_i\,\bigl(2 + N\,(a_{f,i}+a_{r,i})\bigr)}{T_{\text{final}}}
\right]
$$

**In terms of ΔG.** For a weak site, $a_s \approx c\,\exp(-\Delta G_s / RT)$,
where $c$ is the free concentration of whichever primer dominates there. So the
mispriming term is

$$
\text{ratio}_a \;\propto\; \frac{1}{\sum_{i}\exp\!\bigl(-(\Delta G_{f,i} + \Delta G_{r,i})/RT\bigr)}
$$

The log ratio is roughly a soft minimum, over off-targets, of the **sum of the
two mispriming ΔGs**. Two points matter in practice:

- $c$ is the **free** primer after hairpins and dimers. It enters squared, so a
  primer that is 9× sequestered changes this term by about 80×.
- **There is a ceiling.** The second term in the sum above sets
  $\text{ratio} \le T_{\text{final}} / (2\sum_i O_i)$ from the original
  templates alone. Well-designed sets reach it. In the 50-address
  `pairings.csv` set at 6e-17 M, the best addresses are limited by this
  carry-over, not by mispriming.

## 7. Accuracy, assumptions and limits

The test suite checks agreement with `simulate_all` (`tests/test_primersim.py`):

| condition | worst relative error |
|---|---|
| 55 °C, 6e-17 M/address | ~1e-7 |
| touchdown 65→55 °C | ~2e-8 |
| F 250 nM / R 60 nM | ~3e-7 |
| Rejali `p_extend`, `dh_3p_offset` | ~1e-7 |
| subset scored from full-set weights vs simulating the subset | ~5e-9 |
| plateau, 1.5e-15 M/address | median ~4e-8; a few addresses up to ~0.6% |

- **Off-target DNA is assumed not to affect the free primer pool.** This is
  true while off-target product is a tiny fraction of the DNA, which is the
  only regime where the ratio is interesting. It is also what makes the
  weights additive: including it would make every weight depend on the whole
  set.
- **The plateau outliers come from the solver, not the prediction.** Near
  primer depletion, `solve_eq` occasionally converges poorly: the full
  simulation's target yield jumps by several percent at isolated
  concentrations. This was judged acceptable for set optimization and is not
  fixed. The same solver runs in `predict_ratio`'s target-alone step.
- **The prediction is exact only for the simulator.** It reproduces
  `primersim`'s model, not PCR in general. Anything the simulator omits (for
  example polymerase kinetics beyond `p_extend`) is omitted here too.

## 8. Performance

Benchmark setup: random subsets of the C(100,2) pairs of `primers.csv`, 6e-17
M per address, 55 °C, 30 cycles, on a 32-thread machine. Times are the best of
3 runs (one run for N ≥ 2000).

| addresses (N) | threads | `simulate_all` | `predict_ratio` | speedup |
|---|---|---|---|---|
| 50 | 1 | 0.054 s | 0.003 s | 18× |
| 50 | 32 | 0.004 s | 0.001 s | 3× |
| 200 | 1 | 0.84 s | 0.019 s | 45× |
| 200 | 32 | 0.044 s | 0.002 s | 26× |
| 1,000 | 1 | 21.4 s | 0.28 s | 75× |
| 1,000 | 32 | 1.15 s | 0.024 s | 48× |
| 2,000 | 32 | 8.9 s | 0.091 s | 98× |
| 4,950 | 32 | 116 s | 0.64 s | 181× |

- **Scaling.** Both are roughly $O(N^2)$, because every address's run involves
  every other address.
  - Per pair, `simulate_all` updates 50 strand states each cycle and
    re-solves the equilibrium over all of them.
  - Per pair, `predict_ratio` runs the 10-state recursion of §4: a handful of
    multiply-adds per cycle, with four exponentials per distinct temperature.
    Its only full simulations are $N$ single-address runs.
- **Why the speedup grows with N.** This hasn't been profiled. The likely cause
  is memory traffic: each simulated run allocates and sweeps a per-address
  state block for all $N$ addresses, while the prediction reuses one small
  block per pair.
- **Small sets.** At $N = 50$ on 32 threads both finish in milliseconds, so
  thread start-up dominates and the speedup is only about 3×.

The table understates the gain for set optimization, because of the additivity
in §5:

| step | cost |
|---|---|
| weight matrix for the full 4,950-pair pool (once) | 0.64 s, 196 MB |
| scoring a 50-address set from the matrix (numpy indexing, measured) | ~0.7 ms |
| updating running row sums after a one-address swap | $O(\lvert S\rvert)$ additions; microseconds (not timed) |
| alternative: `simulate_all` on each 50-address candidate | ~4 ms on 32 threads; ~54 ms on 1 |

A 100,000-move annealing run would take about 7 minutes of `simulate_all` calls
on 32 threads. Working from the weight matrix, it takes about 0.6 s of
precomputation plus per-move bookkeeping. That is roughly $10^3$–$10^4\times$
faster in practice, and the gap grows with set size.

## 9. Using it for set optimization

```python
sim.enumerate_pairs()                      # or set_addresses(candidate_pool)
sim.set_address_conc(6e-17); sim.set_primer_conc(250e-9); sim.set_temperature(55.0)
W = sim.predict_ratio(cycles=30).weights   # N x N numpy array

def score(S):                              # e.g. maximize the worst ratio in S
    return min(1.0 / W[a, S].sum() for a in S)
```

Keep a running row sum $\sum_{i\in S} W_{a,i}$ for each member. A move that
swaps one address then updates every member's sum with one column, $O(|S|)$
per move.

For all 4,950 primer pairs of a 100-primer pool, computing $W$ takes about
0.64 s on 32 threads and occupies 196 MB (§8). For larger pools, pass `rows=`
to compute only the runs you need.

## 10. Code map

| piece | where |
|---|---|
| target-alone run, recursion, threading | `Primeanneal::predict_all` (`src/sim.cpp`) |
| per-address constants, shared with `sim_pcr` | `fill_address_k`, `compute_cycle_K`, `productive_K` |
| free-primer trace hook | `sim_pcr(..., p_override, free_primer_trace)` |
| Python API | `Simulator.predict_ratio`, `PredictResult` (`primersim/__init__.py`) |

The recursion mirrors `update_strand_concs`, so any change to the simulator's
strand rules must also be made in `predict_all`. The predict-vs-simulate tests
will fail if the two drift apart.

Two simulator fixes were made alongside this method, and the recursion assumes
both:

1. **`update_strand_concs`** now binds a strand's 3' end with the constants of
   the site actually there (F^rc vs R^rc), not the one its orientation implies.
2. **`calc_strand_bindings`** now weights each address's own strand
   concentrations, not the target's, when counting non-productive primer
   binding. Previously the target's DNA was counted once per address at
   plateau.
