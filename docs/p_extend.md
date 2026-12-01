# Rejali mismatch-extension model

PrimerSim can optionally apply a catalytic extension gate after calculating
primer binding:

```python
sim = Simulator(
    "primers.csv",
    mv=50.0,
    dv=1.5,
    dntp=0.2,
    p_extend_model="rejali",
)
```

It is disabled by default, so existing simulations are unchanged. The
probability assigned to a particular primer/site pair can be inspected without
running PCR:

```python
p = sim.extension_probability(primer_sequence, target_site_sequence)
```

## Model

The model is based on the mismatch-extension measurements of Rejali, Moric,
and Wittwer:

- [Rejali et al., *Clinical Chemistry* 64, 801–809
  (2018)](https://doi.org/10.1373/clinchem.2017.282285)
- [Authors' precursor poster with the numerical terminal-mismatch table and
  position curves](https://dna-utah.org/Posters/2015_Rejali_Nicholas_AMP_Poster.pdf)

The publication reports extension **rates**, not extension probabilities or a
ready-made `P_extend` function. PrimerSim therefore makes the following
operational mapping:

1. Align the primer and target site's 3' ends and find the nearest mismatch.
2. Interpolate the measured position-dependent relative rate in log space.
3. Scale it by the measured identity-dependent terminal mismatch rate.
4. Clip the relative rate to `[0, 1]` and treat it as the probability that a
   bound primer is extended during that cycle.

In compact form,

```text
P_extend = clip(r_position(d) * r_terminal(type) / geometric_mean, 0, 1)
```

where `d` is the number of matched bases between the mismatch and the primer's
3' end. The nearest mismatch controls the catalytic gate; more distant
mismatches continue to affect binding through Primer3 thermodynamics.
Interactions with a perfect terminal overlap or a nearest mismatch at least
10 bases from the 3' end receive `P_extend = 1`, because they are beyond the
region represented by the fitted curve.

The optional exponent provides a sensitivity parameter:

```python
sim.set_p_extend_model("rejali", exponent=0.5)
```

This computes `P_extend ** exponent`. The paper-derived direct mapping uses the
default exponent of `1.0`; other values are not fitted biological parameters.

For calibration experiments, probabilities can instead be assigned directly
to configured target addresses:

```python
sim.set_address_extension_probabilities([1.0, 0.44, 0.248, 1.0])
```

The entries correspond to the current address order. This override takes
precedence over the sequence-derived Rejali values and should be cleared with
`sim.set_address_extension_probabilities(None)`. It is intended for
sensitivity analysis and fitted effective probabilities, not primer-quality
prediction.

## Thresholded mismatch-position model

PrimerSim also supports a mismatch-identity-independent position curve:

```python
sim.set_p_extend_model(
    "position",
    threshold=8.68,
    exponent=3.696,
    floor=0.191,
)
```

If `d` is the number of matched bases between the primer's 3' end and its
nearest mismatch, the model is:

```text
P_extend(d) = floor + (1-floor) * (d/threshold)^exponent, d < threshold
              1,                                         d >= threshold
```

A completely matched terminal overlap also receives probability 1. This model
still uses a direct, ungapped comparison of the address-site primer identities;
it does not derive mismatch positions from the gapped `ntthal` traceback.

## Where it enters the PCR cycle

The equilibrium calculation first determines the concentration of
productively bound primer/template complexes. PrimerSim then multiplies that
concentration by `P_extend`. Only the successful fraction consumes primer and
becomes elongated product; the unsuccessful fraction dissociates at
denaturation.

After a mismatched primer is successfully extended, its sequence is installed
in that product end. Later cycles therefore see a matched site and use
`P_extend = 1`. The initial penalty is not incorrectly compounded on every
descendant for all PCR cycles.

## Scope and limitations

This is an experimental, opt-in correction rather than a general polymerase
kinetic model:

- Rejali et al. measured mostly Klentaq at 65 °C in a stopped-flow assay,
  whereas the Preview experiment used PCR conditions and standard Taq.
- A relative extension rate is not intrinsically a per-cycle probability.
- The position curves covered selected mismatch types; the implementation
  combines their geometric-mean position effect with the complete terminal
  mismatch table.
- The current site comparison is a 3'-aligned, ungapped comparison of the
  primer identities represented by an address. It does not reconstruct an
  arbitrary shifted or gapped Primer3 alignment.
- Multiple mismatches may have non-separable kinetic effects that are absent
  from the single-nearest-mismatch approximation.

For these reasons, results with the gate enabled should be reported separately
from the binding-only model and should not be described as a parameter-free
prediction of Taq extension probability.
