# Plots

All figures from the three continuum simulations. The lattice results are tables, in [LATTICE.md](LATTICE.md). Quantities are in natural units, set by the particle mass m = 1, and the parameters used are in each figure's title.

## Constant field

From [constant_field.py](constant_field.py).

### Probability during one run

The chance that one mode has been excited as its momentum passes through zero in a constant field, settling at the final pair-production probability.

![Probability during one run](plots/constant/probability.png)

### Schwinger exponent

The log of the final probability against 1/eE is a straight line with slope −3.142, matching the predicted −π.

![Schwinger exponent](plots/constant/schwinger_exponent.png)

## Single pulse

From [single_pulse.py](single_pulse.py).

### Probability during one pulse

The same process for a pulse that switches on and off, slow enough that the result stays close to the constant-field value.

![Probability during one pulse](plots/single/probability.png)

### Pulse width

Final probability against pulse width τ: long pulses approach the constant-field value, shorter ones make more pairs, and extremely short ones are too brief to do much.

![Pulse width](plots/single/width_sweep.png)

### Momentum spectrum

Final probability for each momentum p₀ at the pulse peak, highest at p₀ = 0, where the mode crosses zero momentum while the field is strongest.

![Momentum spectrum](plots/single/momentum_spectrum.png)

## Assisted pulse

From [assisted_pulse.py](assisted_pulse.py).

### Probability during both pulses

The upper-level probability over time when a weak, fast pulse is added to a strong, slow one.

![Probability during both pulses](plots/assisted/probability.png)

### Strong, weak and both

The combined field (top) and the probability for each case (bottom), where both pulses together end up at about 5 times the sum of the two separate runs.

![Strong, weak and both](plots/assisted/comparison.png)

### Weak pulse speed

Final probability against the Keldysh parameter γ, which grows as the weak pulse gets faster, with both pulses together always beating the sum of the separate runs.

![Weak pulse speed](plots/assisted/gamma_sweep.png)

### Second-order response

Y₂, the part of the probability that grows as the square of the weak pulse's relative strength η, rises steeply once γ passes π/2.

![Second-order response](plots/assisted/y2_vs_gamma.png)

### Change in the exponent

Fits at four values of γ (left) give the exponent S₀ (right), which stays near π for a slow weak pulse and drops for a fast one, within about 5% of theory.

![Change in the exponent](plots/assisted/exponent.png)

### Momentum spectra

Final probability for each momentum with the strong pulse, the weak pulse and both, showing that the extra pairs are concentrated around p₀ = 0.

![Momentum spectra](plots/assisted/momentum_spectra.png)

### Second-order response by momentum

Y₂ for each momentum, whose sum over all momenta gives the total second-order response in pairs, 2.65 × 10⁻⁴ per unit length.

![Second-order response by momentum](plots/assisted/y2_spectrum.png)
