# Hartree and Hartree–Fock results

The interacting lattice of [INTERACTING_LATTICE.md](../lattice/INTERACTING_LATTICE.md), solved approximately and compared with exact diagonalization. In Hartree, each electron feels only the average field of all the charges. Hartree–Fock adds exchange. The shared code is in [schwinger/mean_field.py](../schwinger/mean_field.py).

## Result

DASE on N = 12 sites, a = 0.5: eE_s = 1, τ_s = 2, η = 0.1, τ_w = 0.5, dt = 0.01. At g = 1:

| | Hartree | Hartree–Fock | Exact | Hartree–Fock vs exact |
|---|---|---|---|---|
| W, strong only | 0.114128 | 0.0227345 | 0.0230184 | −1.2% |
| W, weak only | 0.00228965 | 0.00188980 | 0.00189154 | −0.1% |
| W, both | 0.152688 | 0.0423129 | 0.0426673 | −0.8% |
| W, both, weak flipped | 0.0850770 | 0.0117870 | 0.0119990 | −1.8% |
| **Y₂ (from energy)** | **0.475** | **0.432** | **0.431** | **+0.02%** |

Hartree is 5 times too high for the strong pulse. Adding exchange removes nearly all of that error.

## Units

ħ = c = 1 and m = 1. a, t, τ and dt are in 1/m, g, W and Y₂ are in m, and eE is in m². W is the total for the chain, not per unit length.

## Method

1. **State.** N/2 filled orbitals, the columns of an N × N/2 matrix. Exact diagonalization needs 924 amplitudes at N = 12, and this needs 12 × 6.
2. **Average field.** ⟨L⟩ on each link is the average charge to its left, measured from the bare vacuum (odd sites filled, even sites empty).
3. **Hartree.** The field energy (g²a/2)·Σ ⟨L²⟩ is replaced by (g²a/2)·Σ ⟨L⟩². Each site feels the potential g²a·Σ ⟨L⟩, summed over the links to its right.
4. **Exchange.** Hartree–Fock also keeps the spread of the field, ⟨L²⟩ − ⟨L⟩². For filled orbitals with density matrix D, this adds (g²a/2)·[Σᵢ wᵢᵢDᵢᵢ − Σᵢⱼ wᵢⱼ|Dᵢⱼ|²], where wᵢⱼ is the number of links with both sites to their left.
5. **Vacuum.** Fill the lowest N/2 orbitals, recompute the potential, and repeat until nothing changes by more than 10⁻¹²: the average field for Hartree, all of D for Hartree–Fock.
6. **Time step.** A trial step with the Hamiltonian at the start, then the real step with the average of the Hamiltonians at both ends. `hartree.py` uses a split step instead.
7. **Energy and Y₂.** As in the exact runs: W is the energy after the pulse minus the vacuum energy, without the applied field, and Y₂ = (W₊ + W₋ − 2W₀) / (2η²).

## Vacuum

From [hartree/fock_vacuum.py](fock_vacuum.py), with N = 4, a = m = g = 1.

| | Energy | ⟨L⟩ on links 1, 2, 3 |
|---|---|---|
| Hartree | −2.33003920 | 0.04526, −0.03888, 0.04526 |
| Hartree–Fock | −2.27656448 | 0.03272, −0.02937, 0.03272 |
| Exact | −2.27656459 | 0.03272, −0.02937, 0.03272 |

Hartree–Fock lies just above the exact energy, as it must. Hartree lies below it because it leaves out the spread of the field, which costs energy.

![Average field in the vacuum](../plots/hartree/fock_vacuum/average_field.png)

## Single pulse

From [hartree/fock_single_pulse.py](fock_single_pulse.py), which runs Hartree–Fock and exact. The Hartree column was run separately.

eE = 0.5, τ = 2, N = 8, a = 0.5, dt = 0.01.

| | Hartree | Hartree–Fock | Exact |
|---|---|---|---|
| g = 0.5 | 0.000772 | 0.000473874 | 0.000474263 |
| g = 0 | 0.000869 | 0.000869416 | 0.000869366 |

![Energy gained from the pulse](../plots/hartree/fock_single_pulse/energy_over_time.png)

## DASE

From [hartree/fock_dase.py](fock_dase.py), with the same pulses as `lattice/exact_dase.py`.

| | g | Hartree | Hartree–Fock | Exact |
|---|---|---|---|---|
| W, strong only | 0 | 0.171767 | 0.171767 | 0.171763 |
| | 0.5 | 0.154541 | 0.113423 | 0.113470 |
| | 1 | 0.114128 | 0.0227345 | 0.0230184 |
| W, weak only | 0 | 0.00249549 | 0.00249549 | 0.00249526 |
| | 0.5 | 0.00244169 | 0.00232731 | 0.00232715 |
| | 1 | 0.00228965 | 0.00188980 | 0.00189154 |
| W, both | 0 | 0.223025 | 0.223025 | 0.223020 |
| | 0.5 | 0.202190 | 0.156221 | 0.156265 |
| | 1 | 0.152688 | 0.0423129 | 0.0426673 |
| W, both, weak flipped | 0 | 0.131245 | 0.131245 | 0.131242 |
| | 0.5 | 0.117320 | 0.0812962 | 0.0813437 |
| | 1 | 0.0850770 | 0.0117870 | 0.0119990 |
| Y₂ | 0 | 0.5368 | 0.5368 | 0.5368 |
| | 0.5 | 0.5214 | 0.5336 | 0.5334 |
| | 1 | 0.4754 | 0.4315 | 0.4315 |

At g = 0.5, every Hartree–Fock energy is within 0.06% of exact.

### Energy over time

Hartree–Fock follows the exact curve throughout the pulse, so its line is mostly hidden. At g = 1, Hartree separates from it around the peak and settles too high.

![Energy over time](../plots/hartree/fock_dase/energy_over_time.png)

### Final energy against g

![Final energy against g](../plots/hartree/fock_dase/energy_vs_g.png)

### Second-order response

Hartree's Y₂ is closer than its W, but it is too low at g = 0.5 and too high at g = 1.

![Second-order response](../plots/hartree/fock_dase/y2_vs_g.png)

## Checks

- **Energy formula.** For a random set of filled orbitals (N = 8), the Hartree–Fock energy equals the energy from the exact Hamiltonian to 15 digits.
- **Potential.** It matches the numerical derivative of the energy to 8 digits.
- **No pulse.** The Hartree–Fock vacuum (N = 8, g = 0.5) stays at W = 0 to within 3 × 10⁻¹².
- **g = 0.** All three methods agree to 0.01%. The difference is the time step.
- **Hartree against `hartree.py`.** The two time steppers agree to 0.06% in W and Y₂, with dt = 0.01 here and 0.02 there.

**Time step** (N = 12, strong only, both, and both with the weak pulse flipped), from dt = 0.02 to 0.01:

| | g | Largest change in W | Change in Y₂ |
|---|---|---|---|
| Hartree | 0.5 | 0.003% | 0.01% |
| | 1 | 0.003% | 0.01% |
| Hartree–Fock | 0.5 | 0.02% | 0.01% |
| | 1 | 0.6% | 0.4% |

The error should fall as dt², which leaves about 0.2% in W and 0.1% in Y₂ for Hartree–Fock at g = 1. The 0.02% agreement in Y₂ there is therefore partly luck.

The energy formula, potential and time step checks were run separately, and the scripts do not repeat them.

## Limits

- **Tested up to g = 1 and N = 12.** The Hartree–Fock error grows with g, from under 0.06% at g = 0.5 to 1.8% at g = 1. Stronger coupling and longer chains are untested.
- **Short chains, one spacing.** As in the exact runs, these are not continuum values.
