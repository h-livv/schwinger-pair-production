# Interacting lattice results

The lattice of [FREE_LATTICE.md](FREE_LATTICE.md), but the charges now make their own electric field. Everything here is exact diagonalization of short chains, so the numbers are for those chains and not for the continuum. The shared code is in [schwinger/interacting_lattice.py](../schwinger/interacting_lattice.py).

## Result

DASE on N = 12 sites, a = 0.5: eE_s = 1, τ_s = 2, η = 0.1, τ_w = 0.5, so γ = m/(eE_s·τ_w) = 2.

| | g = 0 (free) | g = 0.5 | g = 1 |
|---|---|---|---|
| W, strong only | 0.171748 | 0.113458 | 0.0230139 |
| W, weak only | 0.00249423 | 0.00232612 | 0.00189055 |
| W, both | 0.222999 | 0.156247 | 0.0426581 |
| W, both, weak flipped | 0.131231 | 0.0813353 | 0.0119964 |
| **Y₂ (from energy)** | **0.537** | **0.533** | **0.431** |

The interaction lowers the energy gained from every pulse, and Y₂, the second-order response to the weak pulse, falls with g.

## Units

ħ = c = 1 and m = 1, except in the threshold test, which uses m = 2. a, t, τ and dt are in 1/m, and g, W and Y₂ are in m. eE is in m². W is the total for the chain, not per unit length, so W and Y₂ here are not comparable with those in FREE_LATTICE.md.

## Method

1. **Basis.** One state per arrangement of N/2 electrons on N sites, so the total charge is zero. N = 12 has 924 states.
2. **Charge.** Measured from the bare vacuum, which has odd sites filled and even sites empty.
3. **Field.** By Gauss's law, the field L on each link is the total charge to its left. There are no separate field variables.
4. **Hamiltonian.** Mass ±m on alternating sites, hopping ±i/(2a), open ends, and field energy (g²a/2)·Σ L².
5. **Applied field.** A background field ε on every link turns L into L + ε. Up to a constant, this adds g²·ε·a·Σ L, and g²·ε = eE. The pulses use eE(t)·a·Σ L directly, which also works at g = 0.
6. **Time step.** Half a step of the applied field, a full step of everything else, half a step of the applied field. The run starts in the ground state of the interacting Hamiltonian.
7. **Energy.** W is the energy after the pulse minus the ground-state energy, both without the applied field.
8. **Y₂.** (W₊ + W₋ − 2W₀) / (2η²), from both pulses (W₊), weak pulse flipped (W₋) and strong only (W₀).

## Constant field

From [lattice/exact_constant_field.py](exact_constant_field.py), which also works through 4 sites by hand.

As g → 0 with eE = g²ε held fixed, the cheapest excitation should return to the free lattice's 2.576566 (N = 4, a = 0.5, eE = 0.375):

| g | ε | Cheapest excitation | Difference from free |
|---|---|---|---|
| 0.5 | 1.5 | 2.648885 | +2.81% |
| 0.1 | 37.5 | 2.579545 | +0.12% |
| 0.01 | 3750 | 2.576595 | +0.001% |

## The ε = ½ threshold

From [lattice/exact_threshold.py](exact_threshold.py).

A pair d links apart turns the field between its charges from ε into ε − 1. That saves field energy only if ε > ½, and the saving must also pay for the pair's mass, 2m. Without hopping, the two lowest levels therefore meet at

ε = ½ + 2m/(g²·a·d)

As d grows, the mass term vanishes and only the ½ is left. The ½ comes from the pair's own field, so it should disappear when that field is switched off.

With hopping included (m = 2, a = 1, g = 1), this is the ε where the lowest two levels come closest, with d = N − 3 the longest pair on the chain:

| N | d | Interacting | Pair's own field off |
|---|---|---|---|
| 6 | 3 | 1.9158 | 1.4200 |
| 8 | 5 | 1.3455 | 0.8480 |
| 10 | 7 | 1.1036 | 0.6057 |
| 12 | 9 | 0.9681 | 0.4711 |
| **Fit in 1/d, d → ∞** | | **0.494** | **−0.005** |
| Slope | | 4.265 | 4.271 |

The intercepts are close to the expected ½ and 0. The slopes are above the no-hopping value of 4.

![The ε = ½ threshold](../plots/lattice/exact_threshold/threshold.png)

## Single pulse

From [lattice/exact_single_pulse.py](exact_single_pulse.py).

eE = 0.5, τ = 2, N = 8, a = 0.5, dt = 0.01.

| g | W |
|---|---|
| 0.5 | 0.000474263 |
| 0.1 | 0.000848238 |
| 0.01 | 0.000869152 |
| 0 | 0.000869366 |
| Free lattice code | 0.000869366 |

At g = 0.5 the interaction removes about 45% of the energy. The functions are in `exact_single_pulse.py`, with the loop that prints this table commented out.

## DASE

From [lattice/exact_dase.py](exact_dase.py). The strong pulse shifts the momentum by 2·eE_s·τ_s = 4, which fits within the lattice's largest momentum, π/a = 6.3.

### Energy over time

W during the pulses, for each g. It peaks while the field is on, then settles at the final value once the pulses are over.

![Energy over time](../plots/lattice/exact_dase/energy_over_time.png)

### Gain from adding the weak pulse

The weak pulse points the same way as the strong one, so it also raises the peak field by 10%. The flipped run separates that part, (W₊ − W₋)/2, which reverses with the weak pulse. Y₂ leaves it out.

| | g = 0 | g = 0.5 | g = 1 |
|---|---|---|---|
| Gain, both − strong only | 0.0513 | 0.0428 | 0.0196 |
| Part that reverses when the weak pulse is flipped | 90% | 88% | 78% |
| Both / (strong only + weak only) | 1.28 | 1.35 | 1.71 |

The last row grows with g, but it is mostly the higher peak field, so it does not show that the interaction boosts the assistance.

### Weak pulse speed

Final W against γ. Both pulses together always beat the sum of the separate runs. The weak pulse alone gains most near γ = 2, then less as it becomes too brief.

![Weak pulse speed](../plots/lattice/exact_dase/energy_vs_gamma.png)

### Second-order response

Y₂ falls with γ for g = 0 and 0.5. For g = 1 it is nearly flat up to γ ≈ 1.5, then falls. All three come together at large γ.

![Second-order response](../plots/lattice/exact_dase/y2_vs_gamma.png)

In the continuum runs Y₂ rises steeply past γ = π/2 instead. The two are not a like-for-like comparison: the strong field here is 4 times higher, its pulse is 10 times shorter, and Y₂ is taken from the energy instead of the probability of one mode. So these runs show that the pulses help each other, but not that the weak pulse lowers the exponent.

## Checks

**g = 0 against the free lattice code.** The single pulse above agrees to 7 digits. An earlier DASE run (τ_s = 5, τ_w = 1.6) agreed to at least 6 digits for all four pulses.

**Time step and η** (N = 12, at γ = 0.75, 2 and 5, for all three g):

| Change | Largest change in W | Largest change in Y₂ |
|---|---|---|
| dt from 0.02 to 0.01 | 0.05% | 0.05% |
| η from 0.1 to 0.05 | – | 0.3% |

So Y₂ really is the second-order part at these parameters.

**Chain length** (γ = 2, a = 0.5):

| | g | N = 8 | N = 10 | N = 12 |
|---|---|---|---|---|
| W, strong only | 0 | 0.04019 | 0.10431 | 0.17175 |
| | 0.5 | 0.02439 | 0.06644 | 0.11346 |
| | 1 | 0.00487 | 0.01291 | 0.02301 |
| Both / (strong only + weak only) | 0 | 1.47 | 1.32 | 1.28 |
| | 0.5 | 1.58 | 1.41 | 1.35 |
| | 1 | 2.01 | 1.81 | 1.71 |
| Y₂ | 0 | 0.315 | 0.420 | 0.537 |
| | 0.5 | 0.297 | 0.417 | 0.533 |
| | 1 | 0.215 | 0.324 | 0.431 |

The relative gain is larger for larger g at every length, but none of these numbers has settled by N = 12.

The time step, η and chain length checks were run separately, and `exact_dase.py` does not repeat them.

## Limits

- **Short chains.** N = 12 is only 6/m long, so the ends matter. The number of states grows about fourfold for every two sites, which limits exact diagonalization.
- **One spacing.** Only a = 0.5 was used, so there is no estimate of the spacing error.
