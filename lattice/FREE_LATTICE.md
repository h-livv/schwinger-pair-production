# Lattice results

Every lattice run so far, how the numbers were combined, and how they compare with the continuum (the two-level code). The code is in [lattice/free.py](free.py), which takes about 6 minutes to run.

## Result

DASE, strong and weak pulses from `continuum/dase.py`: eE_s = 0.25, τ_s = 20, η = 0.1, τ_w = 1.6.

| Per unit length | Lattice, a = 0.25 | Lattice, a = 0.125 | Lattice, combined (a → 0) | Continuum | Combined vs continuum |
|---|---|---|---|---|---|
| W, strong only | 1.29259e-5 | 1.49291e-5 | 1.55969e-5 | 1.56591e-5 | −0.40% |
| W, weak only | 1.73529e-6 | 1.73946e-6 | 1.74085e-6 | 1.74399e-6 | −0.18% |
| W, both | 4.29844e-5 | 5.08330e-5 | 5.34492e-5 | 5.37401e-5 | −0.54% |
| W, both, weak flipped | 2.53205e-5 | 3.00561e-5 | 3.16346e-5 | 3.18270e-5 | −0.60% |
| **Y₂ (from energy)** | 2.12266e-3 | 2.55154e-3 | **2.69450e-3** | **2.71244e-3** | **−0.66%** |

Adding the weak pulse multiplies the strong pulse's energy by 3.43, on the lattice and in the continuum.

This Y₂ comes from the energy. The 2.65 × 10⁻⁴ in [CONTINUUM.md](../continuum/CONTINUUM.md) comes from the number of pairs, so the two are not comparable.

## Units

ħ = c = 1 and m = 1. L, a, t, τ and dt are in 1/m, W is in m, and eE, W per unit length and Y₂ are in m².

## Method

1. **Lattice.** N sites with spacing a, so L = N·a. Mass ±m on alternating sites, hopping ∓i/(2a), open ends. The lower N/2 levels start filled.
2. **Energy.** W is the energy of the filled electrons after the pulse, minus the vacuum energy. DASE runs go from t = −200 to 200 (−16 to 16 for the weak pulse alone).
3. **Time step.** Half a step of the field, a full step of mass and hopping, half a step of the field. The field is one phase per site, and the mass and hopping part is computed only once.
4. **Slope.** The ends change W by a fixed amount, W = bulk·L + ends, so bulk = [W(80) − W(60)] / 20.
5. **Combining spacings.** The leading spacing error goes as a², so it cancels in (4·fine − coarse) / 3.
6. **Y₂.** (W₊ + W₋ − 2W₀) / (2η²), using the slopes for both pulses (W₊), weak pulse flipped (W₋) and strong only (W₀).
7. **Continuum.** The two-level result summed over 121 momenta from −6 to 6, with dt = 0.05.

Worked example, both pulses:

- a = 0.25: (0.0027573658 − 0.0018976768) / 20 = 4.29844e-5
- a = 0.125: (0.0030197964 − 0.0020031362) / 20 = 5.08330e-5
- Combined: (4 × 5.08330e-5 − 4.29844e-5) / 3 = 5.34492e-5

Y₂, combined: (5.34492e-5 + 3.16346e-5 − 2 × 1.55969e-5) / (2 × 0.1²) = 2.6945e-3

## DASE runs

Split step, dt = 0.05. The result uses L = 60 and 80. L = 40 was run earlier, and `lattice/free.py` no longer repeats it.

| Pulse | a | N | L | W | W/L |
|---|---|---|---|---|---|
| Strong only | 0.25 | 160 | 40 | 0.00026826016 | 6.7065039e-6 |
| Strong only | 0.25 | 240 | 60 | 0.00052629434 | 8.7715724e-6 |
| Strong only | 0.25 | 320 | 80 | 0.00078481171 | 9.8101463e-6 |
| Strong only | 0.125 | 320 | 40 | 0.00024461577 | 6.1153942e-6 |
| Strong only | 0.125 | 480 | 60 | 0.00053536836 | 8.9228061e-6 |
| Strong only | 0.125 | 640 | 80 | 0.00083395080 | 1.0424385e-5 |
| Weak only | 0.25 | 160 | 40 | 6.5702103e-5 | 1.6425526e-6 |
| Weak only | 0.25 | 240 | 60 | 0.00010040817 | 1.6734694e-6 |
| Weak only | 0.25 | 320 | 80 | 0.00013511396 | 1.6889246e-6 |
| Weak only | 0.125 | 320 | 40 | 6.5657353e-5 | 1.6414338e-6 |
| Weak only | 0.125 | 480 | 60 | 0.00010044564 | 1.6740940e-6 |
| Weak only | 0.125 | 640 | 80 | 0.00013523482 | 1.6904353e-6 |
| Both | 0.25 | 160 | 40 | 0.0010389566 | 2.5973916e-5 |
| Both | 0.25 | 240 | 60 | 0.0018976768 | 3.1627947e-5 |
| Both | 0.25 | 320 | 80 | 0.0027573658 | 3.4467072e-5 |
| Both | 0.125 | 320 | 40 | 0.0010059722 | 2.5149305e-5 |
| Both | 0.125 | 480 | 60 | 0.0020031362 | 3.3385603e-5 |
| Both | 0.125 | 640 | 80 | 0.0030197964 | 3.7747455e-5 |
| Both, weak flipped | 0.25 | 160 | 40 | 0.00062640993 | 1.5660248e-5 |
| Both, weak flipped | 0.25 | 240 | 60 | 0.0011321354 | 1.8868923e-5 |
| Both, weak flipped | 0.25 | 320 | 80 | 0.0016385458 | 2.0481823e-5 |
| Both, weak flipped | 0.125 | 320 | 40 | 0.00061334937 | 1.5333734e-5 |
| Both, weak flipped | 0.125 | 480 | 60 | 0.0012033868 | 2.0056447e-5 |
| Both, weak flipped | 0.125 | 640 | 80 | 0.0018045086 | 2.2556357e-5 |

### Other sizes

Runs at other sizes, split step, dt = 0.05. They are not used in the result, and `lattice/free.py` does not repeat them. To do so, change `dase_lengths` and `dase_spacings`.

| a | N | L | W, strong | W, weak | W, both | W, weak flipped |
|---|---|---|---|---|---|---|
| 0.5 | 40 | 20 | 0.0000530 | 0.0000310 | 0.0002256 | not run |
| 0.5 | 80 | 40 | 0.0001921 | 0.0000654 | 0.0006255 | not run |
| 0.5 | 160 | 80 | 0.0004695 | 0.0001342 | 0.0014194 | not run |
| 0.25 | 80 | 20 | 0.0000386 | 0.0000310 | 0.0002360 | 0.0001525 |
| 0.25 | 640 | 160 | 0.0018190 | not run | not run | not run |

a = 0.5 is too coarse for the strong pulse: it shifts the momentum by 10, more than the lattice's full range of π/a = 6.3.

## Why L = 60 and 80

The slope only removes the ends if W is already a straight line in L. At a = 0.125, L = 40 is too short for that, so using 40 and 60 makes the slopes too low:

| | a = 0.25, 40 → 60 | a = 0.25, 60 → 80 | a = 0.125, 40 → 60 | a = 0.125, 60 → 80 |
|---|---|---|---|---|
| W, strong only | 1.29017e-5 | 1.29259e-5 | 1.45376e-5 | 1.49291e-5 |
| W, weak only | 1.73530e-6 | 1.73529e-6 | 1.73941e-6 | 1.73946e-6 |
| W, both | 4.29360e-5 | 4.29844e-5 | 4.98582e-5 | 5.08330e-5 |
| W, both, weak flipped | 2.52863e-5 | 2.53205e-5 | 2.95019e-5 | 3.00561e-5 |
| Y₂ | 2.12094e-3 | 2.12266e-3 | 2.51424e-3 | 2.55154e-3 |

After combining the spacings, against the continuum:

| | 40 → 60 | 60 → 80 |
|---|---|---|
| W, strong only | −3.68% | −0.40% |
| W, weak only | −0.18% | −0.18% |
| W, both | −2.93% | −0.54% |
| W, both, weak flipped | −2.89% | −0.60% |
| Y₂ | −2.47% | −0.66% |

The remaining gap of about 0.5% has not been traced to one cause. Longer lattices, a third spacing and a smaller time step could each move it slightly. Two spacings also cannot show whether the error is purely a², which the combining step assumes.

## Checks

**Split step against diagonalizing the full Hamiltonian at every step** (N = 80, a = 0.25, dt = 0.05):

| Pulse | Split step | Exact diagonalization | Difference |
|---|---|---|---|
| Single pulse | 0.045139899 | 0.045169629 | −0.066% |
| Strong only | 3.8550090e-5 | 3.8551214e-5 | −0.003% |
| Weak only | 3.0996162e-5 | 3.1054125e-5 | −0.187% |
| Both | 0.00023603535 | 0.00023621991 | −0.078% |
| Both, weak flipped | 0.00015250437 | 0.00015266600 | −0.106% |

**Time step** (L = 40, split step):

| Pulse | a | dt = 0.1 | dt = 0.05 | dt = 0.025 |
|---|---|---|---|---|
| Strong only | 0.125 | not run | 0.000244616 | 0.000244626 |
| Weak only | 0.125 | not run | 6.56573e-5 | 6.57946e-5 |
| Both | 0.125 | 0.00100324 | 0.00100597 | 0.00100666 |
| Both | 0.25 | not run | 0.00103896 | 0.00103963 |

**Continuum.** Both pulses give 5.37401e-5 at dt = 0.05 and 5.37533e-5 at dt = 0.01. Widening the momenta to ±9 leaves the flipped-pulse value unchanged at 3.18270e-5.

## Single pulse runs

eE = 0.5, τ = 2, split step. The continuum value is W/L = 0.00288553.

| a | N | L | dt | W/L | W/L ÷ continuum |
|---|---|---|---|---|---|
| 0.5 | 40 | 20 | 0.05 | 0.002370205837 | 0.8214 |
| 0.5 | 80 | 40 | 0.05 | 0.002693454572 | 0.9334 |
| 0.5 | 120 | 60 | 0.05 | 0.002801204150 | 0.9708 |
| 0.5 | 160 | 80 | 0.05 | 0.002855078940 | 0.9894 |
| 0.25 | 80 | 20 | 0.05 | 0.002256994938 | 0.7822 |
| 0.25 | 160 | 40 | 0.05 | 0.002586263535 | 0.8963 |
| 0.25 | 240 | 60 | 0.05 | 0.002696019737 | 0.9343 |
| 0.25 | 320 | 80 | 0.05 | 0.002750897833 | 0.9533 |

A straight-line fit in 1/L gives the infinite lattice:

| | W/L | Against continuum |
|---|---|---|
| a = 0.5 | 0.00301670 | +4.55% |
| a = 0.25 | 0.00291553 | +1.04% |
| Combined, (4·fine − coarse) / 3 | 0.00288181 | −0.13% |

The single lattice at the top of the script (N = 40, a = 0.5, dt = 0.01) gives W = 0.047449435.

## Earlier runs, before the split step

These diagonalized the full Hamiltonian at every step.

- **Hopping bug.** `1j/2*a` was read as `(1j/2)*a`, 4 times too small at a = 0.5. It gave W = 0.001323 for N = 40, a = 0.5. With `1j/(2*a)`, W = 0.047451.
- **Single pulse sweep, dt = 0.05.** Infinite-lattice W/L was 0.00301865 (a = 0.5) and 0.00291735 (a = 0.25), within 0.1% of the split step.
- **First DASE run**, N = 160, a = 0.25, dt = 0.1: W = 0.00026826 (strong), 0.0000656415 (weak), 0.00103867 (both).
- **Speed.** At N = 320, a strong-pulse run took 233 s this way and 33 s with the split step.
