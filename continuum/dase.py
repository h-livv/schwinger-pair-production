import sys
from pathlib import Path
import math
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(str(Path(__file__).parents[1]))    # the repo folder, so that schwinger/ is found
from schwinger.two_level import simulate, pair_totals
from schwinger.plot_helpers import label_plot
from schwinger.print_helpers import print_section, print_spectrum, print_table, print_trace


# ======================================================================
# Parameters
# ======================================================================

eE_s, tau_s, eta, tau_w = 0.25, 20, 0.1, 1.6
eE_w = eta*eE_s
dt = 0.01
m = 1

gamma_label = "Keldysh parameter γ = m/(eE_s·τ_w)"    # x-axis label for the γ plots


# ======================================================================
# Functions
# ======================================================================

def eE(t):
    """Electric field as a function of time t and width tau."""
    return eE_s/(math.cosh(t/tau_s)**2) + eta*eE_s/(math.cosh(t/tau_w)**2)


def find_p(eE_s, tau_s, eta, tau_w,t):
    """Momentum as a function of time t and width tau - simply the integral of eE(t, tau)."""
    return eE_s*tau_s*math.tanh(t/tau_s) + eta*eE_s*tau_w*math.tanh(t/tau_w)


# Evolve the vacuum through both pulses. p0 is the momentum at t = 0
def simulate_pulses(m, eE_s, tau_s, eta, tau_w, p0=0):
    return simulate(lambda t: p0 + find_p(eE_s, tau_s, eta, tau_w, t), -10*tau_s, 10*tau_s, m, dt)


# Upper-level probability once the pulses are over
def final_prob(m, eE_s, tau_s, eta, tau_w, p0=0):
    time, prob_trace = simulate_pulses(m, eE_s, tau_s, eta, tau_w, p0)
    return prob_trace[-1]


# Final upper-level probability for each γ, with τ_w = m/(γ·eE_s)
def weak_pulse_sweep(gamma_values, m, eE_s, tau_s, eta):
    return np.array([final_prob(m, eE_s, tau_s, eta, m/(gamma*eE_s)) for gamma in gamma_values])


# Final upper-level probability for each p₀
def p_sweep(p_values, m, eE_s, tau_s, eta, tau_w):
    return np.array([final_prob(m, eE_s, tau_s, eta, tau_w, p0) for p0 in p_values])


def find_Y2(plus, minus, zero):
    """The part that grows as η², from runs with +η, −η and no weak pulse."""
    return (plus + minus - 2*zero) / (2*eta**2)


def find_S0(gamma):
    """Theory: S₀ = π below γ = π/2, then 2·arcsin(x) + 2x·√(1 − x²) with x = π/(2γ)."""
    x = np.minimum(np.pi/(2*np.asarray(gamma)), 1)    # x = 1 gives S₀ = π
    return 2*np.arcsin(x) + 2*x*np.sqrt(1 - x**2)


# ======================================================================
# Plot 1: follow the combined strong + weak pulse and plot the upper-level probability over time
# ======================================================================

time, prob_trace = simulate_pulses(m, eE_s, tau_s, eta, tau_w)

print_section("Plot 1: strong + weak pulse")
print(f"eE_s = {eE_s}, τ_s = {tau_s}, η = {eta}, τ_w = {tau_w}, m = {m}, dt = {dt}")
print(f"Keldysh parameter γ = {m/(eE_s*tau_w)}")
print_trace("Both", "t", time, prob_trace)

title = (
    f"Pair production with strong and weak pulses together\n"
    f"eE_s = {eE_s}, τ_s = {tau_s}, η = {eta}, τ_w = {tau_w}, m = {m}, dt = {dt}"
)

fig, ax = plt.subplots()
ax.plot(time, prob_trace, label=f'Final value = {prob_trace[-1]:.2e}')

ax.set_xlim(-15, 15)

label_plot(ax, "Time t (units of 1/m)", "Upper-level probability", title)
plt.show()

# Meaning of this plot:
'''
Flat at zero: the levels are far apart and change slowly, so ψ follows the lower level. This is still the vacuum.
The spike near t = 0: p passes through 0, where the levels are closest and turning fastest, so ψ lags behind.
The wiggles: ψ is now a mix of both levels, and their phases beat against each other.
They are still there at t = 15 because the strong pulse is still on. The final value is read at t = 200, once it is over.
'''


# ======================================================================
# Plot 2: strong pulse only, weak pulse only, and both together
# ======================================================================

time_s, prob_s = simulate_pulses(m, eE_s, tau_s, 0, tau_w)    # eta = 0 switches the weak pulse off
time_w, prob_w = simulate_pulses(m, eE_w, tau_w, 0, tau_w)    # the weak pulse on its own
time_b, prob_b = simulate_pulses(m, eE_s, tau_s, eta, tau_w)

print_section("Plot 2: strong only, weak only, both")
print_trace("Strong only", "t", time_s, prob_s)
print_trace("Weak only", "t", time_w, prob_w)
print_trace("Both", "t", time_b, prob_b)
print(f"Strong only + weak only = {prob_s[-1] + prob_w[-1]}")
print(f"Both / (strong only + weak only) = {prob_b[-1] / (prob_s[-1] + prob_w[-1])}")
print(f"Peak field: strong only = {eE_s}, both = {eE(0)}")

fig, (ax_field, ax_prob) = plt.subplots(2, 1, sharex=True, figsize=(8, 8))
fig.suptitle(
    f"Dynamically assisted Schwinger effect\n"
    f"eE_s = {eE_s}, τ_s = {tau_s}, eE_w = {eE_w}, τ_w = {tau_w}, m = {m}, dt = {dt}"
)

# Top panel: the field, a small sharp bump on a broad one
ax_field.plot(time_b, [eE(t) for t in time_b], color='black', label='Strong + weak field')

label_plot(ax_field, "", "Field eE(t) (units of m²)")

# Bottom panel: log scale, because the final probabilities are far below the spike
ax_prob.plot(time_s, prob_s, label='Strong only')
ax_prob.plot(time_w, prob_w, label='Weak only')
ax_prob.plot(time_b, prob_b, label='Both')

ax_prob.set_yscale('log')
ax_prob.set_ylim(1e-8, 1e-1)
ax_prob.set_xlim(-15, 15)
label_plot(ax_prob, "Time t (units of 1/m)", "Upper-level probability")

plt.show()

# Meaning of this plot:
'''
Top: the weak pulse is a small, sharp bump on top of the broad strong pulse. It only raises the peak field by 10%.
Bottom: all three runs start in the vacuum and spike near t = 0. What matters is where they settle.
Strong only settles at about 3.9e-6 and weak only at about 7.0e-6. Both together settle at about 5.2e-5.

That is about 5 times the sum of the two separate runs.
That difference is the dynamically assisted Schwinger effect: the weak pulse helps the strong one, it doesn't just add its own pairs.
'''


# ======================================================================
# Plot 3: sweep the weak pulse width, using the Keldysh parameter γ = m/(eE_s·τ_w)
# ======================================================================

gamma_values = [0.5, 0.75, 1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 3, 3.5, 4, 5]    # closer together around π/2

both_values = weak_pulse_sweep(gamma_values, m, eE_s, tau_s, eta)

# Weak pulse on its own: it takes the strong pulse's place, with eta = 0
weak_widths = [m/(gamma*eE_s) for gamma in gamma_values]
weak_values = np.array([final_prob(m, eE_w, tau, 0, tau) for tau in weak_widths])

strong_value = prob_s[-1]    # from Plot 2, doesn't depend on γ
sum_values = strong_value + weak_values
enhancement = both_values / sum_values

print_section("Plot 3: weak pulse width sweep")
print(f"Strong only = {strong_value}")
print(f"Largest both / (strong only + weak only) = {max(enhancement)} at γ = {gamma_values[np.argmax(enhancement)]}")

title = (
    f"Final probability against weak pulse speed\n"
    f"eE_s = {eE_s}, τ_s = {tau_s}, eE_w = {eE_w}, m = {m}, dt = {dt}"
)

fig, ax = plt.subplots()
ax.axhline(strong_value, color='tab:blue', label='Strong only')
ax.plot(gamma_values, weak_values, 'o-', color='tab:orange', label='Weak only')
ax.plot(gamma_values, both_values, 'o-', color='tab:green', label='Both')
ax.plot(gamma_values, sum_values, '--', color='black', label='Strong only + weak only')
ax.axvline(np.pi/2, color='gray', linestyle=':', label='γ = π/2')

ax.set_yscale('log')
ax.set_ylim(1e-7, 1e-3)    # weak only is far below this at small γ

label_plot(ax, gamma_label, "Final upper-level probability n", title)
plt.show()

# Meaning of this plot:
'''
Moving right, γ grows, so the weak pulse gets shorter and faster.
Strong only: flat, because it doesn't depend on the weak pulse.
Weak only: almost nothing when the pulse is slow, then it rises steeply.
Both: always above the dashed line, so the pulses together make more pairs than they do separately.

At small γ, the gap is mostly the 10% higher peak field. Around γ = π/2, the speed of the weak pulse starts to matter too.
The gap is widest near γ = 2 (about 6 times the sum). After that, weak only makes many pairs by itself, so the gap closes.
'''


# ======================================================================
# Plot 4: Y₂ against γ, the part of n that grows as η²
# ======================================================================

# Same sweep as Plot 3, but with the weak pulse flipped (minus sign)
minus_values = weak_pulse_sweep(gamma_values, m, eE_s, tau_s, -eta)
Y2_values = find_Y2(both_values, minus_values, strong_value)

print_section("Plot 4: Y₂ against γ")
print(f"Y₂ = {Y2_values[0]} at γ = {gamma_values[0]}")
print(f"Y₂ = {Y2_values[-1]} at γ = {gamma_values[-1]}")

title = (
    f"Second-order response to the weak pulse\n"
    f"eE_s = {eE_s}, τ_s = {tau_s}, η = ±{eta}, m = {m}, dt = {dt}"
)

fig, ax = plt.subplots()
ax.plot(gamma_values, Y2_values, 'o-', label='Y₂ = [n(+η) + n(−η) − 2n(0)] / 2η²')
ax.axvline(np.pi/2, color='gray', linestyle=':', label='γ = π/2')

ax.set_yscale('log')

label_plot(ax, gamma_label, "Y₂", title)
plt.show()

# Meaning of this plot:
'''
Flipping the weak pulse and adding the two runs cancels the part of n that is linear in η. Subtracting 2n(0) removes the strong pulse.
What is left is Y₂, the part that grows as η². It is roughly |A₁|², the chance of making a pair with one kick from the weak pulse.
Small γ: Y₂ is small and nearly flat, because a slow pulse only shifts the field a little.
Large γ: Y₂ rises steeply past γ = π/2, because a fast pulse can kick ψ towards the upper level.

Y₂ ≈ |A₁|² is good at large γ. At small γ, the corrections are a large part of Y₂ (about 40% at γ = 0.5).
'''


# ======================================================================
# Plot 5: has the exponent changed? Vary the field and fit, for a few values of γ
# ======================================================================

fit_gammas = [1, 2.5, 3.5, 5]
fit_fields = np.array([0.15, 0.175, 0.2, 0.25, 0.3])

# Strong pulse only: doesn't depend on γ, so run it once per field
strong_values = [final_prob(m, field, 5/field, 0, tau_w) for field in fit_fields]

# Columns of the fit: ln(Y₂) = -S₀/eE_s + c·ln(1/eE_s) + b
columns = np.column_stack([1/fit_fields, np.log(1/fit_fields), np.ones(len(fit_fields))])

fig, (ax_fit, ax_S0) = plt.subplots(1, 2, figsize=(13, 5.5))
fig.suptitle(
    f"Has the exponent changed?\n"
    f"eE_s = {min(fit_fields)} to {max(fit_fields)}, τ_s = 5/eE_s, τ_w = 1/(γ·eE_s), η = ±{eta}, m = {m}, dt = {dt}"
)

# Left panel: ln(Y₂) against 1/eE_s, with one fit for each γ
S0_values = []
for gamma in fit_gammas:
    log_Y2 = []
    for field, n_strong in zip(fit_fields, strong_values):
        weak_width = m/(gamma*field)
        n_plus = final_prob(m, field, 5/field, eta, weak_width)
        n_minus = final_prob(m, field, 5/field, -eta, weak_width)
        log_Y2.append(np.log(find_Y2(n_plus, n_minus, n_strong)))

    slope, c, b = np.linalg.lstsq(columns, log_Y2, rcond=None)[0]
    S0_values.append(-slope)

    points = ax_fit.plot(1/fit_fields, log_Y2, 'o')
    ax_fit.plot(
        1/fit_fields, columns @ [slope, c, b], '-',
        color=points[0].get_color(),
        label=f'γ = {gamma}: S₀ = {-slope:.2f}'
    )

label_plot(ax_fit, "1/eE_s (units of 1/m²)", "ln(Y₂)")

# Right panel: fitted S₀ against theory
S0_theory = find_S0(fit_gammas)

print_section("Plot 5: exponent fits")
print_table(
    ["γ", "fitted S₀", "theory S₀", "difference (%)"],
    fit_gammas, S0_values, S0_theory, 100*(S0_values/S0_theory - 1)
)

gamma_line = np.linspace(0.5, 5.5, 200)
ax_S0.plot(gamma_line, find_S0(gamma_line), color='black', label='Theory')
ax_S0.plot(fit_gammas, S0_values, 'o', color='tab:red', label='Fitted S₀')
for gamma, S0 in zip(fit_gammas, S0_values):
    ax_S0.annotate(f'{S0:.2f}', xy=(gamma, S0), xytext=(6, 6), textcoords='offset points')

ax_S0.axvline(np.pi/2, color='gray', linestyle=':', label='γ = π/2')

label_plot(ax_S0, gamma_label, "Exponent S₀ (units of m²)")
plt.show()

# Meaning of this plot:
'''
Left: each γ gives its own curve, and S₀ is how steeply it falls with 1/eE_s. Larger γ falls more slowly, so the exponent is smaller.
Right: at γ = 1, S₀ is close to π, the same exponent as the plain Schwinger effect. A slow weak pulse doesn't change it.
Past γ = π/2, S₀ drops: 2.41, 1.76 and 1.18 for γ = 2.5, 3.5 and 5. This follows the theory curve to within about 5%.

That is the real test of DASE: the fast weak pulse doesn't just add more pairs, it lowers the exponent itself.
'''


# ======================================================================
# Plot 6: momentum spectrum for strong only, weak only, and both together
# ======================================================================

p_values = np.linspace(-6, 6, 121)    # p₀, the momentum at t = 0

n_strong = p_sweep(p_values, m, eE_s, tau_s, 0, tau_w)    # eta = 0 switches the weak pulse off
n_weak = p_sweep(p_values, m, eE_w, tau_w, 0, tau_w)      # the weak pulse on its own
n_both = p_sweep(p_values, m, eE_s, tau_s, eta, tau_w)

# Momentum each pulse adds between t = 0 and the end
gain_s, gain_w = eE_s*tau_s, eE_w*tau_w

pairs_strong, energy_strong = pair_totals(p_values, n_strong, gain_s, m)
pairs_weak, energy_weak = pair_totals(p_values, n_weak, gain_w, m)
pairs_both, energy_both = pair_totals(p_values, n_both, gain_s + gain_w, m)

print_section("Plot 6: momentum spectra")
print_spectrum("Strong only", p_values, n_strong, pairs_strong, energy_strong)
print_spectrum("Weak only", p_values, n_weak, pairs_weak, energy_weak)
print_spectrum("Both", p_values, n_both, pairs_both, energy_both)

title = (
    f"Momentum spectrum with and without the weak pulse\n"
    f"eE_s = {eE_s}, τ_s = {tau_s}, eE_w = {eE_w}, τ_w = {tau_w}, m = {m}, dt = {dt}"
)

fig, ax = plt.subplots()
ax.plot(p_values, n_strong, 'o-', markersize=3, label='Strong only')
ax.plot(p_values, n_weak, 'o-', markersize=3, label='Weak only')
ax.plot(p_values, n_both, 'o-', markersize=3, label='Both')

label_plot(ax, "Momentum at pulse peak p₀ (units of m)", "Final upper-level probability n(p₀)", title)
plt.show()

# Meaning of this plot:
'''
p₀ is the momentum at t = 0. Every earlier plot used p₀ = 0, the centre of this one.
Strong only: a low, broad bump, because a mode with p₀ ≠ 0 crosses p = 0 away from the peak, where the strong field is a bit weaker.
Weak only: a narrow bump, because the weak pulse barely changes p. Modes away from p₀ = 0 keep a large energy gap.
Both: a tall, narrow peak at p₀ = 0, about 5 times the sum of the other two. These modes cross p = 0 while the weak pulse is on.

Away from the peak, both together wiggles around strong only, and even dips below it near |p₀| = 0.6.
That is interference: the strong and weak contributions add as amplitudes, so they can also partly cancel.
'''


# ======================================================================
# Plot 7: Y₂ from the totals, the part of the pairs and energy that grows as η²
# ======================================================================

# Both pulses again, but with the weak pulse flipped (minus sign)
n_minus = p_sweep(p_values, m, eE_s, tau_s, -eta, tau_w)
pairs_minus, energy_minus = pair_totals(p_values, n_minus, gain_s - gain_w, m)

Y2_spectrum = find_Y2(n_both, n_minus, n_strong)
Y2_pairs = find_Y2(pairs_both, pairs_minus, pairs_strong)
Y2_energy = find_Y2(energy_both, energy_minus, energy_strong)

print_section("Plot 7: Y₂ from the totals")
print_spectrum("Both, weak pulse flipped", p_values, n_minus, pairs_minus, energy_minus)
print(f"Y₂ from pairs per unit length  = {Y2_pairs}")
print(f"Y₂ from energy per unit length = {Y2_energy}")
print(f"Y₂ energy / Y₂ pairs           = {Y2_energy / Y2_pairs}")
print(f"Peak Y₂(p₀) = {max(Y2_spectrum)} at p₀ = {p_values[np.argmax(Y2_spectrum)]:.4f}")

fig, ax = plt.subplots()
ax.plot(p_values, Y2_spectrum, 'o-', markersize=3, label=f'Total pairs Y₂ = {Y2_pairs:.2e}')
label_plot(ax, "Momentum at pulse peak p₀ (units of m)", "Y₂(p₀)", "Second-order response to the weak pulse, by momentum")
plt.show()
