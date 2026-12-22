import math
import numpy as np
import matplotlib.pyplot as plt

from two_level import find_psi_lower, find_psi_upper, step_matrix
from plot_helpers import label_plot


# ======================================================================
# Parameters
# ======================================================================

eE_s, tau_s, eta, tau_w = 0.25, 20, 0.1, 1.6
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


# Evolve the vacuum through both pulses
def simulate(m, eE_s, tau_s, eta, tau_w):
    time, prob_values = [], []
    t = -10*tau_s
    p = find_p(eE_s, tau_s, eta, tau_w, t)
    psi = find_psi_lower(p, m)

    while t < 10*tau_s:
        p = find_p(eE_s, tau_s, eta, tau_w, t + dt/2)
        psi = step_matrix(p, m, dt) @ psi
        t = t + dt
        p = find_p(eE_s, tau_s, eta, tau_w, t)
        time.append(t)
        prob_values.append(np.abs(find_psi_upper(p, m) @ psi)**2)

    return time, prob_values


# Final upper-level probability for each γ, with τ_w = m/(γ·eE_s)
def weak_pulse_sweep(gamma_values, m, eE_s, tau_s, eta, tau_w):
    prob_values = []
    for gamma in gamma_values:
        time, prob_trace = simulate(m, eE_s, tau_s, eta, m/(gamma*eE_s))
        prob_values.append(prob_trace[-1])
    return prob_values


# ======================================================================
# Plot 1: follow the combined strong + weak pulse and plot the upper-level probability over time
# ======================================================================

time, prob_trace = simulate(m, eE_s, tau_s, eta, tau_w)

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
The spike near t = 0: p passes through 0, where the levels are closest and turning fastest, so ψ lags behind. This isn't yet a count of real pairs.
The wiggles: ψ is now a mix of both levels, and their phases beat against each other.
They are still there at t = 15 because the strong pulse is still on. The final value is read at t = 200, once it is over.
'''


# ======================================================================
# Plot 2: strong pulse only, weak pulse only, and both together
# ======================================================================

eE_w = eta*eE_s

time_s, prob_s = simulate(m, eE_s, tau_s, 0, tau_w)    # eta = 0 switches the weak pulse off
time_w, prob_w = simulate(m, eE_w, tau_w, 0, tau_w)    # the weak pulse on its own
time_b, prob_b = simulate(m, eE_s, tau_s, eta, tau_w)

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

both_values = weak_pulse_sweep(gamma_values, m, eE_s, tau_s, eta, tau_w)

# Weak pulse on its own: it takes the strong pulse's place, with eta = 0
weak_values = []
for gamma in gamma_values:
    tau = m/(gamma*eE_s)
    time, prob_trace = simulate(m, eE_w, tau, 0, tau)
    weak_values.append(prob_trace[-1])

strong_value = prob_s[-1]    # from Plot 2, doesn't depend on γ
sum_values = [strong_value + weak for weak in weak_values]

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
minus_values = weak_pulse_sweep(gamma_values, m, eE_s, tau_s, -eta, tau_w)

Y2_values = []
for n_plus, n_minus in zip(both_values, minus_values):
    Y2_values.append((n_plus + n_minus - 2*strong_value) / (2*eta**2))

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
strong_values = []
for field in fit_fields:
    time, prob_trace = simulate(m, field, 5/field, 0, tau_w)
    strong_values.append(prob_trace[-1])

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
        n_plus = weak_pulse_sweep([gamma], m, field, 5/field, eta, tau_w)[0]
        n_minus = weak_pulse_sweep([gamma], m, field, 5/field, -eta, tau_w)[0]
        log_Y2.append(np.log((n_plus + n_minus - 2*n_strong) / (2*eta**2)))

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
# Theory: S₀ = π below γ = π/2, then 2·arcsin(x) + 2x·√(1 − x²) with x = π/(2γ)
gamma_line = np.linspace(0.5, 5.5, 200)
x = np.minimum(np.pi/(2*gamma_line), 1)    # x = 1 gives S₀ = π
S0_theory = 2*np.arcsin(x) + 2*x*np.sqrt(1 - x**2)

ax_S0.plot(gamma_line, S0_theory, color='black', label='Theory')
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
