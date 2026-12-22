import math
import numpy as np
import matplotlib.pyplot as plt

from two_level import simulate
from plot_helpers import label_plot


# ======================================================================
# Parameters
# ======================================================================

eE_const = 0.5
dt = 0.01
tau = 20
m = 1


# ======================================================================
# Functions
# ======================================================================

def eE(t):
    """Electric field as a function of time t and width tau."""
    return eE_const/(math.cosh(t/tau)**2)


def find_p(eE_const, tau,t):
    """Momentum as a function of time t and width tau - simply the integral of eE(t, tau)."""
    return eE_const*tau*math.tanh(t/tau)


# Evolve the vacuum through the whole pulse
def simulate_pulse(tau, m, eE_const):
    return simulate(lambda t: find_p(eE_const, tau, t), -10*tau, 10*tau, m, dt)


# Final upper-level probability for each pulse width
def tau_sweep(tau_values, m, eE_const):
    prob_values = []
    for tau in tau_values:
        time, prob_trace = simulate_pulse(tau, m, eE_const)
        prob_values.append(prob_trace[-1])
    return prob_values


# ======================================================================
# Plot 1: follow one pulse and plot the upper-level probability over time
# ======================================================================

time, prob_trace = simulate_pulse(tau, m, eE_const)

title = (
    f"Pair production during a single pulse\n"
    f"eE = {eE_const}, m = {m}, τ = {tau}, dt = {dt}"
)

fig, ax = plt.subplots()
ax.plot(time, prob_trace, label=f'Final probability = {prob_trace[-1]:.4f}')

label_plot(ax, "Time t (units of 1/m)", "Upper-level probability", title)
plt.show()

# Meaning of this plot:
'''
Flat at zero: the pulse has barely started, so ψ follows the lower level. This is still the vacuum.
The spike near t = 0: p passes through 0, where the levels are closest and turning fastest, so ψ lags behind.
The wiggles: ψ is a mix of both levels, and their phases beat against each other.
The flat line at the end: the pulse is over and the probability has settled. That height is the chance that this mode made a pair.
Same behavior as constant field: the pulse is long enough that the field changes slowly, so the result is close to the constant-field value.
'''


# ======================================================================
# Plot 2: compare pulses of different widths with a constant field
# ======================================================================

tau_values = [20, 10, 5, 2, 1, 0.5, 0.25, 0.1]
keldysh_values = [m/(eE_const * tau) for tau in tau_values]

prob_values = tau_sweep(tau_values, m, eE_const)
prob_const = np.exp(-np.pi * m**2 / eE_const)    # exact constant-field result, e^(−πm²/eE)

title = (
    f"Final pair-production probability against pulse width\n"
    f"eE = {eE_const}, m = {m}, dt = {dt}"
)

fig, ax = plt.subplots()
ax.plot(tau_values, prob_values, 'o-', label='Pulse of width τ')
ax.axhline(prob_const, color='black', linestyle='--', label=f'Constant field, exp(−πm²/eE) = {prob_const:.4f}')

# Write the probability next to each point
for param, prob in zip(tau_values, prob_values):
    ax.annotate(f'{prob:.4f}', xy=(param, prob), xytext=(6, 6), textcoords='offset points')

ax.margins(0.1)    # room for the point labels

label_plot(ax, "Pulse width τ (units of 1/m)", "Final upper-level probability", title)
plt.show()

# Meaning of this plot:
'''
Long pulses (large τ): the field changes slowly, so the result approaches the constant-field value (dashed line).
Short pulses (small τ): the field itself changes quickly, which helps ψ reach the upper level, so the probability is higher.
However, an extremely short pulse (τ << 1/m) is too brief to do much, so the probability drops again.
'''
