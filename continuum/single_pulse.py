import sys
from pathlib import Path
import math
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(str(Path(__file__).parents[1]))    # the repo folder, so that schwinger/ is found
from schwinger.two_level import simulate, pair_totals
from schwinger.plot_helpers import label_plot
from schwinger.print_helpers import print_section, print_spectrum, print_trace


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


# Evolve the vacuum through the whole pulse. p0 is the momentum at t = 0
def simulate_pulse(tau, m, eE_const, p0=0):
    return simulate(lambda t: p0 + find_p(eE_const, tau, t), -10*tau, 10*tau, m, dt)


# Final upper-level probability for each pulse width
def tau_sweep(tau_values, m, eE_const):
    return [simulate_pulse(tau, m, eE_const)[1][-1] for tau in tau_values]


# Final upper-level probability for each p₀
def p_sweep(p_values, tau, m, eE_const):
    return [simulate_pulse(tau, m, eE_const, p0)[1][-1] for p0 in p_values]


# ======================================================================
# Plot 1: follow one pulse and plot the upper-level probability over time
# ======================================================================

time, prob_trace = simulate_pulse(tau, m, eE_const)

print_section(f"Plot 1: single pulse, eE = {eE_const}, τ = {tau}")
print_trace("Single pulse", "t", time, prob_trace)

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

print_section("Plot 2: pulse width sweep")
print(f"Highest probability = {max(prob_values)} at τ = {tau_values[np.argmax(prob_values)]}")
print(f"Constant field, exp(−πm²/eE) = {prob_const}")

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


# ======================================================================
# Plot 3: pulse across momentum values
# ======================================================================

p_values = np.linspace(-12, 12, 49)    # odd count, so p₀ = 0 is included

prob_values = p_sweep(p_values, tau, m, eE_const)
pairs, energy = pair_totals(p_values, prob_values, eE_const*tau, m)

print_section(f"Plot 3: momentum spectrum, eE = {eE_const}, τ = {tau}")
print_spectrum("Single pulse", p_values, prob_values, pairs, energy)
print(f"Constant field, exp(−πm²/eE) = {prob_const}")

title = (
    f"Momentum spectrum of pairs from a single pulse\n"
    f"eE = {eE_const}, m = {m}, τ = {tau}, dt = {dt}"
)

fig, ax = plt.subplots()
ax.plot(p_values, prob_values, 'o-', label=f'Pulse, peak = {max(prob_values):.4f}')
ax.axhline(prob_const, color='black', linestyle='--', label=f'Constant field, exp(−πm²/eE) = {prob_const:.4f}')

ax.set_ylim(top=1.3*max(prob_values))    # room for the legend

label_plot(ax, "Momentum at pulse peak p₀ (units of m)", "Final upper-level probability", title)
plt.show()

# Meaning of this plot:
'''
Peak at p₀ = 0: the mode crosses p = 0 at the pulse maximum, where the field is strongest.
Falling sides: for other p₀ the crossing happens away from the maximum, where the field is weaker, so the probability drops.
Flat tails (|p₀| > eEτ = 10): p never reaches 0 during the pulse, so almost no pairs are made.
'''
