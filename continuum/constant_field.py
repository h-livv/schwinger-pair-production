import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(str(Path(__file__).parents[1]))    # the repo folder, so that schwinger/ is found
from schwinger.two_level import simulate
from schwinger.plot_helpers import label_plot
from schwinger.print_helpers import print_section, print_trace


# ======================================================================
# Parameters
# ======================================================================

Ee, m, dt = 0.5, 1, 0.01


# ======================================================================
# Functions
# ======================================================================

# Evolve the vacuum from p = -40 to p = 40 in a constant field
def simulate_constant(Ee):
    time, prob_values = simulate(lambda t: Ee*t, -40/Ee, 40/Ee, m, dt)
    p_values = Ee*np.array(time)
    return p_values, prob_values


# ======================================================================
# Plot 1: follow one run and plot the upper-level probability
# ======================================================================

p_trace, prob_trace = simulate_constant(Ee)

print_section(f"Plot 1: constant field, eE = {Ee}")
print_trace("Constant field", "p", p_trace, prob_trace)
print(f"Exact result, exp(−πm²/eE) = {np.exp(-np.pi * m**2 / Ee)}")

title = (
    f"Pair production in a constant field\n"
    f"eE = {Ee}, m = {m}, dt = {dt}"
)

fig, ax = plt.subplots()
ax.plot(p_trace, prob_trace, label=f'Final probability = {prob_trace[-1]:.4f}')

label_plot(ax, "Momentum p (units of m)", "Upper-level probability", title)
plt.show()

# Meaning of this plot:

'''
Follows one electron from the sea of filled negative-energy states, sweeping its momentum.
P = eEt, so the momentum changes linearly with time.
Probability is the chance that this electron has been promoted to the upper level, leaving a hole in the sea.
P = |<upper(P)|ψ>|²
P from -40 to 0: The energy levels are far apart and change slowly, so ψ follows the lower level. This is still the vacuum.
P near 0: The energy gap is the smallest and the energy levels are turning fastest, so ψ lags behind - hence the peak is slightly after P = 0.
P from 0 to ~10: ψ is now a mix of both levels. Their phases rotate at different rates, set by the gap 2ω, so they beat against each other. 
The gap grows with P, so the wiggles get faster. The levels also turn more slowly there, so the wiggles get smaller.
TODO: derive this step myself
The flat line is the final permanent probability that this mode made a pair.
That is the Schwinger effect.
'''

# ======================================================================
# Plot 2: sweep over electric field values and compute the upper-level probability
# ======================================================================

field_values = [0.25, 0.3, 0.4, 0.5, 0.7, 1.0]
log_prob_values = []
for Ee in field_values:
    p_values, prob_values = simulate_constant(Ee)
    log_prob_values.append(np.log(prob_values[-1]))

x_axis = 1 / np.array(field_values)

# Straight-line fit: the slope is the Schwinger exponent
slope, intercept = np.polyfit(x_axis, log_prob_values, 1)

print_section("Plot 2: field sweep")
print(f"Fitted slope = {slope} (theory: −π = {-np.pi})")
print(f"Fitted intercept = {intercept} (theory: 0)")

x_sorted = np.sort(x_axis)
y_fit = slope * x_sorted + intercept

title = (
    f"Schwinger exponent from a field sweep\n"
    f"eE = {min(field_values)} to {max(field_values)}, m = {m}, dt = {dt}"
)

fig, ax = plt.subplots()
ax.plot(x_axis, log_prob_values, 'o', label='Simulated final probability')
ax.plot(x_sorted, y_fit, '-', label=f'Fitted line (slope = {slope:.3f})')

# Write the slope next to the line
mid_idx = len(x_sorted) // 2
ax.annotate(
    f'Slope = {slope:.3f}',
    xy=(x_sorted[mid_idx], y_fit[mid_idx]),
    xytext=(15, 15),
    textcoords='offset points',
    arrowprops=dict(arrowstyle='->', color='black'),
    fontweight='bold'
)

label_plot(ax, "1/eE (units of 1/m²)", "ln(Final upper-level probability)", title)
plt.show()

# Meaning of this plot:
'''
The slope of the fitted line is approximately -π, which is consistent with the theoretical prediction for the Schwinger effect.
The final n follows e^(−πm²/eE), the tunneling exponential.
This indicates that the probability of pair production is exponentially suppressed at weak field, as expected from quantum electrodynamics.
'''
