import numpy as np
import matplotlib.pyplot as plt

from two_level import find_psi_lower, find_psi_upper, step_matrix
from plot_helpers import label_plot


# ======================================================================
# Parameters
# ======================================================================

Ee, m, dt = 0.5, 1, 0.01


# ======================================================================
# Functions
# ======================================================================

# Evolve the vacuum from p = -40 to p = 40 in a constant field
def simulate(Ee):
    p_values, prob_values = [], []
    p = -40
    psi = find_psi_lower(p, m)          # set ONCE: the vacuum

    while p < 40:
        psi = step_matrix(p + Ee*dt/2, m, dt) @ psi   # new psi from old psi
        p = p + Ee*dt
        p_values.append(p)
        prob_values.append(np.abs(find_psi_upper(p, m) @ psi)**2)

    return p_values, prob_values


# ======================================================================
# Plot 1: follow one run and plot the upper-level probability
# ======================================================================

p_trace, prob_trace = simulate(Ee)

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
Flat at zero: the levels are far apart and change slowly, so ψ follows the lower level. This is still the vacuum.
The spike near P = 0: the levels are closest and turning fastest, so ψ lags behind. This isn't yet a count of real pairs.
The wiggles: ψ is now a mix of both levels. Their phases rotate at different rates, set by the gap 2ω, so they beat against each other. 
The gap grows with P, so the wiggles get faster. The levels also turn more slowly there, so the wiggles get smaller.
The flat line at about 0.0019: the levels have stopped turning and the probability has settled. That height is n, the chance that this mode made a pair.

The left side ends at 0 and the right side doesn't. 
That difference is the Schwinger effect: the vacuum went in, and something slightly different came out.
'''


# ======================================================================
# Plot 2: sweep over electric field values and compute the upper-level probability
# ======================================================================

field_values = [0.25, 0.3, 0.4, 0.5, 0.7, 1.0]
log_prob_values = []
for Ee in field_values:
    p_values, prob_values = simulate(Ee)
    log_prob_values.append(np.log(prob_values[-1]))

x_axis = 1 / np.array(field_values)

# Straight-line fit: the slope is the Schwinger exponent
slope, intercept = np.polyfit(x_axis, log_prob_values, 1)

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
The final P follows e^(−πm²/eE), the tunneling exponential.
This indicates that the probability of pair production increases exponentially with increasing electric field strength, as expected from quantum electrodynamics.
'''
