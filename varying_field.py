import math
import numpy as np
import matplotlib.pyplot as plt
from schwinger_core import find_psi_lower, find_psi_upper, step_matrix

eE_const = 0.5
dt = 0.01
tau = 20
m = 1

def eE(t):
    """Electric field as a function of time t and width tau."""
    return eE_const/(math.cosh(t/tau)**2)

def find_p(eE_const, tau,t):
    """Momentum as a function of time t and width tau - simply the integral of eE(t, tau)."""
    return eE_const*tau*math.tanh(t/tau)


def simulate(tau, m, eE_const):
    time, prob_values = [], []
    t = -10*tau
    p = find_p(eE_const, tau, t)
    psi = find_psi_lower(p, m)
    while t < 10*tau:
        p = find_p(eE_const, tau, t + dt/2)   
        psi = step_matrix(p, m, dt) @ psi
        t = t + dt
        p = find_p(eE_const, tau, t)        
        time.append(t)
        prob_values.append(np.abs(find_psi_upper(p, m) @ psi)**2)
    return time, prob_values

# Plot 1: follow one pulse and plot the upper-level probability over time
time, prob_trace = simulate(tau, m, eE_const)

plt.figure()
plt.plot(time, prob_trace, label=f'Final probability = {prob_trace[-1]:.4f}')
plt.title(f"Pair production during a single pulse\neE = {eE_const}, m = {m}, τ = {tau}, dt = {dt}")
plt.xlabel("Time t (units of 1/m)")
plt.ylabel("Upper-level probability")
plt.legend()
plt.grid(True, alpha=0.3)
plt.show()

# Meaning of this plot:
'''
Flat at zero: the pulse has barely started, so ψ follows the lower level. This is still the vacuum.
The spike near t = 0: p passes through 0, where the levels are closest and turning fastest, so ψ lags behind.
The wiggles: ψ is a mix of both levels, and their phases beat against each other.
The flat line at the end: the pulse is over and the probability has settled. That height is the chance that this mode made a pair.
'''


# Final upper-level probability for each pulse width
def tau_sweep(tau_values, m, eE_const):
    prob_values = []
    for tau in tau_values:
        time, prob_trace = simulate(tau, m, eE_const)
        prob_values.append(prob_trace[-1])
    return prob_values

# Plot 2: compare pulses of different widths with a constant field
tau_values = [20, 10, 5, 2, 1, 0.5]
keldysh_values = [m/(eE_const * tau) for tau in tau_values]

prob_values = tau_sweep(tau_values, m, eE_const)
prob_const = np.exp(-np.pi * m**2 / eE_const)    # exact constant-field result, e^(−πm²/eE)

plt.figure()
plt.plot(tau_values, prob_values, 'o-', label='Pulse of width τ')
plt.axhline(prob_const, color='black', linestyle='--', label=f'Constant field, exp(−πm²/eE) = {prob_const:.4f}')

# Write the probability next to each point
for param, prob in zip(tau_values, prob_values):
    plt.annotate(f'{prob:.4f}', xy=(param, prob), xytext=(6, 6), textcoords='offset points')

plt.title(f"Final pair-production probability against pulse width\neE = {eE_const}, m = {m}, dt = {dt}")
plt.margins(0.1)    # room for the point labels
plt.xlabel("Pulse width τ (units of 1/m)")
plt.ylabel("Final upper-level probability")
plt.legend()
plt.grid(True, alpha=0.3)
plt.show()

# Meaning of this plot:
'''
Long pulses (large τ): the field changes slowly, so the result approaches the constant-field value (dashed line).
Short pulses (small τ): the field itself changes quickly, which helps ψ reach the upper level, so the probability is higher.
'''
