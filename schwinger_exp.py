import numpy as np
import matplotlib.pyplot as plt

# Define Pauli matrices
sigma_z = np.array([[1, 0], [0, -1]])
sigma_x = np.array([[0, 1], [1, 0]])

# Parameters
Ee, m, dt = 0.5, 1, 0.01

# Find the wavefunction for the lower and upper states
def find_psi_lower(p, m):
    w = np.sqrt(p**2 + m**2)
    v = np.array([p - w, m])
    return v / np.linalg.norm(v)

def find_psi_upper(p, m):
    w = np.sqrt(p**2 + m**2)
    v = np.array([p + w, m])
    return v / np.linalg.norm(v)

# Evolve the wavefunction using the step matrix
def step_matrix(p, m, dt):
    w = np.sqrt(p**2 + m**2)
    h = p*sigma_z + m*sigma_x
    return np.cos(w*dt)*np.eye(2) - 1j*np.sin(w*dt)/w * h

# Initial state
p = -40
psi = find_psi_lower(p, m)          # set ONCE: the vacuum

# Sweep over electric field values and compute the upper-level probability
def Ee_sweep(Ee):
    p_values, prob_values = [], []
    p = -40
    psi = find_psi_lower(p, m)          # set ONCE: the vacuum
    while p < 40:
        psi = step_matrix(p + Ee*dt/2, m, dt) @ psi   # new psi from old psi
        p = p + Ee*dt
        p_values.append(p)
        prob_values.append(np.abs(find_psi_upper(p, m) @ psi)**2)
    return prob_values[-1]


# Sweep over momentum values and compute the upper-level probability
p_trace, prob_trace = [], []
p = -40
psi = find_psi_lower(p, m)
while p < 40:
    psi = step_matrix(p + Ee*dt/2, m, dt) @ psi   # new psi from old psi
    p = p + Ee*dt
    p_trace.append(p)
    prob_trace.append(np.abs(find_psi_upper(p, m) @ psi)**2)

plt.figure()
plt.plot(p_trace, prob_trace)
plt.xlabel("p")
plt.ylabel("Upper-level probability")
plt.grid(True, alpha=0.3)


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


# Sweep over electric field values and compute the upper-level probability
log_prob_values = []
x_axis = []
for Ee in [0.25, 0.3, 0.4, 0.5, 0.7, 1.0]:
    log_prob_values.append(np.log(Ee_sweep(Ee)))
    x_axis.append(1/Ee)

x_axis = np.array(x_axis)
log_prob_values = np.array(log_prob_values)

slope, intercept = np.polyfit(x_axis, log_prob_values, 1)

x_sorted = np.sort(x_axis)
y_fit = slope * x_sorted + intercept

plt.figure()
plt.plot(x_axis, log_prob_values, 'o', label='Data points')
plt.plot(x_sorted, y_fit, '-', label=f'Fitted line (Slope = {slope:.3f})')

mid_idx = len(x_sorted) // 2
plt.annotate(
    f'Slope = {slope:.3f}',
    xy=(x_sorted[mid_idx], y_fit[mid_idx]),
    xytext=(15, 15),
    textcoords='offset points',
    arrowprops=dict(arrowstyle='->', color='black'),
    fontweight='bold'
)

plt.xlabel("1/Ee")
plt.ylabel("ln(Upper-level probability)")
plt.legend()
plt.grid(True, alpha=0.3)
plt.show()

# Meaning of this plot:
'''
The slope of the fitted line is approximately -π, which is consistent with the theoretical prediction for the Schwinger effect.
The final P follows e^(−πm²/eE), the tunneling exponential.
This indicates that the probability of pair production decreases exponentially with increasing electric field strength, as expected from quantum electrodynamics.
'''