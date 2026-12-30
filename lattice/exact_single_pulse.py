import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(str(Path(__file__).parents[1]))    # the repo folder, so that schwinger/ is found
from schwinger.interacting_lattice import build_H, sum_L

N = 4
a = 0.5
m = 1
eE = 0.375

g_values = [0.5, 0.1, 0.01]

'''for g in g_values:
    eps = eE / g**2
    print(f"g={g}, eps={eps}")
    H0 = build_H(N, a, m, g)                       # built once, no applied field
    S = sum_L(N)

    H = H0 + np.diag(g**2 * eps * a * S)           # switch the field on
    interacting_eig = np.linalg.eigvalsh(H)
    cheapest_excitation_interacting = interacting_eig[1] - interacting_eig[0]
    print(f"Cheapest excitation (interacting): {cheapest_excitation_interacting}")'''


# --- Now stepping forward in time ---

eE_const, tau = 0.5, 2.0

def eE(t):
    return eE_const / np.cosh(t/tau)**2

N, a, m, g = 8, 0.5, 1, 0.5        # set them here, so nothing is left over
dt, t_end = 0.01, 20

def step(psi, U, S, eE, t, dt, a):
    # phase: one number per configuration, using eE at the middle of the step
    # return phase * (U @ (phase * psi))

    phase = np.exp(-0.5j * eE(t + dt/2) * a * S * dt)
    return phase * (U @ (phase * psi))


def energy_gained_interacting(N, a, m, g, eE, dt, t_end):
    # H0, S, e, v, psi, U, the loop
    H0 = build_H(N, a, m, g)                       # built once, no applied field
    S = sum_L(N)

    e, v = np.linalg.eigh(H0)
    psi = v[:, 0]                                  # the vacuum
    U = (v * np.exp(-1j*e*dt)) @ v.conj().T

    for k in range(round(2*t_end / dt)):
        t = -t_end + k*dt
        psi = step(psi, U, S, eE, t, dt, a)

    return (psi.conj() @ H0 @ psi).real - e[0]


g_values = [0.5, 0.1, 0.01, 0]

# Here we can set g=0 because it doesn't turn off the effect - the push goes directly as eE

# --- Free code for reference ---

def hamiltonian(eE, N, a):
    h = np.zeros((N,N), dtype=complex)

    for i in range(N):

        if i%2 == 0:
            h[i,i] = m
        else:
            h[i,i] = -m

        if i < N - 1:
            h[i,i+1] = 0-1j/(2*a)
            h[i+1,i] = 0+1j/(2*a)

        h[i,i] -= eE*i*a

    return h

def split_step(filled, U, x, eE, t, dt):
    """Evolve all the electrons from t to t + dt: half of the field, all of the mass and hopping, half of the field."""
    # The field is diagonal, so its evolution is one phase per site.
    # U is the evolution under the mass and hopping, which never change, so it is found only once.
    phase = np.exp(0.5j * eE(t + dt/2) * x * dt)[:, None]
    return phase * (U @ (phase * filled))


def energy_gained(N, a, dt, eE, t_end):
    """Send the pulse eE(t), from -t_end to t_end, through a lattice of N sites, and return the energy it adds to the vacuum."""
    h0 = hamiltonian(0, N, a)
    e, v = np.linalg.eigh(h0)
    filled = v[:, :N//2]
    E0 = np.sum(e[:N//2])

    U = (v * np.exp(-1j*e*dt)) @ v.conj().T
    x = np.arange(N) * a

    for k in range(round(2*t_end / dt)):
        t = -t_end + k*dt
        filled = split_step(filled, U, x, eE, t, dt)

    return np.sum(filled.conj() * (h0 @ filled)).real - E0


'''for g in g_values:
    W = energy_gained_interacting(N, a, m, g, eE, dt, t_end)
    print(f"g={g}, Energy of the final state relative to the vacuum: {W}")
    print(f"Free fermion for reference: {energy_gained(N, a, dt, eE, t_end)}")'''


# --- Test the eps = 1/2 threshold ---

a, m, g = 1, 2, 1
N_values = [6, 8, 10, 12]


def find_crossing(N, interaction):
    """The eps where the lowest two levels come closest. interaction = 1 (on) or 0 (off)."""
    d = N - 3                                                   # longest pair on the chain, in links
    predicted = 0.5*interaction + 2*m / (g**2 * a * d)          # formula without hopping
    eps_values = np.linspace(0.9*predicted, 1.2*predicted, 61)

    H0 = build_H(N, a, m, g*interaction)                        # only the pairs' own field is switched off
    S = sum_L(N)

    gaps = []
    for eps in eps_values:
        H = H0 + np.diag(g**2 * eps * a * S)                    # the push is always on
        e = np.linalg.eigvalsh(H)
        gaps.append(e[1] - e[0])

    return eps_values[np.argmin(gaps)]


one_over_d = 1 / (np.array(N_values) - 3)
line_x = np.linspace(0, one_over_d.max(), 2)                    # starts at 0: the infinitely long chain

for interaction, name in [(1, "Interacting"), (0, "Free")]:
    crossings = [find_crossing(N, interaction) for N in N_values]
    slope, intercept = np.polyfit(one_over_d, crossings, 1)
    print(f"{name}: crossings = {np.round(crossings, 4)}, slope = {slope:.3f}, intercept = {intercept:.3f}")

    points = plt.plot(one_over_d, crossings, "o", label=f"{name}, intercept = {intercept:.3f}")
    plt.plot(line_x, slope*line_x + intercept, "--", color=points[0].get_color())

plt.axhline(0.5, color="gray", linewidth=0.8, linestyle=":")
plt.xlabel("1/d  (d = longest pair, in links)")
plt.ylabel("ε where the lowest two levels meet")
plt.title(f"The ½ from the full Hamiltonian (m = {m}, a = {a}, g = {g})")
plt.legend()
plt.show()
