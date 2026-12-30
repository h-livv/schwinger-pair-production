import sys
from pathlib import Path
import numpy as np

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
