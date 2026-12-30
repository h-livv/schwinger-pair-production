import numpy as np
from itertools import combinations
import matplotlib.pyplot as plt

def configurations(N):
    return list(combinations(range(N), N//2))

# --- Link fields ---

def link_fields(config, N):

# occupation of each site: 1 = electron there, 0 = empty
    state = np.zeros(N, dtype=int)
    state[list(config)] = 1

# bare vacuum: odd sites filled, even sites empty (zero charge)
    reference = np.zeros(N, dtype=int)
    for site in range(N):
        if site % 2 == 0:
            reference[site] = 0
        else:
            reference[site] = 1
    
    # charge on each site, measured relative to the bare vacuum
    charge = state - reference
    
    # Gauss's law: field on each of the N-1 links is the total charge to its left
    field = np.zeros(N-1, dtype=int)
    
    field[0] = charge[0]
    for site in range(1, N-1):
        field[site] = field[site-1] + charge[site]

    return field

def sum_L(N):
    S = []
    for config in configurations(N):
        field = link_fields(config, N)
        S.append(np.sum(field))

    return np.array(S)


# --- Diagonal entries: mass + field energy ----------------------------
# Energy of one arrangement = staggered mass term + (g²a/2)·Σ L²,
# where L on each link is the electric field (Gauss's law: running sum
# of charge). eps is the background field from the applied field.

def diagonal_energy(config, N, a, m, g):

    # mass term: +m on even sites, -m on odd sites
    mass_energy = 0
    for site in config:
        if site % 2 == 0:
            mass_energy += m
        else:
            mass_energy -= m

    field = link_fields(config, N) 

    return mass_energy + g**2 * a / 2 * np.sum(field**2) 


# --- Off-diagonal entries: hopping -------------------------------------
# All arrangements reachable by moving one electron to an empty
# neighbouring site, and the matrix element for each move:
# +i/(2a) for a hop to the right, -i/(2a) for a hop to the left.

def hops(config, N, a):
    result = []

    # move each electron one step left or right, if that site is empty
    for electron in config:
        for neighbor in [electron - 1, electron + 1]:
            if neighbor >= 0 and neighbor < N and neighbor not in config:
                new_config = list(config)
                new_config.remove(electron)
                new_config.append(neighbor)
                result.append(tuple(sorted(new_config)))

    # sign of the matrix element depends on the direction of the hop
    entry = []

    for hop in result:
        for orig_e, new_e in zip(config, hop):
            if orig_e == new_e:
                continue
            elif new_e > orig_e:
                entry.append(1j/(2*a))
            else:
                entry.append(-1j/(2*a))

    return result, entry


# --- Full many-body Hamiltonian ---------------------------------------
# Diagonal from diagonal_energy, off-diagonal from hops.

def build_H(N, a, m, g):
    configs = configurations(N)
    index = {c: i for i, c in enumerate(configs)}     # arrangement -> its row number
    H = np.zeros((len(configs), len(configs)), dtype=complex)

    for j, c in enumerate(configs):
        H[j, j] = diagonal_energy(c, N, a, m, g)
        hop_configs, entries = hops(c, N, a)
        for hop_c, entry in zip(hop_configs, entries):
            i = index[hop_c]
            H[i, j] = entry

    return H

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
