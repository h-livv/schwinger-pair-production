import numpy as np
from itertools import combinations


# --- Many-body basis ---------------------------------------------------
# Every way of placing N/2 electrons on N sites, e.g. (0, 2) means
# sites 0 and 2 are filled. Each one is a row/column of the many-body H.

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

def diagonal_energy(config, N, a, m, g, eps=0):

    # mass term: +m on even sites, -m on odd sites
    mass_energy = 0
    for site in config:
        if site % 2 == 0:
            mass_energy += m
        else:
            mass_energy -= m

    field = link_fields(config, N) + eps    # shift every link by the background field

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

def build_H(N, a, m, g, eps=0):
    configs = configurations(N)
    index = {c: i for i, c in enumerate(configs)}     # arrangement -> its row number
    H = np.zeros((len(configs), len(configs)), dtype=complex)

    for j, c in enumerate(configs):
        H[j, j] = diagonal_energy(c, N, a, m, g, eps)
        hop_configs, entries = hops(c, N, a)
        for hop_c, entry in zip(hop_configs, entries):
            i = index[hop_c]
            H[i, j] = entry

    return H
