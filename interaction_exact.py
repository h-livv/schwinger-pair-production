# ======================================================================
# Exact diagonalization of the lattice Schwinger model (staggered
# fermions + electric field energy), in the space of particle arrangements.
#
# 1. By hand: 4 sites, 2 electrons
# 2. Any number of sites
# 3. Adding the applied field
# 4. Check: g → 0 gives back the free code
# ======================================================================


# ======================================================================
# 1. By hand: 4 sites, 2 electrons
# ======================================================================

# --- 1a. Basis: one row per configuration ------------------------------

'''
When interactions are enabled, each row/column now represents one configuration of the system rather than one site.
Since there are 4 sites with 2 electrons, the total configurations are 4C2 = 6. The configurations are:
(0,1), (0,2), (0,3), (1,2), (1,3), (2,3)

Each diagonal entry is the energy of that configuration
Each off-diagonal entry represents the hopping between two configurations.
'''


# --- 1b. Free single-particle levels (one row per site) ----------------

'''
N = 4
m = 1
a = 1

The eigenvalues of the free Hamiltonian are:
[-1.28628 -1.04666  1.04666  1.28628]
'''


# --- 1c. Many-body H, no interaction (one row per configuration) -------

'''
Rows/columns in the order (0,1), (0,2), (0,3), (1,2), (1,3), (2,3).
Diagonal = mass energy of the arrangement, off-diagonal = one electron hopping.

H = np.array([
    [0, -1j/(2*a), 0, 0, 0, 0],
    [1j/(2*a), 2*m, -1j/(2*a), -1j/(2*a), 0, 0],
    [0, 1j/(2*a), 0, 0, -1j/(2*a), 0],
    [0, 1j/(2*a), 0, 0, -1j/(2*a), 0],
    [0, 0, 1j/(2*a), 1j/(2*a), -2*m, -1j/(2*a)],
    [0, 0, 0, 0, 1j/(2*a), 0]
], dtype=complex)

Eigenvalues:

We get 
[−2.33294, −0.23962, 0, 0, 0.23962, 2.33294]

With no interaction, each many-body eigenvalue is the sum of the two
free levels that are filled:

Levels filled	     Sum	  What it is
−1.28628, −1.04666	−2.33294	vacuum
−1.28628, +1.04666	−0.23962	one pair
−1.28628, +1.28628	   0	    one pair
−1.04666, +1.04666	   0	    one pair
−1.04666, +1.28628	+0.23962	one pair
+1.04666, +1.28628	+2.33294	two pairs
'''


# --- 1d. Turning on the interaction ------------------------------------

'''
Each arrangement pays field energy (g²/2)·Σ L² (with a = 1), where L is the
electric field on each link. Only the diagonal changes; hopping is the same.

g = 1.0
field = g**2 / 2 * np.array([3, 2, 1, 1, 0, 1])    # sum of L² for each arrangement
H_int = H + np.diag(field)

print(np.linalg.eigvalsh(H_int))


We get
[-2.27656459  0.39469056  0.5  0.67009286  1.39100517  3.320776]
'''


# --- 1e. Comparing with the free case ----------------------------------

'''
Compare them with the previous case


print("Difference:")
print(np.linalg.eigvalsh(H_int) - np.linalg.eigvalsh(H))


We get
[0.0563697  0.63431025 0.5 0.67009286 1.15138548 0.98784171]

Why are some greater than others?
The second lowest represents a one-pair state, whose field costs energy.
The lowest is stil vacuum, a low field energy cost.
'''

import numpy as np
from itertools import combinations


# ======================================================================
# 2. Any number of sites
# ======================================================================

N = 4
m = 1
a = 1


# --- Free-fermion (single-particle) Hamiltonian -----------------------
# N x N matrix, one row per site: staggered mass ±m on the diagonal,
# hopping ∓i/(2a) between neighbours, and a linear potential -eE·i·a
# from the applied field. Kept here to compare against in section 4.

def hamiltonian(eE, N, a, m):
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

h0 = hamiltonian(0, N, a, m)


# --- Many-body basis ---------------------------------------------------
# Every way of placing N/2 electrons on N sites, e.g. (0, 2) means
# sites 0 and 2 are filled. Each one is a row/column of the many-body H.

def configurations(N):
    return list(combinations(range(N), N//2))


# --- Diagonal entries: mass + field energy ----------------------------
# Energy of one arrangement = staggered mass term + (g²a/2)·Σ L²,
# where L on each link is the electric field (Gauss's law: running sum
# of charge). eps is the background field from the applied field.

def diagonal_energy(config, N, a, m, g, eps = 0):

    # occupation of each site: 1 = electron there, 0 = empty
    state = np.zeros(N, dtype=int)
    state[list(config)] = 1

    # mass term: +m on even sites, -m on odd sites
    mass_energy = 0
    for site in config:
        if site % 2 == 0:
            mass_energy += m
        else:
            mass_energy -= m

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
    
    # shift every link by the background field
    field = field + eps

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

def build_H(N, a, m, g, eps = 0):
    configs = configurations(N)
    index = {c: i for i, c in enumerate(configs)}     # arrangement -> its row number
    H = np.zeros((len(configs), len(configs)), dtype=complex)

    for j, c in enumerate(configs):
        H[j, j] = diagonal_energy(c, N, a, m, g, eps=eps)
        hop_configs, entries = hops(c, N, a)
        for hop_c, entry in zip(hop_configs, entries):
            i = index[hop_c]
            H[i, j] = entry

    return H


# Sanity check: at g = 0 the field energy vanishes, so the many-body
# eigenvalues must be sums of the free single-particle levels (section 1).

# (run with g = 0)
'''
H = build_H(N, a, m, g)
print(np.linalg.eigvalsh(H))


At g=0:
[-2.33293429e+00 -2.39619691e-01 -7.53089496e-17  0.00000000e+00
  2.39619691e-01  2.33293429e+00]

which are exactly the eigenvalues with no field
'''

# ======================================================================
# 3. Adding the applied field
# ======================================================================
# The applied field enters as a constant background eps added to the
# field on every link (see diagonal_energy). Two example runs:

# Example 1: eps = 0, so this should match the g = 1 hand calculation in section 1.
'''
a = 1
g = 1
eps = 0

print("With external field:")
H = build_H(N, a, m, g, eps)
print(np.linalg.eigvalsh(H))

[-2.27656459  0.39469056  0.5         0.67009286  1.39100517  3.320776  ]'''

# Example 2: nonzero background field.
'''
a = 0.5
g = 0.5
eps = 1.5

print("With external field:")
H = build_H(N, a, m, g, eps)
print(np.linalg.eigvalsh(H))

[-2.61092648  0.03795808  0.671875    0.72433558  1.36705255  3.96595527]'''


# ======================================================================
# 4. Check: g → 0 gives back the free code
# ======================================================================
# Now we compare this constant field code with the free fermion code as g shrinks. They both should agree
# Why not g=0? Then that would just remove the push we want to observe.
# Keep eE fixed by setting eps = eE / g², and compare the cheapest
# excitation (gap above the ground state) from both codes.

a = 0.5
m = 1
eE = 0.375

free_h = hamiltonian(eE, N, a, m)
free_eig = np.linalg.eigvalsh(free_h)

cheapest_excitation_free = free_eig[N//2] - free_eig[N//2 - 1]

g_values = [0.5, 0.1, 0.01]

for g in g_values:
    eps = eE / g**2
    print(f"g={g}, eps={eps}")
    interacting_H = build_H(N, a, m, g, eps)
    interacting_eig = np.linalg.eigvalsh(interacting_H)
    cheapest_excitation_interacting = interacting_eig[1] - interacting_eig[0]
    print(f"Cheapest excitation (free): {cheapest_excitation_free}")
    print(f"Cheapest excitation (interacting): {cheapest_excitation_interacting}")