import math
import numpy as np

from schwinger.two_level import simulate, pair_totals
from schwinger.print_helpers import print_section, print_table

'''
# Let's take a row of N sites
# The electron can sit on any one site, and can hop to a neighbor
# This gives an NxN matrix

h = np.zeros((N,N), dtype=complex)

# We place each of the two components of the dirac spinor on a site
# A nice analogy is the adjacency matrix of a graph. each row/column represents a site and a cell tells its interaction with other sites

for i in range(N):

    if i%2 == 0:
        h[i,i] = m
    else:
        h[i,i] = -m

    if i < N - 1:
        h[i,i+1] = 0-1j/(2*a)
        h[i+1,i] = 0+1j/(2*a)

# Eigenvalues and eigenvectors of the Hamiltonian - compared to the continuum, these are exactly the two-level energy levels for 4 momenta

e, v = np.linalg.eigh(h)

# One eigenvector is one electron's wavefunction, spread over all the sites
# Each entry is that electron's amplitude on that site
print("Eigenvalues of the Hamiltonian:")
print(e)

# Just as the lower level is 'filled' in the two-level system, the N/2 lowest eigenvectors of the Hamiltonian are the lower level

filled = v[:, :N//2]          # the N/2 lowest eigenvectors, as columns - the negative energy eigenvectors
E0 = np.sum(e[:N//2])         # vacuum energy

print("Vacuum energy:", E0)


# How one electron's wavefunction is spread over all the sites - the probability at each site tells us this
# We notice that the odd sites are nearly full and even sites nearly empty
# That's literally the dirac sea on a lattice - the negative energy states are filled, and the positive energy states are empty
# They aren't exactly 1 or 0 because of the hopping term, which mixes the states
occupation = np.sum(np.abs(filled)**2, axis=1)

print("Occupation of each site in the vacuum state:")
print(occupation)

prob = np.sum(np.abs(filled)**2, axis=0)

print("Probability of each eigenvector in the vacuum state:")
print(prob)
'''

# Now we introduce an external electric field
# Only the diagonal changes: h_nn = (-1)^n m - eE(t)*n*a
# Why? Because the diagonal holds everything that depends only on where the electron is,
# and the off-diagonal holds everything that depends on how the wave changes between sites.

N = 40
a, m = 0.5,1
eE_const = 0.5
tau = 2
dt = 0.01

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

def eE(t):
    """Electric field as a function of time t and width tau."""
    return eE_const/(math.cosh(t/tau)**2)

def step(filled, hamiltonian, eE, t, dt):
    """Evolve all the electrons from t to t + dt."""
    field = eE(t + dt/2)                      # field at the middle of the step
    w, u = np.linalg.eigh(hamiltonian(field))
    return u @ (np.exp(-1j*w*dt)[:, None] * (u.conj().T @ filled))


def evolve(filled, hamiltonian, eE, t_start, t_end, dt):
    """Evolve all the electrons through the whole pulse."""
    steps = round((t_end - t_start) / dt)
    for k in range(steps):
        filled = step(filled, hamiltonian, eE, t_start + k*dt, dt)
    return filled

def energy_gained(N, a, dt):
    """Send the pulse through a lattice of N sites, and return the energy it adds to the vacuum."""
    h0 = hamiltonian(0, N, a)
    e, v = np.linalg.eigh(h0)
    filled = v[:, :N//2]
    E0 = np.sum(e[:N//2])

    final = evolve(filled, lambda field: hamiltonian(field, N, a), eE, -10*tau, 10*tau, dt)
    return np.trace(final.conj().T @ h0 @ final).real - E0


def w_l_sweep(N_values, L_values, dt):
    """Energy gained per unit length, W/L, for each lattice of N sites and length L. The spacing is a = L/N."""
    return np.array([energy_gained(N, L/N, dt) / L for N, L in zip(N_values, L_values)])


def continuum_w_l(p_values, dt):
    """The same W/L in the continuum: the two-level result, summed over momentum."""
    n_values = [simulate(lambda t: p0 + eE_const*tau*math.tanh(t/tau), -10*tau, 10*tau, m, dt)[1][-1]
                for p0 in p_values]
    return pair_totals(p_values, n_values, eE_const*tau, m)[1]


# ======================================================================
# One lattice
# ======================================================================

print_section(f"One lattice: N = {N}, a = {a}")
print("Energy gained from the pulse:", energy_gained(N, a, dt))


# ======================================================================
# Sweep: W/L on the lattice against the continuum
# ======================================================================

a_values = [0.5, 0.25]
L_values = np.array([20, 40, 60, 80])
dt_sweep = 0.05    # changes W/L by only about 0.03% compared to dt = 0.01, and is much faster

w_l_cont = continuum_w_l(np.linspace(-6, 6, 49), dt)

for a_sweep in a_values:
    N_values = [round(L/a_sweep) for L in L_values]    # must be even, so that half the levels are filled
    w_l = w_l_sweep(N_values, L_values, dt_sweep)

    # The two ends of the lattice change W by a fixed amount: W = bulk*L + ends, so W/L = bulk + ends/L.
    # That is a straight line in 1/L, and where it meets 1/L = 0 is the infinite lattice.
    ends, bulk = np.polyfit(1/L_values, w_l, 1)

    print_section(f"W/L sweep: a = {a_sweep}")
    print_table(["N", "L", "W/L", "W/L / continuum"], N_values, L_values, w_l, w_l/w_l_cont)
    print(f"Infinite lattice (1/L → 0): W/L = {bulk}, {100*(bulk/w_l_cont - 1):+.2f}% from the continuum")

print(f"\nContinuum (two-level): W/L = {w_l_cont}")



# Now, DASE on the lattice

