import sys
from pathlib import Path
import math
import numpy as np

sys.path.append(str(Path(__file__).parents[1]))    # the repo folder, so that schwinger/ is found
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

# Eigenvalues and eigenvectors of the Hamiltonian - these are close to the two-level energies ±√(p² + m²), with sin(p*a)/a in place of p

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
# We notice that the odd sites are mostly full (about 82% for a = 0.5) and even sites mostly empty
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

def step_exact(filled, hamiltonian, eE, t, dt):
    """Evolve all the electrons from t to t + dt, by diagonalizing the full Hamiltonian. Slow: only used to check split_step."""
    field = eE(t + dt/2)                      # field at the middle of the step
    w, u = np.linalg.eigh(hamiltonian(field))
    return u @ (np.exp(-1j*w*dt)[:, None] * (u.conj().T @ filled))


def split_step(filled, U, x, eE, t, dt):
    """Evolve all the electrons from t to t + dt: half of the field, all of the mass and hopping, half of the field."""
    # The field is diagonal, so its evolution is one phase per site.
    # U is the evolution under the mass and hopping, which never change, so it is found only once.
    phase = np.exp(0.5j * eE(t + dt/2) * x * dt)[:, None]
    return phase * (U @ (phase * filled))


def energy_gained(N, a, dt, eE, t_end, exact=False):
    """Send the pulse eE(t), from -t_end to t_end, through a lattice of N sites, and return the energy it adds to the vacuum."""
    h0 = hamiltonian(0, N, a)
    e, v = np.linalg.eigh(h0)
    filled = v[:, :N//2]
    E0 = np.sum(e[:N//2])

    U = (v * np.exp(-1j*e*dt)) @ v.conj().T
    x = np.arange(N) * a

    for k in range(round(2*t_end / dt)):
        t = -t_end + k*dt
        if exact:
            filled = step_exact(filled, lambda field: hamiltonian(field, N, a), eE, t, dt)
        else:
            filled = split_step(filled, U, x, eE, t, dt)

    return np.sum(filled.conj() * (h0 @ filled)).real - E0


def w_l_sweep(N_values, L_values, dt):
    """Energy gained per unit length, W/L, for each lattice of N sites and length L. The spacing is a = L/N."""
    return np.array([energy_gained(N, L/N, dt, eE, 10*tau) / L for N, L in zip(N_values, L_values)])


def continuum_w_l(p_values, dt, momentum, t_end):
    """The same W/L in the continuum: the two-level result, summed over momentum. momentum(t) is the integral of eE(t)."""
    n_values = [simulate(lambda t: p0 + momentum(t), -t_end, t_end, m, dt)[1][-1] for p0 in p_values]
    return pair_totals(p_values, n_values, momentum(t_end), m)[1]


def slope(W_short, W_long, L_short, L_long):
    """Energy per unit length without the ends: W = bulk*L + ends, so the ends cancel in the difference."""
    return (W_long - W_short) / (L_long - L_short)


def combine_spacings(coarse, fine):
    """Remove the a² error from two results, where fine has half the spacing of coarse."""
    return (4*fine - coarse) / 3


def find_Y2(plus, minus, zero, eta):
    """The part that grows as η², from runs with +η, −η and no weak pulse."""
    return (plus + minus - 2*zero) / (2*eta**2)


# ======================================================================
# One lattice
# ======================================================================

print_section(f"One lattice: N = {N}, a = {a}")
print("Energy gained from the pulse:", energy_gained(N, a, dt, eE, 10*tau))


# ======================================================================
# Sweep: W/L on the lattice against the continuum
# ======================================================================

a_values = [0.5, 0.25]
L_values = np.array([20, 40, 60, 80])
dt_sweep = 0.05    # changes W/L by only about 0.1% compared to dt = 0.01, and is much faster

w_l_cont = continuum_w_l(np.linspace(-6, 6, 49), dt, lambda t: eE_const*tau*math.tanh(t/tau), 10*tau)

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


# ======================================================================
# Now, DASE on the lattice: a strong, slow pulse assisted by a weak, fast one
# ======================================================================

eE_s, tau_s, eta, tau_w = 0.25, 20, 0.1, 1.6    # same pulses as continuum/dase.py

# The strong pulse shifts every momentum by 2*eE_s*tau_s = 10. The lattice only has room for pi/a,
# so a = 0.5 (6.3) is too coarse, and a = 0.25 (12.6) is fine.
dase_spacings = [0.25, 0.125]
dase_lengths = [60, 80]    # L = 40 is too short at a = 0.125: its slope to 60 is about 3% low
dt_dase = 0.05


def dase_field(strong, weak):
    """The field eE(t) of both pulses. strong and weak switch a pulse on (1), off (0) or flip it (-1)."""
    return lambda t: strong*eE_s/(math.cosh(t/tau_s)**2) + weak*eta*eE_s/(math.cosh(t/tau_w)**2)


def dase_momentum(strong, weak):
    """The momentum gained since t = 0: the integral of dase_field."""
    return lambda t: strong*eE_s*tau_s*math.tanh(t/tau_s) + weak*eta*eE_s*tau_w*math.tanh(t/tau_w)


# Name: strong, weak, end time
pulses = {
    "Strong only": (1, 0, 10*tau_s),
    "Weak only": (0, 1, 10*tau_w),
    "Both": (1, 1, 10*tau_s),
    "Both, weak flipped": (1, -1, 10*tau_s),
}


# ======================================================================
# Check: the split step against diagonalizing the full Hamiltonian at every step
# ======================================================================

print_section("Check: split step against exact diagonalization")

W_split = energy_gained(80, 0.25, dt_sweep, eE, 10*tau)
W_exact = energy_gained(80, 0.25, dt_sweep, eE, 10*tau, exact=True)
print(f"Single pulse, N = 80, a = 0.25: split = {W_split:.8g}, exact = {W_exact:.8g}, {100*(W_split/W_exact - 1):+.3f}%")

for name, (strong, weak, t_end) in pulses.items():
    W_split = energy_gained(80, 0.25, dt_dase, dase_field(strong, weak), t_end)
    W_exact = energy_gained(80, 0.25, dt_dase, dase_field(strong, weak), t_end, exact=True)
    print(f"{name}, N = 80, a = 0.25: split = {W_split:.8g}, exact = {W_exact:.8g}, {100*(W_split/W_exact - 1):+.3f}%")


# ======================================================================
# DASE: W for every pulse, length and spacing
# ======================================================================

slopes = {}    # slopes[name] = [slope at a = 0.25, slope at a = 0.125]

for name, (strong, weak, t_end) in pulses.items():
    print_section(f"DASE lattice runs: {name}")
    slopes[name] = []
    for a_dase in dase_spacings:
        W_values = [energy_gained(round(L/a_dase), a_dase, dt_dase, dase_field(strong, weak), t_end) for L in dase_lengths]
        slopes[name].append(slope(*W_values, *dase_lengths))
        for L, W in zip(dase_lengths, W_values):
            print(f"a = {a_dase}, N = {round(L/a_dase)}, L = {L}: W = {W:.8g}, W/L = {W/L:.8g}", flush=True)


# ======================================================================
# DASE: W per unit length and Y₂, lattice against continuum
# ======================================================================

p_values = np.linspace(-6, 6, 121)    # same momenta as continuum/dase.py


def print_comparison(name, coarse, fine, cont):
    """Print the lattice slopes, the two spacings combined, and the continuum value."""
    combined = combine_spacings(coarse, fine)
    print(f"{name}:")
    for label, value in [("a = 0.25", coarse), ("a = 0.125", fine), ("combined, a → 0", combined)]:
        print(f"  Lattice, {label:<16} = {value:.6g}  ({100*(value/cont - 1):+.2f}%)")
    print(f"  Continuum                 = {cont:.6g}")


continuum = {name: continuum_w_l(p_values, dt_dase, dase_momentum(strong, weak), t_end)
             for name, (strong, weak, t_end) in pulses.items()}

print_section("DASE: W per unit length, from the slopes")
for name in pulses:
    print_comparison(name, *slopes[name], continuum[name])

print_section("DASE: Y₂ from the energy per unit length")
Y2_lattice = [find_Y2(slopes["Both"][i], slopes["Both, weak flipped"][i], slopes["Strong only"][i], eta) for i in range(2)]
Y2_continuum = find_Y2(continuum["Both"], continuum["Both, weak flipped"], continuum["Strong only"], eta)
print_comparison("Y₂", *Y2_lattice, Y2_continuum)
