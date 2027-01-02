import numpy as np


# The electrons are N/2 filled orbitals, the columns of an N × N/2 matrix called filled.
# Hartree: each electron feels the average field of all the charges.
# Hartree-Fock: the same, plus the exchange term.
# D = filled · filled† is the density matrix. Its diagonal is the occupation of each site.


# ======================================================================
# One-electron Hamiltonian: mass, hopping and the applied field
# ======================================================================

def hamiltonian(eE, N, a, m):
    h = np.zeros((N, N), dtype=complex)

    for i in range(N):
        h[i, i] = m if i % 2 == 0 else -m
        h[i, i] -= eE * i * a

        if i < N - 1:
            h[i, i+1] = -1j / (2*a)
            h[i+1, i] = 1j / (2*a)

    return h


# ======================================================================
# Hartree: the average field
# ======================================================================

def average_field(filled):
    """Average field on each of the N-1 links: the total average charge to its left."""
    reference = np.arange(len(filled)) % 2         # bare vacuum: odd sites filled, even sites empty
    occupation = np.sum(np.abs(filled)**2, axis=1)
    return np.cumsum(occupation - reference)[:-1]


def hartree_potential(L, g, a):
    """Potential on each site: g²a times the sum of the average field over the links to its right."""
    return np.array([g**2 * a * np.sum(L[site:]) for site in range(len(L) + 1)])


def hartree_hamiltonian(filled, h0, g, a):
    return h0 + np.diag(hartree_potential(average_field(filled), g, a))


def hartree_energy(filled, h0, g, a):
    mass_and_hopping = np.sum(filled.conj() * (h0 @ filled)).real
    return mass_and_hopping + 0.5 * g**2 * a * np.sum(average_field(filled)**2)


# ======================================================================
# Fock: the exchange term
# ======================================================================

def link_counts(N):
    """Entry i, j: how many links have both site i and site j to their left."""
    i = np.arange(N)
    return N - 1 - np.maximum.outer(i, i)


def exchange_energy(filled, g, a):
    D, w = filled @ filled.conj().T, link_counts(len(filled))
    return 0.5 * g**2 * a * (np.sum(np.diag(w) * np.diag(D).real) - np.sum(w * np.abs(D)**2))


def exchange_potential(filled, g, a):
    D, w = filled @ filled.conj().T, link_counts(len(filled))
    return g**2 * a * (0.5 * np.diag(np.diag(w)) - w * D)


# ======================================================================
# Hartree-Fock: both together
# ======================================================================

def fock_hamiltonian(filled, h0, g, a):
    return hartree_hamiltonian(filled, h0, g, a) + exchange_potential(filled, g, a)


def fock_energy(filled, h0, g, a):
    return hartree_energy(filled, h0, g, a) + exchange_energy(filled, g, a)


# ======================================================================
# Vacuum: fill the lowest N/2 orbitals, update the potential, repeat
# ======================================================================

def fill_lowest(H):
    return np.linalg.eigh(H)[1][:, :len(H)//2]


def hartree_vacuum(h0, g, a):
    filled = fill_lowest(h0)
    L = average_field(filled)

    for _ in range(200):
        filled = fill_lowest(h0 + np.diag(hartree_potential(L, g, a)))
        new_L = average_field(filled)
        if np.max(np.abs(new_L - L)) < 1e-12:
            return filled
        L = new_L

    raise RuntimeError("the Hartree loop did not settle")


def fock_vacuum(h0, g, a):
    filled = hartree_vacuum(h0, g, a)
    D = filled @ filled.conj().T

    for _ in range(500):
        filled = fill_lowest(fock_hamiltonian(filled, h0, g, a))
        new_D = filled @ filled.conj().T
        if np.max(np.abs(new_D - D)) < 1e-12:      # exchange uses all of D, so all of it has to settle
            return filled
        D = new_D

    raise RuntimeError("the Hartree-Fock loop did not settle")


# ======================================================================
# Evolution over one time step dt
# ======================================================================

def evolve(H, filled, dt):
    e, v = np.linalg.eigh(H)
    return v @ (np.exp(-1j*e*dt)[:, None] * (v.conj().T @ filled))


def mean_field_step(find_H, filled, h0, x, eE_mid, g, a, dt):
    """Trial step with H at the start, then the real step with the average of H at both ends."""
    h = h0 - np.diag(eE_mid * x)                   # eE at the middle of the step
    H_start = find_H(filled, h, g, a)
    trial = evolve(H_start, filled, dt)
    H_end = find_H(trial, h, g, a)
    filled = evolve((H_start + H_end) / 2, filled, dt)    # from filled, not trial
    # Rounding slowly changes the norm, which matters when W is tiny. QR makes the orbitals orthonormal again.
    return np.linalg.qr(filled)[0]


# ======================================================================
# Energy above the vacuum over time, without the applied field's share
# ======================================================================

def energy_over_time(find_H, find_vacuum, find_energy, N, a, m, g, eE, dt, t_end, record_every=1):
    """Send the pulse eE(t) through the lattice. Returns the times and the energy, every record_every steps."""
    h0 = hamiltonian(0, N, a, m)
    x = np.arange(N) * a
    filled = find_vacuum(h0, g, a)
    E0 = find_energy(filled, h0, g, a)

    times, W = [-t_end], [0]
    for k in range(round(2*t_end / dt)):
        t = -t_end + k*dt
        filled = mean_field_step(find_H, filled, h0, x, eE(t + dt/2), g, a, dt)
        if (k + 1) % record_every == 0:
            times.append(t + dt)
            W.append(find_energy(filled, h0, g, a) - E0)

    assert np.allclose(filled.conj().T @ filled, np.eye(N//2), atol=1e-8), "the orbitals are no longer orthonormal"
    return np.array(times), np.array(W)


def hartree_energy_over_time(N, a, m, g, eE, dt, t_end, record_every=1):
    return energy_over_time(hartree_hamiltonian, hartree_vacuum, hartree_energy, N, a, m, g, eE, dt, t_end, record_every)


def fock_energy_over_time(N, a, m, g, eE, dt, t_end, record_every=1):
    return energy_over_time(fock_hamiltonian, fock_vacuum, fock_energy, N, a, m, g, eE, dt, t_end, record_every)
