import numpy as np


# ======================================================================
# Pauli matrices
# ======================================================================

sigma_z = np.array([[1, 0], [0, -1]])
sigma_x = np.array([[0, 1], [1, 0]])


# ======================================================================
# Lower and upper states at momentum p
# ======================================================================

def find_psi_lower(p, m):
    w = np.sqrt(p**2 + m**2)
    v = np.array([p - w, m])
    return v / np.linalg.norm(v)


def find_psi_upper(p, m):
    w = np.sqrt(p**2 + m**2)
    v = np.array([p + w, m])
    return v / np.linalg.norm(v)


# ======================================================================
# Evolution over one time step dt
# ======================================================================

def step_matrix(p, m, dt):
    
    w = np.sqrt(p**2 + m**2)
    h = p * sigma_z + m * sigma_x
    return np.cos(w * dt) * np.eye(2) - 1j * np.sin(w * dt) / w * h


# ======================================================================
# Evolve the vacuum from t_start to t_end, for any momentum function P(t)
# ======================================================================

def simulate(P, t_start, t_end, m, dt):
    t = t_start
    psi = find_psi_lower(P(t), m)          # set ONCE: the vacuum
    time, prob = [], []

    while t < t_end:
        psi = step_matrix(P(t + dt/2), m, dt) @ psi   # new psi from old psi
        t += dt
        time.append(t)
        prob.append(np.abs(find_psi_upper(P(t), m) @ psi)**2)

    return time, prob


# ======================================================================
# Pairs and energy per unit length, summed over a momentum spectrum
# ======================================================================

def pair_totals(p_values, n_values, p_gain, m):
    """p_gain is the momentum gained between t = 0 and the end of the pulse."""
    dp = p_values[1] - p_values[0]
    w = np.sqrt((p_values + p_gain)**2 + m**2)

    pairs = np.sum(n_values) * dp / (2*np.pi)
    energy = np.sum(2 * w * n_values) * dp / (2*np.pi)    # 2w: both particles of the pair
    return pairs, energy
