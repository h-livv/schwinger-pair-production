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
