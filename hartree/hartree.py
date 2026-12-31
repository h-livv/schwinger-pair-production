from cmath import phase

import numpy as np

def average_field(filled):

    N = len(filled)

    reference = np.zeros(N, dtype=int)
    for site in range(N):
        if site % 2 == 0:
            reference[site] = 0
        else:
            reference[site] = 1

    avg_occupation = np.sum((np.abs(filled))**2, axis = 1)
    avg_charge = avg_occupation - reference

    avg_field = np.cumsum(avg_charge)[:-1]

    return avg_field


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

'''e, v = np.linalg.eigh(hamiltonian(0, 4, 1, 1))
filled = v[:, :2]
print(average_field(filled))'''


def hartree_potential(L, g, a):

    potentials = []

    for site in range(len(L)+1):
        potential = g**2 * a * np.sum(L[site:])
        potentials.append(potential)

    return np.array(potentials)

#print(hartree_potential(average_field(filled), 1, 1))

def hartree_vacuum(h0, g, a):

    N = len(h0)
    v = np.linalg.eigh(h0)[1]
    filled = v[:, :N//2]

    L = average_field(filled)

    for i in range(200):
        potential = hartree_potential(L, g, a)
        H = h0 + np.diag(potential)
        filled = np.linalg.eigh(H)[1][:,: N//2]
        new_L = average_field(filled)
        if np.max(np.abs(new_L - L)) < 1e-12:
            return filled
        else:
            L = new_L

    raise RuntimeError("the Hartree loop did not settle")

#N, a, m = 4, 1, 1

#h0 = hamiltonian(0, N, a, m)

# g = 0
#filled = hartree_vacuum(h0, 0, a)
#print(average_field(filled))

# g = 1
#filled = hartree_vacuum(h0, 1, a)
# print(average_field(filled))

def hartree_energy(filled, h0, g, a):

    mass_and_hopping = np.sum(filled.conj() * (h0 @ filled)).real

    L = average_field(filled)

    return mass_and_hopping + 0.5 * g**2 * a * np.sum(L**2)

# g = 0
#filled = hartree_vacuum(h0, 0, a)
#energy = hartree_energy(filled, h0, 0, a)
#print(energy)


# g = 1
#filled = hartree_vacuum(h0, 1, a)
#energy = hartree_energy(filled, h0, 1, a)
#print(energy)

def hartree_step(filled, U, x, eE_mid, g, a, dt):

    V = hartree_potential(average_field(filled), g, a)
    phase = np.exp(-0.5j * dt * (V - eE_mid * x))[:, None]
    filled = phase * filled
    
    filled = U@filled

    V = hartree_potential(average_field(filled), g, a)
    phase = np.exp(-0.5j * dt * (V - eE_mid * x))[:, None]
    filled = phase * filled

    return filled

def energy_gained_hartree(h0, g, a, eE, dt, t_end):

    x = np.arange(len(h0))*a
    e, v = np.linalg.eigh(h0)

    U = (v * np.exp(-1j*e*dt)) @ v.conj().T

    filled = hartree_vacuum(h0, g, a)

    E0 = hartree_energy(filled, h0, g, a)

    for k in range(round(2*t_end/dt)):
        t = -t_end + k*dt
        eE_mid = eE(t + 0.5*dt)
        filled = hartree_step(filled, U, x, eE_mid, g, a, dt)

    return hartree_energy(filled, h0, g, a) - E0

eE_const = 0.5

def eE(t):
    return eE_const / np.cosh(t/tau)**2

'''N, a, m, tau, dt, t_end = 8, 0.5, 1, 2, 0.01, 20

# g=0, eE = 0.5

print(f"Energy gained (g=0, eE = 0.5): {energy_gained_hartree(hamiltonian(0, N, a, m), 0, a, lambda t: eE(t), dt, t_end)}")

# g=0, eE = 0.0

print(f"Energy gained (g=0, eE = 0.0): {energy_gained_hartree(hamiltonian(0, N, a, m), 0, a, lambda t: 0, dt, t_end)}")

# g = 0.5, eE = 0.5

print(f"Energy gained (g=0.5, eE = 0.5): {energy_gained_hartree(hamiltonian(0, N, a, m), 0.5, a, lambda t: eE(t), dt, t_end)}")'''


N, a, m = 12, 0.5, 1          # g = 0 is the free lattice
eE_s, tau_s, eta, tau_w = 1.0, 2.0, 0.1, 0.5
dt, t_end = 0.02, 20

def make_pulse(strong, weak):
    def eE(t):
        return eE_s * (strong / np.cosh(t/tau_s)**2 + weak * eta / np.cosh(t/tau_w)**2)
    return eE

eE_strong = make_pulse(eE_s, 0)
eE_weak = make_pulse(0, eE_s)
eE_both = make_pulse(eE_s, eE_s)
eE_both_weak_flipped = make_pulse(eE_s, -eE_s)


for g in [0, 0.5, 1]:
    print(f"g = {g}")
    energy_strong = energy_gained_hartree(hamiltonian(0, N, a, m), g, a, eE_strong, dt, t_end)
    energy_weak = energy_gained_hartree(hamiltonian(0, N, a, m), g, a, eE_weak, dt, t_end)
    energy_both = energy_gained_hartree(hamiltonian(0, N, a, m), g, a, eE_both, dt, t_end)
    energy_both_weak_flipped = energy_gained_hartree(hamiltonian(0, N, a, m), g, a, eE_both_weak_flipped, dt, t_end)
    Y2 = (energy_both + energy_both_weak_flipped - 2*energy_strong) / (2*eta**2)

    print(f"Energy gained (strong pulse): {energy_strong}")
    print(f"Energy gained (weak pulse): {energy_weak}")
    print(f"Energy gained (both pulses): {energy_both}")
    print(f"Energy gained (both pulses, weak flipped): {energy_both_weak_flipped}")
    print(f"Y2 = {Y2}")
