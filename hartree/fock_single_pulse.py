import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(str(Path(__file__).parents[1]))    # the repo folder, so that schwinger/ is found
from lattice.exact_single_pulse import step as exact_step
from schwinger.interacting_lattice import build_H, sum_L
from schwinger.mean_field import fock_energy, fock_step, fock_vacuum, hamiltonian
from schwinger.plot_helpers import label_plot
from schwinger.print_helpers import print_section


# ======================================================================
# Parameters
# ======================================================================

N, a, m = 8, 0.5, 1
eE_const, tau = 0.5, 2
dt, t_end = 0.01, 20

plot_dir = Path(__file__).parents[1] / "plots" / "hartree" / "fock_single_pulse"
plot_dir.mkdir(parents=True, exist_ok=True)


# ======================================================================
# Applied field
# ======================================================================

def pulse(t):
    return eE_const / np.cosh(t/tau)**2


def no_pulse(t):
    return 0


# ======================================================================
# Energy above the vacuum over time, without the applied field's share
# ======================================================================

def fock_energy_over_time(N, a, m, g, eE, dt, t_end):
    """Hartree-Fock. Returns the times and the energy at each one."""
    h0 = hamiltonian(0, N, a, m)
    x = np.arange(N) * a
    filled = fock_vacuum(h0, g, a)
    E0 = fock_energy(filled, h0, g, a)

    times, W = [-t_end], [0]
    for k in range(round(2*t_end / dt)):
        t = -t_end + k*dt
        filled = fock_step(filled, h0, x, eE(t + dt/2), g, a, dt)
        times.append(t + dt)
        W.append(fock_energy(filled, h0, g, a) - E0)

    assert np.allclose(filled.conj().T @ filled, np.eye(N//2), atol=1e-8), "the orbitals are no longer orthonormal"
    return np.array(times), np.array(W)


def exact_energy_over_time(N, a, m, g, eE, dt, t_end):
    """Exact diagonalization, for reference. Returns the energy at the same times."""
    H0 = build_H(N, a, m, g)
    S = sum_L(N)
    e, v = np.linalg.eigh(H0)
    U = (v * np.exp(-1j*e*dt)) @ v.conj().T
    psi = v[:, 0]                                  # the vacuum

    W = [0]
    for k in range(round(2*t_end / dt)):
        t = -t_end + k*dt
        psi = exact_step(psi, U, S, eE, t, dt, a)
        W.append((psi.conj() @ H0 @ psi).real - e[0])

    return np.array(W)


# ======================================================================
# Run everything
# ======================================================================

runs = {                                           # g, applied field
    "No pulse, g = 0.5": (0.5, no_pulse),
    "Pulse, g = 0.5": (0.5, pulse),
    "Pulse, g = 0": (0, pulse),
}

setup = f"N = {N}, a = {a}, m = {m}, eE = {eE_const}, τ = {tau}, dt = {dt}"
W_fock, W_exact = {}, {}

print_section(f"Energy gained: {setup}")
for name, (g, eE) in runs.items():
    times, W_fock[name] = fock_energy_over_time(N, a, m, g, eE, dt, t_end)
    W_exact[name] = exact_energy_over_time(N, a, m, g, eE, dt, t_end)
    print(f"{name}: Hartree-Fock = {W_fock[name][-1]:.6g}, exact = {W_exact[name][-1]:.6g}")


# ======================================================================
# Plot 1: energy over time with the pulse, at g = 0.5 and g = 0
# ======================================================================

colors = {"Pulse, g = 0.5": "tab:blue", "Pulse, g = 0": "tab:orange"}

fig, ax = plt.subplots(figsize=(8, 5.5), layout="constrained")
for name, color in colors.items():
    fock, exact = W_fock[name], W_exact[name]
    ax.plot(times, fock, color=color, label=f"{name}, Hartree-Fock: final W = {fock[-1]:.3g}")
    ax.plot(times, exact, "--", color="black", linewidth=1, label=f"{name}, exact: final W = {exact[-1]:.3g}")
ax.set_yscale("log")
ax.set_ylim(1e-6, 10)                              # room for the legend above the curves
label_plot(ax, "Time t (units of 1/m)", "W (units of m)", f"Energy gained from the pulse\n{setup}")

fig.savefig(plot_dir / "energy_over_time.png", dpi=150)
plt.show()


# ======================================================================
# Plot 2: energy over time without a pulse, which should stay at 0
# ======================================================================

name = "No pulse, g = 0.5"

fig, ax = plt.subplots(figsize=(8, 5.5), layout="constrained")
ax.plot(times, W_fock[name], label="Hartree-Fock, g = 0.5")
label_plot(ax, "Time t (units of 1/m)", "W (units of m)",
           f"No pulse: the vacuum should stay at W = 0\nN = {N}, a = {a}, m = {m}, dt = {dt}")

fig.savefig(plot_dir / "no_pulse.png", dpi=150)
plt.show()
