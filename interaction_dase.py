import numpy as np
from itertools import combinations
from pathlib import Path
import matplotlib.pyplot as plt

from schwinger.plot_helpers import label_plot
from schwinger.print_helpers import print_section, print_table


# ======================================================================
# Parameters
# ======================================================================

N, a, m = 12, 0.5, 1          # g = 0 is the free lattice
eE_s, tau_s, eta, tau_w = 1.0, 2.0, 0.1, 0.5
t_end = 10 * tau_s                                # 20, for all four pulses
g_values = [0, 0.5, 1]                            # 0.1 and 0.01 look the same as 0

assert 2 * eE_s * tau_s < np.pi / a, "the pulse pushes electrons past the lattice's largest momentum"
gamma_values = [0.75, 1, 1.25, 1.5, 1.75, 2, 2.25, 2.5, 3, 3.5, 4, 5]    # at γ = 0.5, τ_w = τ_s: not a fast pulse

dt = 0.02
record_every = 10                               # steps between the points of W(t)

gamma_label = "Keldysh parameter γ = m/(eE_s·τ_w)"

plot_dir = Path(__file__).parent / "plots" / "interaction_dase"
plot_dir.mkdir(parents=True, exist_ok=True)


# ======================================================================
# The interacting lattice: same functions as interaction_pulse.py
# ======================================================================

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


# ======================================================================
# Pulses, energy and Y₂
# ======================================================================

def sech2(x):
    return 1 / np.cosh(x)**2


def run_pulses(N, a, m, g, strong, weak, tau_weak, dt, t_end):
    """Send many pulses through the same lattice at once, one per column of psi.

    strong, weak: switch each pulse on (1), off (0) or flip it (-1). tau_weak: the weak pulse's width.
    Returns the times, and W = ⟨H0⟩ - E0 with one row per time and one column per pulse.
    """
    strong, weak, tau_weak = np.array(strong), np.array(weak), np.array(tau_weak)

    H0 = build_H(N, a, m, g)                       # no applied field
    S = sum_L(N)
    e, v = np.linalg.eigh(H0)
    U = (v * np.exp(-1j*e*dt)) @ v.conj().T
    psi = np.repeat(v[:, :1], len(strong), axis=1)    # every column starts in the vacuum

    def energy():
        # Weight on each level times its height above the vacuum: no subtraction of two large energies
        return (e - e[0]) @ np.abs(v.conj().T @ psi)**2

    steps = round(2*t_end / dt)
    times, W = [-t_end], [energy()]

    for k in range(steps):
        t = -t_end + (k + 0.5)*dt                  # the middle of the step
        eE = eE_s * (strong*sech2(t/tau_s) + weak*eta*sech2(t/tau_weak))
        phase = np.exp(-0.5j * a * dt * np.outer(S, eE))
        psi = phase * (U @ (phase * psi))

        if (k + 1) % record_every == 0 or k + 1 == steps:
            times.append(-t_end + (k + 1)*dt)
            W.append(energy())

    assert np.allclose(np.sum(np.abs(psi)**2, axis=0), 1, atol=1e-8), "the state lost its norm"
    return np.array(times), np.array(W)


def find_Y2(plus, minus, zero):
    """The part that grows as η², from runs with +η, −η and no weak pulse."""
    return (plus + minus - 2*zero) / (2*eta**2)


# ======================================================================
# Run everything: the four pulses at tau_w, then the sweep over γ
# ======================================================================

pulses = {                                         # strong, weak
    "Strong only": (1, 0),
    "Weak only": (0, 1),
    "Both": (1, 1),
    "Both, weak flipped": (1, -1),
}
colors = {"Strong only": "tab:blue", "Weak only": "tab:orange", "Both": "tab:green"}

weak_widths = m / (np.array(gamma_values)*eE_s)
n_gamma = len(gamma_values)

# Columns: the four pulses, then weak only, both, and both flipped for every γ
strong = [s for s, w in pulses.values()] + [0]*n_gamma + [1]*n_gamma + [1]*n_gamma
weak = [w for s, w in pulses.values()] + [1]*n_gamma + [1]*n_gamma + [-1]*n_gamma
widths = [tau_w]*len(pulses) + list(weak_widths)*3

W_traces, W_weak, W_both, Y2_sweep, W_strong = {}, {}, {}, {}, {}

for g in g_values:
    times, W = run_pulses(N, a, m, g, strong, weak, widths, dt, t_end)
    W_traces[g] = dict(zip(pulses, W.T))
    W_strong[g] = W_traces[g]["Strong only"][-1]
    W_weak[g], W_both[g], W_minus = W[-1, len(pulses):].reshape(3, n_gamma)
    Y2_sweep[g] = find_Y2(W_both[g], W_minus, W_strong[g])

    final = {name: trace[-1] for name, trace in W_traces[g].items()}
    print_section(f"g = {g}")
    for name, value in final.items():
        print(f"{name}: W = {value:.8g}")
    print(f"Both / (strong only + weak only) = {final['Both'] / (final['Strong only'] + final['Weak only']):.6g}")
    print(f"Y₂ at τ_w = {tau_w}: {find_Y2(final['Both'], final['Both, weak flipped'], final['Strong only']):.6g}")
    print_table(["γ", "W weak only", "W both", "Y₂"], gamma_values, W_weak[g], W_both[g], Y2_sweep[g])

setup = f"N = {N}, a = {a}, m = {m}, eE_s = {eE_s}, τ_s = {tau_s}, η = {eta}"


# ======================================================================
# Plot 1: W over time for strong only, weak only and both, one panel per g
# ======================================================================

fig, axes = plt.subplots(1, len(g_values), sharey=True, figsize=(5*len(g_values), 5), layout="constrained")
fig.suptitle(f"Energy gained from the pulses on the interacting lattice\n{setup}, τ_w = {tau_w}")

for ax, g in zip(axes.flat, g_values):
    for name, color in colors.items():
        trace = W_traces[g][name]
        ax.plot(times, trace, color=color, label=f"{name}: final W = {trace[-1]:.3g}")
    ax.set_yscale("log")
    ax.set_ylim(1e-6, 1)
    ax.set_xlim(-25, 25)
    label_plot(ax, "Time t (units of 1/m)", "W (units of m)", f"g = {g}")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13))    # below the panel, clear of the curves

fig.savefig(plot_dir / "energy_over_time.png", dpi=150)
plt.show()


# ======================================================================
# Plot 2: final W against the speed of the weak pulse, one panel per g
# ======================================================================

fig, axes = plt.subplots(1, len(g_values), sharey=True, figsize=(5*len(g_values), 5), layout="constrained")
fig.suptitle(f"Final energy against weak pulse speed\n{setup}")

for ax, g in zip(axes.flat, g_values):
    ax.axhline(W_strong[g], color=colors["Strong only"], label="Strong only")
    ax.plot(gamma_values, W_weak[g], "o-", color=colors["Weak only"], label="Weak only")
    ax.plot(gamma_values, W_both[g], "o-", color=colors["Both"], label="Both")
    ax.plot(gamma_values, W_strong[g] + W_weak[g], "--", color="black", label="Strong only + weak only")
    ax.axvline(np.pi/2, color="gray", linestyle=":", label="γ = π/2")
    ax.set_yscale("log")
    ax.set_ylim(bottom=1e-5)    # room for the legend below the curves
    label_plot(ax, gamma_label, "Final W (units of m)", f"g = {g}")

fig.savefig(plot_dir / "energy_vs_gamma.png", dpi=150)
plt.show()


# ======================================================================
# Plot 3: Y₂ against γ, the part of W that grows as η², one line per g
# ======================================================================

fig, ax = plt.subplots(figsize=(8, 5.5), layout="constrained")
styles = ["o-", "s-", "^-", "x--"]                 # small g and g = 0 nearly coincide
for g, style in zip(g_values, styles):
    ax.plot(gamma_values, Y2_sweep[g], style, label=f"g = {g}")

ax.axhline(0, color="black", linewidth=0.8)
ax.axvline(np.pi/2, color="gray", linestyle=":", label="γ = π/2")
label_plot(ax, gamma_label, "Y₂ = [W(+η) + W(−η) − 2W(0)] / 2η²  (units of m)",
           f"Second-order response to the weak pulse\n{setup}")
fig.savefig(plot_dir / "y2_vs_gamma.png", dpi=150)
plt.show()
