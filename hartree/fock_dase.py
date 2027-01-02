import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(str(Path(__file__).parents[1]))    # the repo folder, so that schwinger/ is found
from schwinger.interacting_lattice import exact_energy_over_time
from schwinger.mean_field import fock_energy_over_time, hartree_energy_over_time
from schwinger.plot_helpers import label_plot
from schwinger.print_helpers import print_section, print_table


# ======================================================================
# Parameters: the same as lattice/exact_dase.py, with half its time step
# ======================================================================

N, a, m = 12, 0.5, 1                               # g = 0 is the free lattice
eE_s, tau_s, eta, tau_w = 1.0, 2.0, 0.1, 0.5
dt, t_end = 0.01, 20
g_values = [0, 0.5, 1]

plot_dir = Path(__file__).parents[1] / "plots" / "hartree" / "fock_dase"
plot_dir.mkdir(parents=True, exist_ok=True)


# ======================================================================
# Pulses and Y₂
# ======================================================================

def make_pulse(strong, weak):
    """strong, weak: switch each pulse on (1), off (0) or flip it (-1)."""
    def eE(t):
        return eE_s * (strong / np.cosh(t/tau_s)**2 + weak * eta / np.cosh(t/tau_w)**2)
    return eE


def find_Y2(plus, minus, zero):
    """The part that grows as η², from runs with +η, −η and no weak pulse."""
    return (plus + minus - 2*zero) / (2*eta**2)


# ======================================================================
# Run everything: four pulses, three methods, every g
# ======================================================================

pulses = {
    "Strong only": make_pulse(1, 0),
    "Weak only": make_pulse(0, 1),
    "Both": make_pulse(1, 1),
    "Both, weak flipped": make_pulse(1, -1),
}
methods = {
    "Hartree": hartree_energy_over_time,
    "Hartree-Fock": fock_energy_over_time,
    "Exact": exact_energy_over_time,
}

traces = {}                                        # W over time, for each method, pulse and g
for method, energy_over_time in methods.items():
    for pulse, eE in pulses.items():
        for g in g_values:
            times, traces[method, pulse, g] = energy_over_time(N, a, m, g, eE, dt, t_end)

# Final W, one value per g
final = {(method, pulse): np.array([traces[method, pulse, g][-1] for g in g_values])
         for method in methods for pulse in pulses}
Y2 = {method: find_Y2(final[method, "Both"], final[method, "Both, weak flipped"], final[method, "Strong only"])
      for method in methods}

for pulse in pulses:
    print_section(f"{pulse}: final W")
    print_table(["g", *methods], g_values, *[final[method, pulse] for method in methods])

print_section("Y₂")
print_table(["g", *methods], g_values, *Y2.values())

setup = f"N = {N}, a = {a}, m = {m}, eE_s = {eE_s}, τ_s = {tau_s}, η = {eta}, τ_w = {tau_w}, dt = {dt}"
colors = {"Hartree": "tab:orange", "Hartree-Fock": "tab:blue", "Exact": "black"}
lines = {"Hartree": "-", "Hartree-Fock": "-", "Exact": "--"}
markers = {"Hartree": "s", "Hartree-Fock": "o", "Exact": "x"}


# ======================================================================
# Plot 1: W over time, one row per g and one column per pulse
# ======================================================================

fig, axes = plt.subplots(len(g_values), len(pulses), sharex=True, sharey=True,
                         figsize=(4.5*len(pulses), 4*len(g_values)), layout="constrained")
fig.suptitle(f"Energy gained from the pulses\n{setup}")

for row, g in zip(axes, g_values):
    for ax, pulse in zip(row, pulses):
        for method in methods:
            W = traces[method, pulse, g]
            ax.plot(times, W, lines[method], color=colors[method], label=f"{method}: final W = {W[-1]:.3g}")
        ax.set_yscale("log")
        ax.set_ylim(1e-6, 100)                     # room for the legend above the curves
        label_plot(ax, "Time t (units of 1/m)", "W (units of m)", f"{pulse}, g = {g}")

fig.savefig(plot_dir / "energy_over_time.png", dpi=150)
plt.show()


# ======================================================================
# Plot 2: final W against g, one panel per pulse
# ======================================================================

fig, axes = plt.subplots(1, len(pulses), figsize=(4.5*len(pulses), 4.5), layout="constrained")
fig.suptitle(f"Final energy against the coupling\n{setup}")

for ax, pulse in zip(axes, pulses):
    for method in methods:
        ax.plot(g_values, final[method, pulse], lines[method], marker=markers[method],
                color=colors[method], label=method)
    ax.set_ylim(bottom=0)
    label_plot(ax, "Coupling g (units of m)", "Final W (units of m)", pulse)

fig.savefig(plot_dir / "energy_vs_g.png", dpi=150)
plt.show()


# ======================================================================
# Plot 3: Y₂ against g, the part of W that grows as η²
# ======================================================================

fig, ax = plt.subplots(figsize=(8, 5.5), layout="constrained")
for method in methods:
    ax.plot(g_values, Y2[method], lines[method], marker=markers[method], color=colors[method], label=method)
ax.set_ylim(bottom=0)
label_plot(ax, "Coupling g (units of m)", "Y₂ = [W(+η) + W(−η) − 2W(0)] / 2η²  (units of m)",
           f"Second-order response to the weak pulse\n{setup}")

fig.savefig(plot_dir / "y2_vs_g.png", dpi=150)
plt.show()
