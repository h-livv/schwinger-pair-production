import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(str(Path(__file__).parents[1]))    # the repo folder, so that schwinger/ is found
from schwinger.interacting_lattice import build_H, configurations, link_fields
from schwinger.mean_field import (average_field, fock_energy, fock_vacuum, hamiltonian,
                                  hartree_energy, hartree_vacuum)
from schwinger.plot_helpers import label_plot
from schwinger.print_helpers import print_section


# ======================================================================
# Parameters
# ======================================================================

N, a, m, g = 4, 1, 1, 1

plot_dir = Path(__file__).parents[1] / "plots" / "hartree" / "fock_vacuum"
plot_dir.mkdir(parents=True, exist_ok=True)


# ======================================================================
# Exact vacuum, for reference
# ======================================================================

def exact_vacuum(N, a, m, g):
    """Energy, and average field on each link, from exact diagonalization."""
    e, v = np.linalg.eigh(build_H(N, a, m, g))
    fields = np.array([link_fields(config, N) for config in configurations(N)])
    return e[0], np.abs(v[:, 0])**2 @ fields


# ======================================================================
# Vacuum energy and average field
# ======================================================================

h0 = hamiltonian(0, N, a, m)
hartree = hartree_vacuum(h0, g, a)
fock = fock_vacuum(h0, g, a)

results = {                                        # energy, average field
    "Hartree": (hartree_energy(hartree, h0, g, a), average_field(hartree)),
    "Hartree-Fock": (fock_energy(fock, h0, g, a), average_field(fock)),
    "Exact": exact_vacuum(N, a, m, g),
}

setup = f"N = {N}, a = {a}, m = {m}, g = {g}"

print_section(f"Vacuum: {setup}")
for name, (energy, field) in results.items():
    print(f"{name}: energy = {energy:.8f}, average field = {field}")


# ======================================================================
# Plot: average field on each link
# ======================================================================

links = range(1, N)
styles = {"Hartree": "s:", "Hartree-Fock": "o-", "Exact": "x--"}

fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
for name, (energy, field) in results.items():
    ax.plot(links, field, styles[name], label=f"{name}: E = {energy:.5f}")
ax.set_xticks(links)
label_plot(ax, "Link", "Average field ⟨L⟩", f"Average field in the vacuum\n{setup}")

fig.savefig(plot_dir / "average_field.png", dpi=150)
plt.show()
