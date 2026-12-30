import sys
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(str(Path(__file__).parents[1]))    # the repo folder, so that schwinger/ is found
from schwinger.interacting_lattice import build_H, sum_L

plot_dir = Path(__file__).parents[1] / "plots" / "lattice" / "exact_threshold"
plot_dir.mkdir(parents=True, exist_ok=True)


# --- Test the eps = 1/2 threshold ---

a, m, g = 1, 2, 1
N_values = [6, 8, 10, 12]


def find_crossing(N, interaction):
    """The eps where the lowest two levels come closest. interaction = 1 (on) or 0 (off)."""
    d = N - 3                                                   # longest pair on the chain, in links
    predicted = 0.5*interaction + 2*m / (g**2 * a * d)          # formula without hopping
    eps_values = np.linspace(0.9*predicted, 1.2*predicted, 61)

    H0 = build_H(N, a, m, g*interaction)                        # only the pairs' own field is switched off
    S = sum_L(N)

    gaps = []
    for eps in eps_values:
        H = H0 + np.diag(g**2 * eps * a * S)                    # the push is always on
        e = np.linalg.eigvalsh(H)
        gaps.append(e[1] - e[0])

    return eps_values[np.argmin(gaps)]


one_over_d = 1 / (np.array(N_values) - 3)
line_x = np.linspace(0, one_over_d.max(), 2)                    # starts at 0: the infinitely long chain

for interaction, name in [(1, "Interacting"), (0, "Free")]:
    crossings = [find_crossing(N, interaction) for N in N_values]
    slope, intercept = np.polyfit(one_over_d, crossings, 1)
    print(f"{name}: crossings = {np.round(crossings, 4)}, slope = {slope:.3f}, intercept = {intercept:.3f}")

    points = plt.plot(one_over_d, crossings, "o", label=f"{name}, intercept = {intercept:.3f}")
    plt.plot(line_x, slope*line_x + intercept, "--", color=points[0].get_color())

plt.axhline(0.5, color="gray", linewidth=0.8, linestyle=":")
plt.xlabel("1/d  (d = longest pair, in links)")
plt.ylabel("ε where the lowest two levels meet")
plt.title(f"The ½ from the full Hamiltonian (m = {m}, a = {a}, g = {g})")
plt.legend()
plt.savefig(plot_dir / "threshold.png", dpi=150)
plt.show()
