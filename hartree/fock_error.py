import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"           # one thread per run: the runs themselves go in parallel
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(str(Path(__file__).parents[1]))    # the repo folder, so that schwinger/ is found
from schwinger.interacting_lattice import exact_energy_over_time
from schwinger.mean_field import fock_energy_over_time
from schwinger.plot_helpers import label_plot
from schwinger.print_helpers import print_section, print_table


# ======================================================================
# Parameters: the pulses of hartree/fock_dase.py
# ======================================================================

N, a, m = 12, 0.5, 1
eE_s, tau_s, eta, tau_w = 1.0, 2.0, 0.1, 0.5
t_end = 20
g_values = np.linspace(0, 3, 13)

# Hartree-Fock needs a much smaller step than exact at large g, so each has its own
dt_fock = 0.000625
dt_exact = 0.005
dt_check = [0.01, 0.005, 0.0025, 0.00125, 0.000625, 0.0003125]    # Hartree-Fock, at the largest g

workers = max(1, os.cpu_count() * 2 // 3)         # leaves some of the computer free

plot_dir = Path(__file__).parents[1] / "plots" / "hartree" / "fock_error"


# ======================================================================
# Runs: final W for one g and time step
# ======================================================================

pulses = {                                         # strong, weak: on (1), off (0) or flipped (-1)
    "Strong only": (1, 0),
    "Weak only": (0, 1),
    "Both": (1, 1),
    "Both, weak flipped": (1, -1),
}


def make_pulse(strong, weak):
    def eE(t):
        return eE_s * (strong / np.cosh(t/tau_s)**2 + weak * eta / np.cosh(t/tau_w)**2)
    return eE


def fock_final_W(pulse, g, dt):
    steps = round(2*t_end / dt)                    # only the last energy is needed
    return fock_energy_over_time(N, a, m, g, make_pulse(*pulses[pulse]), dt, t_end, record_every=steps)[1][-1]


def exact_final_W(g):
    """All the pulses at once, in the order of the pulses dictionary."""
    strong, weak = np.array(list(pulses.values())).T
    steps = round(2*t_end / dt_exact)
    return exact_energy_over_time(N, a, m, g, make_pulse(strong, weak), dt_exact, t_end, record_every=steps)[1][-1]


def percent_error(W, W_exact):
    return 100 * (W / W_exact - 1)


if __name__ == "__main__":

    plot_dir.mkdir(parents=True, exist_ok=True)

    # ==================================================================
    # Run everything
    # ==================================================================

    g_max = g_values[-1]
    runs = [(pulse, g_max, dt) for pulse in pulses for dt in dt_check if dt != dt_fock]
    runs += [(pulse, g, dt_fock) for pulse in pulses for g in g_values]
    runs.sort(key=lambda run: run[2])              # the longest runs first, so no process is left waiting

    with ProcessPoolExecutor(workers) as pool:
        exact_runs = pool.map(exact_final_W, g_values)
        fock_runs = pool.map(fock_final_W, *zip(*runs))
        W_exact = dict(zip(pulses, np.array(list(exact_runs)).T))    # one value per g
        W_fock = dict(zip(runs, fock_runs))

    error, error_dt = {}, {}                       # against g, and against dt at the largest g
    for pulse in pulses:
        fock = np.array([W_fock[pulse, g, dt_fock] for g in g_values])
        exact = W_exact[pulse]
        fock_dt = np.array([W_fock[pulse, g_max, dt] for dt in dt_check])
        error[pulse] = percent_error(fock, exact)
        error_dt[pulse] = percent_error(fock_dt, exact[-1])

        print_section(f"{pulse}: final W")
        print_table(["g", "Hartree-Fock", "Exact", "Error (%)"], g_values, fock, exact, error[pulse])
        print_section(f"{pulse}: time step at g = {g_max:g}")
        print_table(["dt", "Hartree-Fock", "Error (%)"], dt_check, fock_dt, error_dt[pulse])

    setup = f"N = {N}, a = {a}, m = {m}, eE_s = {eE_s}, τ_s = {tau_s}, η = {eta}, τ_w = {tau_w}"
    styles = {"Strong only": "o-", "Weak only": "s-", "Both": "^-", "Both, weak flipped": "v-"}

    # ==================================================================
    # Plot 1: error in the final W against g
    # ==================================================================

    fig, ax = plt.subplots(figsize=(8, 5.5), layout="constrained")
    for pulse, style in styles.items():
        ax.plot(g_values, error[pulse], style, label=pulse)
    ax.axhline(0, color="black", linewidth=0.8)
    label_plot(ax, "Coupling g (units of m)", "Error in final W (%)",
               f"Hartree-Fock error against exact\n{setup}, dt = {dt_fock}")
    fig.savefig(plot_dir / "error_vs_g.png", dpi=150)
    plt.show()

    # ==================================================================
    # Plot 2: the same error at the largest g, against the time step
    # ==================================================================

    fig, ax = plt.subplots(figsize=(8, 5.5), layout="constrained")
    for pulse, style in styles.items():
        ax.plot(dt_check, error_dt[pulse], style, label=pulse)
    ax.axvline(dt_fock, color="gray", linestyle=":", label=f"dt = {dt_fock}, used against g")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xscale("log")
    label_plot(ax, "Hartree-Fock time step dt (units of 1/m)", "Error in final W (%)",
               f"Time step check at g = {g_max:g}\n{setup}")
    fig.savefig(plot_dir / "error_vs_dt.png", dpi=150)
    plt.show()
