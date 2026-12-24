import numpy as np


def print_section(title):
    """Print a heading, to separate the results of each section."""
    print(f"\n=== {title} ===")


def print_table(headers, *columns):
    """Print columns of numbers side by side, to 10 significant figures."""
    print("  ".join(f"{header:>18}" for header in headers))
    for row in zip(*columns):
        print("  ".join(f"{value:>18.10g}" for value in row))


def print_trace(name, x_name, x, prob):
    """Print the peak and the final value of one run."""
    peak = np.argmax(prob)
    print(f"{name}: final probability = {prob[-1]}")
    print(f"{name}: peak probability = {prob[peak]} at {x_name} = {x[peak]:.4f}")


def print_spectrum(name, p_values, n_values, pairs, energy):
    """Print the peak and the totals of one momentum spectrum."""
    peak = np.argmax(n_values)
    print(f"{name}:")
    print(f"  Peak probability       = {n_values[peak]} at p₀ = {p_values[peak]:.4f}")
    print(f"  Pairs per unit length  = {pairs}")
    print(f"  Energy per unit length = {energy}")
    print(f"  Energy per pair        = {energy / pairs}")
