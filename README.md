# Schwinger Pair Production

A strong electric field can pull particle–antiparticle pairs out of the vacuum: the Schwinger effect. This project simulates it for a Dirac fermion in 1+1D, with and without dynamical assistance (DASE: adding a weak, fast pulse), for free and for interacting particles.

- **Continuum:** free fermions in a prescribed, uniform field, with no backreaction. Each momentum mode is a two-level system driven from the vacuum. Its final upper-level probability is the pair probability; summing over modes gives pairs and energy per unit length.
- **Lattice:** the same free fermions and prescribed field, with electrons hopping between sites (Kogut–Susskind staggered fermions), compared with the continuum.
- **Interacting lattice:** the charges now make their own electric field (Gauss's law), which costs energy on each link, so interactions and backreaction are included. Solved by exact diagonalization, in constant fields and pulses, on chains of up to 12 sites.
- **Hartree:** the same interacting lattice, but each electron feels only the average field of all the charges. Cheaper than exact diagonalization, and checked against it on 12 sites.

## Experiments

- **Constant field** (`continuum/constant_field.py`): fitted Schwinger exponent slope −3.142, against −π.
- **Single pulse** (`continuum/single_pulse.py`): pair production against pulse width and momentum; total pairs and energy.
- **DASE** (`continuum/dase.py`): a weak, fast pulse added to a strong, slow one lowers the exponent (within about 5% of theory) and raises total pairs about 3.4 times.
- **Free lattice** (`lattice/free.py`): single pulse and DASE on a lattice. With edge and spacing errors removed, the DASE energy is within 0.6% of the continuum, and Y₂ (second-order response to the weak pulse) within 0.7%.
- **Interacting lattice, constant field** (`lattice/exact_constant_field.py`): exact diagonalization over all arrangements of N/2 electrons on N sites, with field energy (g²a/2)·Σ L². Worked by hand for 4 sites, then any N, then a constant applied field. As g → 0 it recovers the free lattice: cheapest excitation 2.57660 at g = 0.01, against 2.57657.
- **Interacting lattice, threshold** (`lattice/exact_threshold.py`): on a long chain, pairs become favourable once the background field ε passes ½. The full Hamiltonian gives 0.494, and −0.005 with the pair's own field switched off.
- **Interacting lattice, DASE** (`lattice/exact_dase.py`): on 12 sites, the interaction lowers the energy gained from every pulse, and the second-order response Y₂ falls from 0.537 at g = 0 to 0.431 at g = 1. The chain is too short for these to be continuum values.
- **Hartree lattice, DASE** (`hartree/hartree.py`): same 12 sites and pulses. It matches the exact result at g = 0, but underestimates how much the interaction suppresses the energy gained: about 5 times too high at g = 1 for the strong pulse. Y₂ is closer.

  | g | W (Hartree) | W (exact) | Y₂ (Hartree) | Y₂ (exact) |
  |---|---|---|---|---|
  | 0 | 0.172 | 0.172 | 0.537 | 0.537 |
  | 0.5 | 0.155 | 0.113 | 0.521 | 0.533 |
  | 1 | 0.114 | 0.023 | 0.475 | 0.431 |

Results, figures and checks:

- [continuum/CONTINUUM.md](continuum/CONTINUUM.md)
- [lattice/FREE_LATTICE.md](lattice/FREE_LATTICE.md)
- [lattice/INTERACTING_LATTICE.md](lattice/INTERACTING_LATTICE.md)

Figures are in [plots/](plots/) and shared code in [schwinger/](schwinger/).

## Run

Requires NumPy and Matplotlib.

```bash
python continuum/constant_field.py
python continuum/single_pulse.py
python continuum/dase.py
python lattice/free.py               # about 6 minutes
python lattice/exact_constant_field.py
python lattice/exact_single_pulse.py
python lattice/exact_threshold.py
python lattice/exact_dase.py
python hartree/hartree.py
```

## References

**Schwinger effect**
- J. Schwinger, "On Gauge Invariance and Vacuum Polarization," *Phys. Rev.* **82**, 664 (1951). [doi:10.1103/PhysRev.82.664](https://doi.org/10.1103/PhysRev.82.664)
- T. D. Cohen and D. A. McGady, "The Schwinger mechanism revisited," *Phys. Rev. D* **78**, 036008 (2008). [arXiv:0807.1117](https://arxiv.org/abs/0807.1117)
- S. N. Shevchenko, S. Ashhab, and F. Nori, "Landau–Zener–Stückelberg interferometry," *Phys. Rep.* **492**, 1 (2010). [arXiv:0911.1917](https://arxiv.org/abs/0911.1917)

**Dynamical assistance**
- R. Schützhold, H. Gies, and G. Dunne, "Dynamically assisted Schwinger mechanism," *Phys. Rev. Lett.* **101**, 130404 (2008). [arXiv:0807.0754](https://arxiv.org/abs/0807.0754)
- G. Torgrimsson, C. Schneider, J. Oertel, and R. Schützhold, "Dynamically assisted Sauter-Schwinger effect: non-perturbative versus perturbative aspects," *JHEP* **06**, 043 (2017). [arXiv:1703.09203](https://arxiv.org/abs/1703.09203)

**Lattice Schwinger model**
- J. Kogut and L. Susskind, "Hamiltonian formulation of Wilson's lattice gauge theories," *Phys. Rev. D* **11**, 395 (1975). [doi:10.1103/PhysRevD.11.395](https://doi.org/10.1103/PhysRevD.11.395)
- T. Banks, L. Susskind, and J. Kogut, "Strong-coupling calculations of lattice gauge theories: (1+1)-dimensional exercises," *Phys. Rev. D* **13**, 1043 (1976). [doi:10.1103/PhysRevD.13.1043](https://doi.org/10.1103/PhysRevD.13.1043)
- S. Coleman, "More about the massive Schwinger model," *Ann. Phys.* **101**, 239 (1976). [OSTI](https://www.osti.gov/biblio/7241755)
- T. Byrnes, P. Sriganesh, R. J. Bursill, and C. J. Hamer, "Density matrix renormalisation group approach to the massive Schwinger model," *Phys. Rev. D* **66**, 013002 (2002). [arXiv:hep-lat/0202014](https://arxiv.org/abs/hep-lat/0202014)

**Exact real-time dynamics**
- C. Nagele, J. E. Cejudo, T. Byrnes, and M. Kleban, "Flux unwinding in the lattice Schwinger model," *Phys. Rev. D* **99**, 094501 (2019). [doi:10.1103/PhysRevD.99.094501](https://doi.org/10.1103/PhysRevD.99.094501)
- B. Buyens, J. Haegeman, F. Hebenstreit, F. Verstraete, and K. Van Acoleyen, "Real-time simulation of the Schwinger effect with matrix product states," *Phys. Rev. D* **96**, 114501 (2017). [arXiv:1612.00739](https://arxiv.org/abs/1612.00739)
- H. Chen, L. Cheng, and X. Guo, "Digital quantum simulation of nonequilibrium dynamics in the Schwinger model under a strong external electric field" (2026). [arXiv:2607.02894](https://arxiv.org/abs/2607.02894)

**Mean field: Hartree and Hartree–Fock**
- Y. Kluger, J. M. Eisenberg, B. Svetitsky, F. Cooper, and E. Mottola, "Fermion pair production in a strong electric field," *Phys. Rev. D* **45**, 4659 (1992). [doi:10.1103/PhysRevD.45.4659](https://doi.org/10.1103/PhysRevD.45.4659)
- R. Dutta, M. Illa, N. Govind, and K. Kowalski, "Fermionic mean-field dynamics for spin systems beyond free fermions" (2026). [arXiv:2604.02584](https://arxiv.org/abs/2604.02584)
