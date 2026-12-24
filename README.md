# Schwinger Pair Production

A strong enough electric field can pull particle–antiparticle pairs out of empty space. This is the Schwinger effect.

This project simulates Schwinger pair production, with and without dynamical assistance, for a free Dirac fermion in 1+1D. The electric field is classical, spatially uniform and prescribed: backreaction and particle–particle interactions are neglected.

Each momentum mode is treated as a two-level quantum system that starts in the vacuum and is driven by the field. The probability of ending in the upper level is the probability that the mode produced a pair. Summing over modes gives the pairs and energy produced per unit length.

The same physics is then simulated on a lattice, where the electrons hop between sites (Kogut–Susskind staggered fermions), and compared with this continuum result.

## Experiments

- **Constant field** (`constant_field.py`): recovers the Schwinger exponent, with a fitted slope of −3.142 against the predicted −π.
- **Single pulse** (`single_pulse.py`): shows how pair production depends on pulse width and momentum, and gives the total pairs and energy.
- **Dynamically assisted Schwinger effect, DASE** (`assisted_pulse.py`): adds a weak, fast pulse to a strong, slow one. The exponent drops, within about 5% of theory, and the weak pulse raises the total number of pairs about 3.4 times.
- **Lattice** (`lattice.py`): repeats the single pulse and DASE on a lattice. With the edge and spacing errors removed, the DASE energy is within 0.6% of the continuum, and its second-order response to the weak pulse, Y₂, within 0.7%.

All figures are shown and explained in [PLOTS.md](PLOTS.md), and the image files are in [plots/](plots/).

The lattice runs, method and checks are in [LATTICE.md](LATTICE.md).

The code shared by the scripts is in [schwinger/](schwinger/).

## Run

Requires NumPy and Matplotlib.

```bash
python constant_field.py

python single_pulse.py

python assisted_pulse.py

python lattice.py    # takes about 6 minutes
```

## References

**Schwinger effect**
- J. Schwinger, "On Gauge Invariance and Vacuum Polarization," *Phys. Rev.* **82**, 664 (1951). [doi:10.1103/PhysRev.82.664](https://doi.org/10.1103/PhysRev.82.664)
- T. D. Cohen and D. A. McGady, "The Schwinger mechanism revisited," *Phys. Rev. D* **78**, 036008 (2008). [arXiv:0807.1117](https://arxiv.org/abs/0807.1117)
- H. Taya, "Schwinger effect in QCD and nuclear physics" (2026). [arXiv:2603.07847](https://arxiv.org/abs/2603.07847)

**Two-level dynamics and particle number**
- S. N. Shevchenko, S. Ashhab, and F. Nori, "Landau–Zener–Stückelberg interferometry," *Phys. Rep.* **492**, 1 (2010). [arXiv:0911.1917](https://arxiv.org/abs/0911.1917)
- R. Dabrowski and G. V. Dunne, "Super-adiabatic particle number in Schwinger and de Sitter particle production," *Phys. Rev. D* **90**, 025021 (2014). [arXiv:1405.0302](https://arxiv.org/abs/1405.0302)

**Dynamically assisted Schwinger effect**
- R. Schützhold, H. Gies, and G. Dunne, "Dynamically assisted Schwinger mechanism," *Phys. Rev. Lett.* **101**, 130404 (2008). [arXiv:0807.0754](https://arxiv.org/abs/0807.0754)
- M. Orthaber, F. Hebenstreit, and R. Alkofer, "Momentum spectra for dynamically assisted Schwinger pair production," *Phys. Lett. B* **698**, 80 (2011). [arXiv:1102.2182](https://arxiv.org/abs/1102.2182)
- M. F. Linder, C. Schneider, J. Sicking, N. Szpak, and R. Schützhold, "Pulse shape dependence in the dynamically assisted Sauter-Schwinger effect," *Phys. Rev. D* **92**, 085009 (2015). [arXiv:1505.05685](https://arxiv.org/abs/1505.05685)
- G. Torgrimsson, C. Schneider, J. Oertel, and R. Schützhold, "Dynamically assisted Sauter-Schwinger effect: non-perturbative versus perturbative aspects," *JHEP* **06**, 043 (2017). [arXiv:1703.09203](https://arxiv.org/abs/1703.09203)

**Lattice fermions**
- J. Kogut and L. Susskind, "Hamiltonian formulation of Wilson's lattice gauge theories," *Phys. Rev. D* **11**, 395 (1975). [doi:10.1103/PhysRevD.11.395](https://doi.org/10.1103/PhysRevD.11.395)

**Numerical method**
- S. Blanes, F. Casas, J. A. Oteo, and J. Ros, "The Magnus expansion and some of its applications," *Phys. Rep.* **470**, 151 (2009). [arXiv:0810.5488](https://arxiv.org/abs/0810.5488)
