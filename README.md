# Electron coupling to waveguided modes: code and data for the paper

Code and data behind the figures of

> L. Prelat, S. Abdullah, C. Velasco, F. J. García de Abajo,
> *Order-unity free-electron coupling to guided optical modes in the multiphoton regime*,
> Phys. Rev. B (accepted), https://doi.org/10.1103/hs7j-cnf9. Equation labels quoted in the code (e.g. `eels_oblique`) refer to the manuscript.

The paper shows theoretically that electrostatic steering of a grazing electron beam gives it a tunable
turning point near a biased Si waveguide. This raises the number of photons emitted into guided modes to
about 20 per electron for a single trajectory, and to 2–4 per electron when the beam's angular spread is included.

## Quick start

```bash
pip install -r requirements.txt          # numpy, scipy, matplotlib
python figures/Fig1_planar_waveguide_EELS.py   # any figure script, from any directory
```

Every script in `figures/` runs in seconds and writes PNG and PDF files to `figures/output/`.
By default they plot from the tables in `data/`. Several can also recompute those tables (`--recompute`), see below.
Schematics (panels a, and Fig. 8) are not generated.

## Figure → script → data

| Figure | Script | Data read (`data/`) | Recompute? |
|---|---|---|---|
| 1 b–e: EELS of a planar Si slab, parallel trajectory | `figures/Fig1_planar_waveguide_EELS.py` | `Fig1b,c,d.txt.gz`, `Fig1e.txt` | `--recompute` (~5 min) |
| 2 b–d: trajectory-integrated EELS, uniform DC field | `figures/Fig2_trajectory_integrated_EELS.py` | `Fig2b,c,d.txt` | `--recompute` (~2 h, `--stride N` for a coarse test) |
| 3 b–f: biased 1D waveguide, photon yield, angular spread | `figures/Fig3_biased_waveguide_photon_yield.py` | `Fig3b,c_*,d,e,f.txt` | no (heavy pipeline, see `figures/README_Fig3.md`) |
| 4 a,b: image potential and threshold distance | `figures/Fig4_image_potential_threshold.py` | `Fig4a,b.txt` | `--recompute` (a: 25 s, b: ~17 min) |
| 5 b,c: guided-mode dispersion and decay in b | `figures/Fig5_guided_mode_dispersion.py` | `Fig5b.txt.gz`, `Fig5c.txt` | no (BEM2D output, see `simulations/bem2d`) |
| 6 b,c: DC potential, lateral gating | `figures/Fig6_dc_potential_lateral_gating.py` | `Fig6b,c.txt` | `--recompute` (~20 s, compiles C++) |
| 7 b,c: DC potential, vertical gating | `figures/Fig7_dc_potential_vertical_gating.py` | `Fig7b,c.txt` | `--recompute` (compiles C++) |

Details on the more involved figures: `figures/README_Fig3.md` (Fig. 3) and `figures/README_Fig5_7.md` (Figs. 5–7).
`--recompute` writes into `data/` only when asked (`--out-data-dir`), see each script's docstring.

## Fig. 3(f): mixed Poissonian photon-number statistics

`figures/Fig3_biased_waveguide_photon_yield_mixed_poisson.py` extends the Fig. 3 script
to calculate the probability of generating three or more photons in mode 1, averaging
the Poissonian probability of each individual trajectory over the Gaussian angular
distribution (rather than evaluating a Poisson distribution at the mean photon yield).
It uses the same mean-angle optimization and 1% collision constraint as Fig. 3(f).

```bash
python figures/Fig3_biased_waveguide_photon_yield_mixed_poisson.py --mixed-poisson /path/to/trajectory_data/
```

The directory must contain the four fixed-bias trajectory-yield files
`N_fixed_V0*V_mode1_*.txt` (0.1, 0.2, 0.3 and 0.4 V), from the upstream pipeline.
`Fig3f.txt` alone is insufficient because it contains only the averaged yields.
The default angular spread is 0.02 mrad (change it with `--sigma`, in mrad).

The script prints the probabilities for each voltage and their minimum-to-maximum
range in the terminal, and saves them in
`figures/output/Fig3f_mixed_poisson_sigma_0.02_mrad.txt` (column 7, `P_mix_ge3`).
The resulting table, with the values quoted in the paper, is included as
`data/Fig3f_mixed_poisson_sigma_0.02_mrad.txt`.
Column 8 (`P_Poisson_at_mean_ge3`) is included for comparison only.
No figures are regenerated in this mode unless `--panels` is specified.

## Repository layout

```
data/            final tables plotted in the paper (one text file per panel, column meanings in the headers)
  permittivities/   n, k and ε(ω) of Si (refractiveindex.info)
src/             shared physics code
  EELS.py            EELS per unit path length of a slab (paper Eqs. eels_a/b_plane), Fresnel coefficients
  image_force.py     image force/potential of a moving electron, threshold distance b_th (Fig. 4)
  permittivity_epsilon.py   ε(ω) of Si, Ge with optional extra loss
  global_constants.py       ħ, c, α, m_e c²
figures/         one script per paper figure, plus the READMEs of the complex ones
  output/            the resulting plots (PNG and PDF)
simulations/     the heavy upstream calculations (C++, shell drivers, BEM2D post-processing). Each folder has a README.
  bem2d/               post-processing of the BEM2D EELS of the sapphire-supported Si waveguide (Figs. 3b, 5)
  dc_potential/        DC potential of the laterally gated waveguide, C++ (Fig. 6; input of Fig. 3)
  vertical_gating/     DC potential with a bottom gate, C++ (Fig. 7)
  trajectory_integration/   turning point b(θ, V), integration of Γ over the trajectory, mode yields,
                            beam averaging (Fig. 3c–f)
docs/            extra notes: code-flow slides, key equations as images
```

## Physical conventions

* The local-response EELS probability per unit path length Γ(b, ω) is computed analytically for a slab
  (Figs. 1, 2, 4) and with a boundary-element method for the 1D Si waveguide on sapphire (Figs. 3, 5).
* The electron trajectory is bent by a DC potential U_DC(z) and the image potential U_im = −e²/(4γz).
  The turning point `b` satisfies tan²θ = 2U(b)/(m_e v² γ), and P(ω) = √(2 m_e v² γ) ∫_b^∞ Γ(z, ω)/√(U(b) − U(z)) dz.
* Photon yield of a mode = ∫ P(ω) dω over its spectral peak; the beam average is a Gaussian average over the incidence angle.
* Lengths in nm or µm as stated in each file header. Si permittivity: tabulated data plus an extra
  loss δ, as noted in each script.

## What is not in the repository

The raw outputs of the BEM2D runs and of the C++ trajectory integration are several GB and are not versioned.
The figure data derived from them are in `data/`. `simulations/*/README.md` explain how to regenerate the raw outputs.
**BEM2D is private software.** The solver used for Figs. 3b and 5 is not distributed with this repository, and neither are its input files and run scripts. Access to the solver must be requested from its authors. `simulations/bem2d` keeps only the post-processing scripts that turned its raw output into the tables in `data/`. The figures themselves do not need BEM2D, since they plot from those tables.

## Citation

If you use this code or data, please cite

```bibtex
@article{Prelat_order_unity_coupling,
  author = {Prelat, L. and Abdullah, S. and Velasco, C. and Garc{\'\i}a de Abajo, F. J.},
  title  = {Order-unity free-electron coupling to guided optical modes in the multiphoton regime},
  journal = {Phys. Rev. B},
  year   = {2026},
  doi    = {10.1103/hs7j-cnf9}
}
```

(see also `CITATION.cff`). Volume and article number will be added once the paper is published.

## License

The code and data in this repository are released under the MIT License, see `LICENSE`.
BEM2D, which is not part of this repository, is private software with its own terms.
