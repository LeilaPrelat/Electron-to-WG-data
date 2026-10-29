# Figs. 5-7 (appendix): data, provenance, regeneration

Run from anywhere; outputs (PNG + PDF) go to `figures/output/`. Panels (a) of all three figures are schematics (not generated).

## Fig. 5 (b, c) - guided modes of Si waveguide on sapphire
- Data: `data/Fig5b.txt.gz` (600x600 mesh: k_y, hbar*omega, normalised EELS, sapphire/Si light lines, 100 keV electron line); `data/Fig5c.txt` (EELS vs b for modes 1, 2 at 0.613 / 1.2305 eV, 100 keV, with exponential fit; header holds A_fit and kappa*W).
- Generation: 2D BEM EELS runs (BEM2D, private software; post-processing in `simulations/bem2d/postprocessing/`) on an (energy, electron-energy) grid; log10 spline interpolation in (E, c/v) mapped to k_y = (c/v) E/(hbar c) (panel b); fit Gamma(b) = A exp(-2 kappa b) with curve_fit (panel c). Raw BEM output is not in this repo layout; the tables are the final processed data.
- Plot: `python figures/Fig5_guided_mode_dispersion.py`

## Fig. 6 (b, c) - DC potential, lateral gating
- Data: `data/Fig6b.txt` (b/W and V_DC/(V1-V0) for d/W = 0.2, 1, 2, 3), `data/Fig6c.txt` (x/W, b/W, V_DC/(V1-V0), 200x200 grid).
- Generation: BEM solver `simulations/dc_potential/e.cpp` (W'/W=0.5, h/W=0.5, eps=9, N=200), normalised by phi(side gate)-phi(central wire) at z=1.001h.
- Plot from data: `python figures/Fig6_dc_potential_lateral_gating.py`
- Recompute (compiles with g++, ~20 s; writes to `figures/output/recomputed_data`):
  `python figures/Fig6_dc_potential_lateral_gating.py --recompute`
  Add `--out-data-dir data` to overwrite the tables in `data/`.

## Fig. 7 (b, c) - DC potential, vertical (bottom) gating
- Data: `data/Fig7b.txt` (d/W = 0.2..3 at h/W=0.5), `data/Fig7c.txt` (h/W = 0.2..3 at d/W=0.2); s/W = 0.1, N = 400; potential is -phi_solver (Delta V = 1).
- Generation: `simulations/vertical_gating/dy.cpp` + `d.h`, run as `dy.out h s d N`.
- Plot from data: `python figures/Fig7_dc_potential_vertical_gating.py`
- Recompute: `python figures/Fig7_dc_potential_vertical_gating.py --recompute [--out-data-dir data]`

Recomputed tables for Figs. 6 and 7 were checked to agree with `data/` exactly (max abs difference 0).
