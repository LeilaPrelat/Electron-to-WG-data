# BEM2D: EELS of the sapphire-supported Si waveguide

The EELS probability per unit path length, Γ(b, ω), of an electron moving parallel to a rectangular
Si waveguide (W = 500 nm, h = 300 nm) on a sapphire substrate was computed with BEM2D, a
boundary-element code for systems with translational invariance.

**BEM2D is private software and is not distributed here. Access must be requested from its authors.**
For that reason the BEM2D input files and run scripts are not included either, and only the
post-processing is kept, to document how the tables in `/data` were obtained from the raw output.
The raw `.dat` files (several GB) are not in the repository.

These results feed:

| Paper figure | Quantity | Final data (in `/data`) |
|---|---|---|
| Fig. 3b | Γ(ω) at b = 50 nm for 80, 90, 100 keV | `Fig3b.txt` |
| Fig. 5b | Γ mapped to the (k_y, ω) plane, one spectrum per electron energy (k_y = ω/v) | `Fig5b.txt.gz` |
| Fig. 5c | peak Γ of modes 1 and 2 vs b, with exponential fit | `Fig5c.txt` |
| Fig. 3d–f | Γ(z, ω) (input of the trajectory integration, see `../trajectory_integration`) | not stored (multi-GB) |

## Setup of the runs

* Si ribbon W = 500 nm, h = 300 nm on a sapphire substrate (ε = 3.13, optical range). The substrate is closed
  by a large arc of length L = 500 nm ("virtual geometry") to mimic an infinite substrate.
* N = 500 boundary points. The electron is at z = h + b, with b = 50 nm for Figs. 3b and 5b.
* Photon energies 0.1–2.5 eV in steps of 0.01 eV (finer steps around each mode for the integration over the peak).
* Electron energies 10–200 keV for the dispersion relation of Fig. 5b.
* Si is a constant ε = 12.25 + i·Im ε, with Im ε = 0.2 (Figs. 3, 5c) or 0.5 (Fig. 5b). The added loss makes the
  virtual geometry converge with a smaller L.

## Files

| File | Purpose |
|---|---|
| `data_modes_SI_in_sapphire.txt` | photon-energy windows of each guided mode (used to choose the energy grid around each peak) |
| `postprocessing/plot_Fig3b_EELS_for_paper_SI_with_sapphire.py` | raw `.dat` → `Fig3b.txt` |
| `postprocessing/plot_Fig5b_EELS_dispersion_relation_interpolation.py` | `Fig5b.txt.gz`: the electron-energy fan of spectra is interpolated onto a regular (k_y, ω) grid |
| `postprocessing/plot_Fig5c_EELS_fitted_exp.py` | `Fig5c.txt`: fits Γ(b) ∝ exp(−2κb) at the peak of each mode |
| `postprocessing/fit_peaks.py` | Lorentzian fit of a peak, used to get its width and integrate the EELS over the mode |

These scripts read raw BEM2D output that is not included, so they cannot be run from this repository.
**The figure scripts in `/figures` plot directly from `/data` and do not need them.**
