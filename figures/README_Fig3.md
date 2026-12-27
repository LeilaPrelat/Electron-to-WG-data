# Fig. 3 pipeline (biased waveguide, photon yield)

`figures/Fig3_biased_waveguide_photon_yield.py` only **plots** panels b-f from `data/`;
panel (a) is a schematic. Output: one file per panel, `figures/output/Fig3{b,c,d,e,f}.{png,pdf}`
(`--panels b c d e f` selects a subset). The upstream stages below are not re-run by the script.

System: Si waveguide W = 500 nm, h = 300 nm on sapphire (eps = 3.13 optical, 9 DC), side gates
Wp = 250 nm, gap d = 100 nm, electron in the x = 0 plane, 80/90/100 keV, turning point b.

## Panel -> data file

| Panel | Reads | Content |
|---|---|---|
| b | `data/Fig3b.txt` | Gamma(b=50 nm, omega) per unit length, 80/90/100 keV |
| c | `data/Fig3c_b10m.txt`, `Fig3c_b50m.txt`, `Fig3c_b100m.txt` | V1-V0 (no image / image) vs theta at fixed b, 100 keV |
| d | `data/Fig3d.txt` | N1, N2 vs theta, with/without image force, b = 50 nm, 100 keV |
| e | `data/Fig3e.txt` | N1 vs theta for 80/90/100 keV, b = 50 nm |
| f | `data/Fig3f.txt` | max beam-averaged Nbar_1 vs sigma_theta, V1-V0 = 0.1-0.4 V, P_coll <= 1 % |

`Fig3d.txt` was extracted from `EELS_integrated/P_integrated[_no_image_charge]_over_z_over_mode{1,2}_..._bmin0.10.txt`
(100 keV) with the window and threshold mask of the old scripts; its mode-1 image-force column is identical
to the 100 keV column of `Fig3e.txt` (max difference 0, one extra end point at theta = 2.0012 mrad).

## Stages (in order)

Scripts are in `simulations/` .

1. **BEM2D EELS per unit length -> Fig3b.** Computed with BEM2D (private software, not included; the input
   files and run scripts are not in this repository). `simulations/bem2d/` keeps the mode windows
   (`data_modes_SI_in_sapphire.txt`), the Lorentzian fit (`fit_peaks.py`) and the script that builds the Fig3b table:
   `simulations/bem2d/postprocessing/plot_Fig3b_EELS_for_paper_SI_with_sapphire.py`. Per-energy spectra are split
   with a small helper script (`change_name_positive_eels.sh`, not included) for stage 4.
2. **DC potential.** `simulations/dc_potential/e.cpp` (+ `e.h`, `jga.h`, `qfint.h`, `rmatrix.h`):
   boundary-element potential of PEC waveguide + gates on eps = 9 sapphire. Compile `g++ -o e.out e.cpp`; the
   `run_potential_and_*.sh` scripts call `e.out` and normalise to V0, writing
   `potential_data/potential_wp0.5_d0.2_h0.6_N400_xe0.0.txt` (z/W, V/V0).
3. **Turning point b(theta, V0), with/without image force (Fig3c).** Energy conservation (Eq. 9 + PEC image
   potential): `trajectory_integration/find_V0_theta_for_fixed_b.py` and `find_V0_theta_for_fixed_b_no_image_charge.py`
   (V0(theta) solutions for b = 50 nm, written to `potential_data/V0_theta_mrad_sols_*`, driven by
   `run_potential_and_find_bmin.sh` / `run_potential_and_find_bmin_no_image_charge.sh`);
   curves at fixed b: `run_diff_potential_and_plot_fixed_b_curves.sh` ->
   `postprocessing/plot_Fig3c_diff_potential_theta_curves_for_fixed_b.py` (Fig3c_b*.txt).
   For fixed V0 (panel f): `run_plot_fixed_V0_curves.sh` -> `plot_b_theta_curves_for_fixed_V0.py`
   (b(theta) at V0 = 0.1-0.4 V, also theta_c, b_th).
4. **C++ integration over z (Eq. eels_oblique).** `trajectory_integration/EELS_integrated_over_z_fixed_mode_SI_NEW.{h,cpp}`
   (image force) and `EELS_integrated_over_z_no_image_charge_SI_NEW.{h,cpp}` (no image force): integrate
   Gamma(b(z), omega) along the classical trajectory for every (theta, V0) of stage 3 and for the energies
   inside each mode peak; `jga.h`, `spline.h`, `complex.h` are helpers. 4b: `..._SI_NEW_fixed_V0.cpp` and
   `..._no_image_charge_SI_fixed_V0.cpp` do the same at fixed V0 (index files `index_P_integrated_over_z_NEW_fixed_V0_V0*V_...txt`).
5. **Integration over the mode width (Fig3d, Fig3e).** `trajectory_integration/calculate_total_EELS_vs_theta.py`
   (+ `fit_peaks.py`): Lorentzian fit of P(omega) for each (theta, V0), N_j = pi A gamma; writes
   `EELS_integrated/P_integrated[_no_image_charge]_over_z_over_mode{j}_..._bmin0.10.txt`
   (V0, theta, N_j). Plot/export: `postprocessing/plot_Fig3d_total_EELS_vs_theta_after_jga.py` (Fig3d) and
   `postprocessing/plot_Fig_3e_EELS_consistent_threshold.py` (Fig3e.txt, threshold mask b > b_th).
6. **Beam averaging (Fig3f).** `postprocessing/plot_Fig3f_calculate_total_EELS_vs_theta_fixed_V0.py`: same
   Lorentzian integral on the fixed-V0 runs (4b), then Gaussian average over theta (Eqs. eq:Nbar, eq:Pcoll) and
   maximisation of theta_bar subject to P_coll <= 1 % (theta_bar = theta_c - 2.33 sigma); exports `Fig3f.txt`.
   `gaussian_average()` / `best_nbar()` in the figure script reproduce this step.

Order: 1 and 2 (independent) -> 3 -> 4 (needs 1 and 2 and 3) -> 5 -> (4b -> 6). Mode-1/2 energy windows are
taken from `data_modes_SI_in_sapphire.txt` (stage 1).

## Check of the averaging step

`python figures/Fig3_biased_waveguide_photon_yield.py --check-f <dir>` with `<dir>` = the old
`beam_averaging/` (raw intermediate files, not in the repo) (files `N_fixed_V0*V_mode1_*.txt`, single-trajectory
yields at fixed V0, not part of `data/`) rebuilds `Fig3f.txt` from N_j(theta); agreement is ~1e-11 relative.
