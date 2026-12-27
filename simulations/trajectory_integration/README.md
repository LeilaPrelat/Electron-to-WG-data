# Trajectory integration: from Γ(z, ω) to photons per electron (Fig. 3c–f)

This folder holds the pipeline that turns the local EELS probability Γ(z, ω) (from BEM2D) and the DC
potential U_DC(z) (from `e.cpp`) into the number of photons excited per electron in a guided mode.
It is the heaviest part of the project: the raw intermediate files are several GB and are not in the repository.
The final tables are in `/data` and the figure is made by `figures/Fig3_biased_waveguide_photon_yield.py`.
See also `docs/code_explanation_trajectory_integration.pdf` (slides with the flow chart) and
`docs/Eq_P_integral_over_z.png`.

## Physics in one paragraph

For a grazing electron with incidence angle θ, the out-of-plane motion in the potential
U(z) = U_DC(z) + U_im(z) (U_im = −e²/4γz, PEC image potential) has a turning point z = b given by

    tan²θ = 2 U(b) / (m_e v² γ)                       (paper Eq. eq_bmin)

and the trajectory-integrated loss probability is

    P(ω) = sqrt(2 m_e v² γ) ∫_b^∞ dz Γ(z, ω) / sqrt(U(b) − U(z))      (paper Eq. eels_oblique)

The yield of mode j is N_j = ∫ P(ω) dω over the spectral peak of the mode (a Lorentzian fit gives its width).
The beam-averaged yield is the Gaussian average over θ of N_j[b(θ, V)] (paper Eq. eq:Nbar).

## Pipeline

All scripts expect to run from a working directory that contains `e.out`, `potential_data/`,
`datfiles_EELS_along_z/` and `EELS_integrated/`. Copy the needed files there first.
Compile with `g++ -O2 -o NAME.out NAME.cpp`.

| Stage | What | Code | Output |
|---|---|---|---|
| 0 | Γ(z, ω) with BEM2D (private, not included), for each photon energy around the modes | `../bem2d` (post-processing only) | `datfiles_EELS_along_z/*.dat` |
| 0b | keep only energies with Γ > 0 and write one file per energy | `change_name_positive_eels.sh` (not included) | `datfiles_EELS_along_z/new_files/` |
| 1 | normalised DC potential V(z)/V₀ above the waveguide, then solve the turning-point condition for (V₀, θ) at fixed b, **with image force** | `run_potential_and_find_bmin.sh` → `e.out` (see `../dc_potential`) and `find_V0_theta_for_fixed_b.py` | `potential_data/potential_*.txt`, `potential_data/V0_theta_mrad_sols_for_bmin*.txt`, b(θ, V₀) maps |
| 1b | same **without image force** (dashed curves) | `run_potential_and_find_bmin_no_image_charge.sh`, `find_V0_theta_for_fixed_b_no_image_charge.py` | `..._no_image_charge_...txt` |
| 1c | V₀(θ) curves for several fixed b, with and without image force | `run_diff_potential_and_plot_fixed_b_curves.sh` (potential normalized by V₁ − V₀), `postprocessing/plot_Fig3c_diff_potential_theta_curves_for_fixed_b.py` | `Fig3c_*.txt` |
| 2 | integrate over z for every (V₀, θ) of stage 1 and every energy of the mode (Eq. eels_oblique) | `EELS_integrated_over_z_fixed_mode_SI_NEW.cpp/.h` (with image force), `EELS_integrated_over_z_no_image_charge_SI_NEW.cpp/.h` (without). Run once per mode: `mode` (1 = highest peak) and the other parameters (`Eelectron_keV`, `N`, `bmin_norm_w`, ...) are set at the top of `main()`. | `EELS_integrated/P_integrated_over_z_NEW_*.dat` |
| 3 | integrate over the mode: Lorentzian fit of P(ω) to get the width, then N_j(θ) | `calculate_total_EELS_vs_theta.py`, `fit_peaks.py` | `EELS_integrated/P_integrated_over_z_over_mode*.txt` |
| 4 | plots/tables of N_j(θ): mode 1 and 2 (Fig. 3d), several electron energies (Fig. 3e) | `postprocessing/plot_Fig3d_total_EELS_vs_theta_after_jga.py`, `postprocessing/plot_Fig_3e_EELS_consistent_threshold.py` | `Fig3d.txt`, `Fig3e.txt` |
| 5 | beam averaging at fixed bias V₀ (Fig. 3f): b(θ) curves for fixed V₀, integration with `..._fixed_V0.cpp` (takes the b(θ) file as argument), Gaussian average | `run_plot_fixed_V0_curves.sh`, `plot_b_theta_curves_for_fixed_V0.py`, `EELS_integrated_over_z_fixed_mode_SI_NEW_fixed_V0.cpp`, `EELS_integrated_over_z_no_image_charge_SI_fixed_V0.cpp`, `postprocessing/plot_Fig3f_calculate_total_EELS_vs_theta_fixed_V0.py` | `Fig3f.txt` |

Run order: 0 → 0b → 1 (and 1b) → 2 → 3 → 4, and 5 for the beam average.

## Parameters of the final runs

W = 500 nm, h = 300 nm (h/W = 0.6), W′/W = 0.5, d/W = 0.2, electron on the symmetry plane (x_e = 0),
sapphire DC permittivity 9, N = 400 boundary points for the potential, electron energy 100 keV
(80 and 90 keV for Fig. 3b,e), b = 10, 50, 100 nm for Fig. 3c.

## Notes

* The files in `postprocessing/` are the original analysis scripts, kept for provenance.
  They read the multi-GB intermediate files and are therefore not runnable from a fresh clone.
  Their output, the tables in `/data`, is what the figure script plots.
* `README_sonic_original.txt` is the original note about the cluster ("SONIC") version of the C++ code.
* Early variants of the C++ integration (wrong signs, wrong interpolation, linear-potential approximation,
  exponential fit of Γ(b)) were removed from this folder.
