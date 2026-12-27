#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Plot b(theta) curves for several FIXED external voltages V0 and fixed electron energy.

Companion of plot_Fig3c_diff_potential_theta_curves_for_fixed_b.py (Fig. 3c). Fig. 3c fixes b and
gives V0(theta). Here V0 is fixed, and every incidence angle theta in the beam
maps to its own turning point b(theta). The turning-point condition is the same:

    C0 * beta^2 * sin(theta)^2 = U(b) = -V0 * V_norm(z*) - phi_image(b)
    z* = h/W + b/W,   phi_image(b) = e^2/(4 gamma b)   (0 for "no image charge")

As in Fig. 3c there is no root finding: U(b) is evaluated on a dense b grid on
the outer branch b > b_th, theta(b) follows explicitly, and the curve is then
interpolated onto the same uniform theta grid used for Figs. 3c,d.

    b_th    : position of the maximum of U(b) (barrier created by the image force)
    theta_c : C0 beta^2 sin^2(theta_c) = U(b_th). For theta > theta_c the
              electron clears the barrier and hits the waveguide (no b exists).

Usage:
  python3 plot_b_theta_curves_for_fixed_V0.py w wp_norm_w d_norm_w h_norm_w x0_norm_w Ee_electron_keV V0_values [b_ref_nm]

  V0_values : '0.05,0.1,0.2,0.5'          fixed voltages in V, or
              'theta:0.6,1.0,1.5,2.0'      V0 chosen with the Fig. 3c formula so that
                                           the central ray with each angle has b = b_ref
                                           (the operating points of Fig. 3d)
  b_ref_nm  : reference distance, marked in the plot and used by 'theta:' (default 50)

Example:
  python3 plot_b_theta_curves_for_fixed_V0.py 500 0.5 0.2 0.6 0.0 100 '0.2'
  python3 plot_b_theta_curves_for_fixed_V0.py 500 0.5 0.2 0.6 0.0 100 'theta:0.6,1.0,1.5,2.0' 50

Status codes in the output tables:
  0 = turning point found
  1 = theta > theta_c: electron hits the waveguide (no image charge: turning
      point would lie below the lowest tabulated height)
  2 = theta below the branch: turning point lies above the top of the potential table
"""

import os
import sys
import warnings
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar


def parse_values(text):
    """Accept strings like '0.05,0.1,0.2' or '0.05 0.1 0.2'."""
    text = text.replace(",", " ")
    vals = [float(x) for x in text.split() if x.strip()]
    if not vals:
        raise ValueError("No values were provided.")
    return vals


def main():
    # --------------------------------------------------------
    # Command-line arguments (same order as the Fig. 3c scripts)
    # --------------------------------------------------------
    if len(sys.argv) not in (8, 9):
        print(__doc__)
        sys.exit(1)

    w = float(sys.argv[1])                       # nm
    wp_norm_w = float(sys.argv[2])
    d_norm_w = float(sys.argv[3])
    h_norm_w = float(sys.argv[4])
    x0_norm_w = float(sys.argv[5])
    Ee_electron_keV = float(sys.argv[6])
    V0_arg = sys.argv[7].strip()
    b_ref_nm = float(sys.argv[8]) if len(sys.argv) == 9 else 50.0

    # --------------------------------------------------------
    # Paths and potential filename. Must match the .sh script.
    # --------------------------------------------------------
    path_basic = os.getcwd()
    path_data = os.path.join(path_basic, "potential_data")
    if not os.path.isdir(path_data):
        print(f"Error: directory '{path_data}' not found.")
        sys.exit(1)

    Np = 400
    filename_potential = "potential_wp%.1f_d%.1f_h%.1f_N%i_xe%.1f.txt" % (
        wp_norm_w, d_norm_w, h_norm_w, Np, x0_norm_w
    )
    full_path_potential = os.path.join(path_data, filename_potential)
    if not os.path.isfile(full_path_potential):
        print(f"Error: potential file '{full_path_potential}' not found.")
        sys.exit(1)

    # --------------------------------------------------------
    # Load normalized potential and build spline (no extrapolation)
    # --------------------------------------------------------
    tabla_sh = np.loadtxt(full_path_potential, skiprows=1, delimiter=" ")
    tabla_sh = tabla_sh[np.argsort(tabla_sh[:, 0])]
    list_z_norm_w_sh, listV_normV0_sh = tabla_sh.T
    z_min = float(np.min(list_z_norm_w_sh))
    z_max = float(np.max(list_z_norm_w_sh))
    V_interp = CubicSpline(list_z_norm_w_sh, listV_normV0_sh, extrapolate=False)

    b_table_lo = max((z_min - h_norm_w) * w, 1e-4)   # nm, avoid b = 0 (image term)
    b_table_hi = (z_max - h_norm_w) * w              # nm
    if b_table_hi <= b_table_lo:
        print("Error: the potential table does not extend above the waveguide top.")
        sys.exit(1)

    # --------------------------------------------------------
    # Relativistic constants (identical to the Fig. 3c scripts)
    # --------------------------------------------------------
    me_c2_eV = 510998.95069
    Ee_electron = Ee_electron_keV * 1e3
    beta = np.sqrt(1.0 - (1.0 + Ee_electron / me_c2_eV) ** -2)
    gamma_e = 1.0 / np.sqrt(1.0 - beta**2)
    C0 = me_c2_eV * gamma_e / 2.0
    e_over_4pi_eps0_V_nm = 1.439964547

    def phi_image(b_nm):
        return e_over_4pi_eps0_V_nm / (4 * gamma_e * b_nm)

    def U_of_b(b_nm, V0, image):
        """Normal-energy barrier in eV; the turning point satisfies
        C0 beta^2 sin^2(theta) = U(b), exactly as in Fig. 3c."""
        U = -V0 * V_interp(h_norm_w + np.asarray(b_nm) / w)
        return U - phi_image(b_nm) if image else U

    def theta_mrad_of_U(U):
        return 1e3 * np.arcsin(np.sqrt(np.clip(U / (C0 * beta**2), 0.0, 1.0)))

    # --------------------------------------------------------
    # Fixed voltages: explicit, or from the Fig. 3c formula at b_ref
    # --------------------------------------------------------
    z_ref = h_norm_w + b_ref_nm / w
    if V0_arg.lower().startswith("theta:"):
        theta_bar_list = parse_values(V0_arg[6:])
        if not (z_min <= z_ref <= z_max):
            print(f"Error: b_ref = {b_ref_nm:g} nm is outside the potential table.")
            sys.exit(1)
        V_norm_ref = float(V_interp(z_ref))
        if V_norm_ref >= 0:
            print(f"Error: V_norm(z_ref) = {V_norm_ref:.6g} is not negative.")
            sys.exit(1)
        # same expression as V0_with_image in plot_Fig3c_diff_potential_theta_curves_for_fixed_b.py
        V0_values = [-(C0 * beta**2 * np.sin(t * 1e-3) ** 2 + phi_image(b_ref_nm)) / V_norm_ref
                     for t in theta_bar_list]
        for t, V in zip(theta_bar_list, V0_values):
            print(f"theta_bar = {t:g} mrad  ->  V0 = {V:.6g} V  (b = {b_ref_nm:g} nm on the Fig. 3c curve)")
    else:
        V0_values = parse_values(V0_arg)
    if any(V <= 0 for V in V0_values):
        print("Error: V0 values must be positive.")
        sys.exit(1)

    # --------------------------------------------------------
    # Outer branch b > b_th with explicit theta(b)
    # --------------------------------------------------------
    def outer_branch(V0, image, n_scan=200001, n_branch=4000):
        b_scan = np.linspace(b_table_lo, b_table_hi, n_scan)
        U_scan = U_of_b(b_scan, V0, image)
        i = int(np.nanargmax(U_scan))
        if i == n_scan - 1:
            raise ValueError(f"V0 = {V0:g} V: U(b) is largest at the top of the table "
                             "(potential not repulsive above the waveguide).")
        if i > 0:
            res = minimize_scalar(lambda x: -U_of_b(x, V0, image),
                                  bounds=(b_scan[i - 1], b_scan[i + 1]),
                                  method="bounded", options={"xatol": 1e-8})
            b_th, U_max = float(res.x), float(-res.fun)
        else:
            b_th, U_max = float(b_scan[0]), float(U_scan[0])
            if image:
                warnings.warn(f"V0 = {V0:g} V: barrier maximum at the lowest tabulated "
                              f"height (b = {b_th:.3g} nm); extend the table toward the surface.")
        # theta(b) is single valued only if U decreases monotonically above b_th
        if np.any(np.diff(U_scan[i + 1:]) > 1e-12 * abs(U_max)):
            raise ValueError(f"V0 = {V0:g} V: U(b) is not monotonic above b_th, so "
                             "b(theta) is multivalued; use the outermost-root solver.")
        b_br = b_th + np.concatenate(([0.0], np.geomspace(1e-4, b_table_hi - b_th, n_branch)))
        b_br = b_br[b_br <= b_table_hi]
        U_br = U_of_b(b_br, V0, image)
        U_br[0] = U_max
        keep = U_br > 0
        b_br, U_br = b_br[keep], U_br[keep]
        th_br = theta_mrad_of_U(U_br)               # decreasing with b
        return dict(b=b_br, theta=th_br, b_th=b_th, U_max=U_max,
                    theta_c=float(theta_mrad_of_U(U_max)), theta_low=float(th_br[-1]))

    def b_on_grid(br, theta_grid):
        b = np.interp(theta_grid, br["theta"][::-1], br["b"][::-1],
                      left=np.nan, right=np.nan)
        status = np.zeros(theta_grid.size, dtype=int)
        status[theta_grid > br["theta_c"]] = 1
        status[theta_grid < br["theta_low"]] = 2
        b[status != 0] = np.nan
        return b, status

    def theta_at_b(br, b_nm):
        if not (br["b"][0] <= b_nm <= br["b"][-1]):
            return np.nan
        return float(np.interp(b_nm, br["b"], br["theta"]))

    # --------------------------------------------------------
    # Plot settings (same as Fig. 3c scripts); theta grid of Figs. 3c,d
    # --------------------------------------------------------
    theta_min_mrad, theta_max_mrad = 0.1, 4.0
    theta_mrad = np.linspace(theta_min_mrad, theta_max_mrad, 1000)

    tamfig = [3.35, 3]
    tamletra = 14
    tamletra = 10
    tamnum = tamletra
    tamlegend = tamletra
    labelpady = 2
    labelpadx = 3
    pad = 3
    dpi = 500

    label_txt = "_wp%.2f_h%.2f_d%.2f_xe%.1f" % (wp_norm_w, h_norm_w, d_norm_w, x0_norm_w)
    label_Ee = "_Ee%ikeV" % Ee_electron_keV

    fig, ax = plt.subplots(figsize=tamfig)

    combined_columns = [theta_mrad]
    combined_header = ["theta_mrad"]

    for V0 in V0_values:
        try:
            br_im = outer_branch(V0, image=True)
            br_no = outer_branch(V0, image=False)
        except ValueError as err:
            print(f"Warning: skipping V0 = {V0:g} V. {err}")
            continue

        b_im, st_im = b_on_grid(br_im, theta_mrad)
        b_no, st_no = b_on_grid(br_no, theta_mrad)
        th_ref_im, th_ref_no = theta_at_b(br_im, b_ref_nm), theta_at_b(br_no, b_ref_nm)

        print(f"V0 = {V0:g} V: b_th = {br_im['b_th']:.3f} nm, theta_c = {br_im['theta_c']:.4f} mrad; "
              f"b = {b_ref_nm:g} nm at theta = {th_ref_im:.4f} mrad "
              f"(no image charge: {th_ref_no:.4f} mrad)")

        # Dashed no-image curve first, then the solid image-force curve in the same color
        no_im_line, = ax.plot(theta_mrad, b_no, linestyle="--", linewidth=1.5)
        ax.plot(theta_mrad, b_im, linestyle="-", linewidth=1.5,
                color=no_im_line.get_color(), label=rf"$V_0 = {V0:.3g}$ V")
        ax.plot(br_im["theta_c"], br_im["b_th"], "o", ms=3, color=no_im_line.get_color())

        # One file per V0
        curve_table = np.column_stack([theta_mrad, b_im, b_no, st_im, st_no])
        curve_filename = (f"b_theta_curve_with_and_without_image_force_for_V0{V0:.6g}V"
                          + label_Ee + label_txt + ".txt")
        np.savetxt(
            os.path.join(path_data, curve_filename), curve_table,
            fmt=["%.10f", "%.10f", "%.10f", "%d", "%d"], delimiter="\t",
            header=(
                "theta_mrad\tb_with_image_nm\tb_no_image_nm\tstatus_with_image\tstatus_no_image\n"
                f"V0 = {V0:.10g} V, Ee = {Ee_electron_keV:g} keV, W = {w:g} nm\n"
                f"with image: b_th = {br_im['b_th']:.10g} nm, theta_c = {br_im['theta_c']:.10g} mrad, "
                f"U_max = {br_im['U_max']:.10g} eV\n"
                f"no image:   b_min = {br_no['b_th']:.10g} nm, theta_c = {br_no['theta_c']:.10g} mrad\n"
                f"b = {b_ref_nm:g} nm at theta = {th_ref_im:.10g} mrad (no image: {th_ref_no:.10g} mrad)\n"
                "status: 0 = turning point, 1 = theta > theta_c (collision), "
                "2 = turning point above potential table"
            ),
        )
        print(f"Saved {curve_filename}")

        combined_columns.extend([b_im, b_no])
        combined_header.extend([f"b_with_image_nm_for_V0_{V0:.6g}_V",
                                f"b_no_image_nm_for_V0_{V0:.6g}_V"])

    if len(combined_columns) == 1:
        print("Error: no valid V0 curves were produced.")
        sys.exit(1)

    ax.plot([], [], color="black", linestyle="--", linewidth=1.5, label="no image charge")
    ax.axhline(b_ref_nm, color="gray", linestyle=":", linewidth=1)

    combined_table = np.column_stack(combined_columns)
    combined_filename = "b_theta_curves_fixed_V0" + label_Ee + label_txt + ".txt"
    np.savetxt(os.path.join(path_data, combined_filename), combined_table,
               fmt="%.10f", delimiter="\t", header="\t".join(combined_header))
    print(f"Saved {combined_filename}")

    ax.set_xlabel(r"Incident angle $\theta$ (mrad)", fontsize=tamletra, labelpad=labelpadx)
    ax.set_ylabel(r"Turning point $b$ (nm)", fontsize=tamletra, labelpad=labelpady)
    ax.tick_params(labelsize=tamnum, length=2, width=1, direction="in", which="both", pad=pad)
    ax.set_xlim(0, 2.2)
    ax.set_xticks([0, 0.5, 1, 1.5, 2])
    ax.set_ylim(0, 6 * b_ref_nm)
    ax.legend(loc="best", markerscale=2, fontsize=tamlegend, frameon=0,
              handletextpad=0.2, handlelength=1)

    fig.tight_layout()
    fig_base = "b_theta_curves_fixed_V0" + label_Ee + label_txt
    fig.savefig(os.path.join(path_data, fig_base + ".png"), format="png",
                bbox_inches="tight", pad_inches=0.03, dpi=dpi)
    fig.savefig(os.path.join(path_data, fig_base + ".pdf"), format="pdf",
                bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)

    print(f"Figure saved as potential_data/{fig_base}.png and .pdf")
    print("Done.")


if __name__ == "__main__":
    main()
