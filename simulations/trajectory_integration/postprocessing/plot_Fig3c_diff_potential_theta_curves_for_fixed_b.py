#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Plot V0(theta) curves for several fixed electron-surface distances b.

This replaces the b(V0, theta) colormap with curves of constant b.
For each requested b_nm, the script uses

    V0(theta; b) = - C0 * beta^2 * sin(theta)^2 / V_norm(z*)
    z* = h/W + b/W

where V_norm(z) = V(z)/V0 is read from potential_data/.
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline


def parse_b_values_nm(text):
    """Accept strings like '10,30,50,100' or '10 30 50 100'."""
    text = text.replace(",", " ")
    vals = [float(x) for x in text.split() if x.strip()]
    if not vals:
        raise ValueError("No b values were provided.")
    return vals


def main():
    # --------------------------------------------------------
    # Command-line arguments from the .sh script
    # --------------------------------------------------------
    if len(sys.argv) != 8:
        print(
            "Usage:\n"
            "  python3 plot_Fig3c_diff_potential_theta_curves_for_fixed_b.py "
            "w wp_norm_w d_norm_w h_norm_w x0_norm_w Ee_electron_keV b_values_nm\n\n"
            "Example:\n"
            "  python3 plot_Fig3c_diff_potential_theta_curves_for_fixed_b.py "
            "500 0.5 0.2 0.6 0.0 100 '10,30,50,100'"
        )
        sys.exit(1)

    w = float(sys.argv[1])                       # nm
    wp_norm_w = float(sys.argv[2])
    d_norm_w = float(sys.argv[3])
    h_norm_w = float(sys.argv[4])
    x0_norm_w = float(sys.argv[5])
    Ee_electron_keV = float(sys.argv[6])
    b_values_nm = parse_b_values_nm(sys.argv[7]) # nm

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
    # Load normalized potential and build spline
    # --------------------------------------------------------
    tabla_sh = np.loadtxt(full_path_potential, skiprows=1, delimiter=" ")
    list_z_norm_w_sh, listV_normV0_sh = tabla_sh.T
    z_min = float(np.min(list_z_norm_w_sh))
    z_max = float(np.max(list_z_norm_w_sh))
    V_interp = CubicSpline(list_z_norm_w_sh, listV_normV0_sh)

    # --------------------------------------------------------
    # Relativistic constants
    # --------------------------------------------------------
    me_c2_eV = 510998.95069
    Ee_electron = Ee_electron_keV * 1e3
    beta = np.sqrt(1.0 - (1.0 + Ee_electron / me_c2_eV) ** -2)
    gamma_e = 1.0 / np.sqrt(1.0 - beta**2)
    C0 = me_c2_eV * gamma_e / 2.0

    # --------------------------------------------------------
    # Plot settings
    # --------------------------------------------------------
    theta_min_mrad, theta_max_mrad = 0.1, 4.0
    theta_mrad = np.linspace(theta_min_mrad, theta_max_mrad, 1000)
    theta_rad = theta_mrad * 1e-3
    
    tamfig = [3.35, 3]
    tamletra = 14
    tamnum = tamletra
    tamlegend = tamletra
    labelpady = 2
    labelpadx = 3
    pad = 3
    dpi = 500

    label_txt = "_wp%.2f_h%.2f_d%.2f_xe%.1f" % (
        wp_norm_w, h_norm_w, d_norm_w, x0_norm_w
    )
    label_Ee = "_Ee%ikeV" % Ee_electron_keV

    fig, ax = plt.subplots(figsize=tamfig)

    # Save all curves in one combined table as well.
    combined_columns = [theta_mrad]
    combined_header = [
        "Fig. 3(c): Gate-voltage difference versus incident angle at fixed b.",
        "Column 1: Incident angle theta [mrad].",
        f"Electron kinetic energy = {Ee_electron_keV:g} keV; W = {w:g} nm; "
        f"h/W = {h_norm_w:g}; wp/W = {wp_norm_w:g}; d/W = {d_norm_w:g}; "
        f"x_e/W = {x0_norm_w:g}.",
        "All curves use the same angle grid; no interpolation is applied.",
    ]
    combined_labels = ["theta[mrad]"]

    for b_nm in b_values_nm:
        b_norm_w = b_nm / w
        z_star_norm_w = h_norm_w + b_norm_w

        if not (z_min <= z_star_norm_w <= z_max):
            print(
                f"Warning: skipping b = {b_nm:g} nm because z* = {z_star_norm_w:.6g} "
                f"is outside potential range [{z_min:.6g}, {z_max:.6g}]."
            )
            continue

        V_norm_at_zstar = float(V_interp(z_star_norm_w))
        if V_norm_at_zstar >= 0:
            print(
                f"Warning: skipping b = {b_nm:g} nm because V_norm(z*) = "
                f"{V_norm_at_zstar:.6g} is not negative."
            )
            continue

        gamma_e = 1/np.sqrt(1-beta**2)
        e_over_4pi_eps0_V_nm = 1.439964547
        phi_image = e_over_4pi_eps0_V_nm/(4*gamma_e*b_nm)
        V0_no_image = -C0 * beta**2 * np.sin(theta_rad) ** 2 / V_norm_at_zstar ## no image charge
        V0_with_image = -(C0 * beta**2 * np.sin(theta_rad) ** 2 + phi_image)/ V_norm_at_zstar ## no image charge

        #ax.plot(V0_curve, theta_mrad, linewidth=1.5, label=rf"$b = {b_nm:g}\,\mathrm{{nm}}$")

        # First draw dashed no-image curve. Then reuse exactly the same color
        # for the solid image-force curve corresponding to the same b.
        no_im_line, = ax.plot(
            V0_no_image,
            theta_mrad,
            linestyle="--",
            linewidth=1.5
        )
        
        ax.plot(
        V0_with_image,
        theta_mrad,
        linestyle="-",
        linewidth=1.5,
        color=no_im_line.get_color(),
        label=rf"$b = {b_nm:g}\,\mathrm{{nm}}$"
    )
     
        

        
        # Save one file per b.
 
        curve_table = np.column_stack([V0_no_image, V0_with_image, theta_mrad])
        curve_filename = (
            f"V0_theta_mrad_curve_with_and_without_image_force_for_b{b_nm:g}nm"
            + label_Ee + label_txt + ".txt"
        )
        np.savetxt(
            os.path.join(path_data, curve_filename),
            curve_table,
            fmt="%.10f",
            delimiter="\t",
            header=(
                "Column 1: Gate-voltage difference V1-V0 without image force [V].\n"
                "Column 2: Gate-voltage difference V1-V0 with image force [V].\n"
                "Column 3: Incident angle theta [mrad].\n"
                f"b_nm = {b_nm:g}, b/W = {b_norm_w:.10g}, "
                f"z*/W = {z_star_norm_w:.10g}, V_norm(z*) = {V_norm_at_zstar:.10g}"
            ),
        )
        print(f"Saved {curve_filename}")

        combined_columns.extend([V0_no_image, V0_with_image])
        first_voltage_column = len(combined_columns) - 1
        combined_header.extend([
            f"Column {first_voltage_column}: Gate-voltage difference V1-V0 "
            f"without image force [V] for b = {b_nm:g} nm (dashed curve).",
            f"Column {first_voltage_column + 1}: Gate-voltage difference V1-V0 "
            f"with image force [V] for b = {b_nm:g} nm (solid curve).",
        ])
        combined_labels.extend([
            f"Voltage_no_image_b{b_nm:g}nm[V]",
            f"Voltage_with_image_b{b_nm:g}nm[V]",
        ])

    if len(combined_columns) == 1:
        print("Error: no valid b curves were produced.")
        sys.exit(1)

    ax.plot([],[],color = "black" ,linestyle="--",
    linewidth=1.5,label = "no image force")
    
    combined_table = np.column_stack(combined_columns)
    combined_filename = "Fig3c_voltage_vs_theta_W%gnm" % w + label_Ee + label_txt + ".txt"
    np.savetxt(
        os.path.join(path_data, combined_filename),
        combined_table,
        fmt="%.10f",
        delimiter="\t",
        header="\n".join(combined_header + ["\t".join(combined_labels)]),
    )
    print(f"Saved {combined_filename}")

    ax.set_xlabel(r"$V_1-V_0$ (V)", fontsize=tamletra, labelpad=labelpadx)
    ax.set_ylabel(r"Incident angle $\theta$ (mrad)", fontsize=tamletra, labelpad=labelpady)
    ax.tick_params(labelsize=tamnum, length=2, width=1, direction="in", which="both", pad=pad)
    # ax.minorticks_on()
    #ax.set_xticks([0,0.5,1,1.5,2])
    ax.set_xticks([0,0.5,1,1.5,2,2.5,3], ["0","","1","","2","","3"])
    
    ax.legend(loc="best",markerscale=2,fontsize=tamlegend,frameon=0,handletextpad=0.2, handlelength=1)

    fig.tight_layout()
    fig_base = "V0_theta_curves_no_image_charge" + label_Ee + label_txt
    fig.savefig(os.path.join(path_data, fig_base + ".png"), format="png", bbox_inches="tight", pad_inches=0.03, dpi=dpi)
    fig.savefig(os.path.join(path_data, fig_base + ".pdf"), format="pdf", bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)

    print(f"Figure saved as potential_data/{fig_base}.png and .pdf")
    print("Done.")


if __name__ == "__main__":
    main()
