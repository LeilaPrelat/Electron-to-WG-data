#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Wed Nov 26 11:42:49 2025

@author: lprelat
"""
#!/usr/bin/env python3
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from mpl_toolkits.axes_grid1 import make_axes_locatable
import matplotlib as mpl
import os
from scipy.optimize import curve_fit
import sys


def main():
    # --------------------------------------------------------
    # Parse command-line arguments from the .sh script
    # --------------------------------------------------------
    if len(sys.argv) != 8:
        print(
            "Usage:\n"
            "  python find_V0_theta_for_fixed_b.py "
            "w wp_norm_w d_norm_w h_norm_w x0_norm_w Ee_electron_keV bmin_norm_w"
        )
        sys.exit(1)

    w                 = float(sys.argv[1])
    wp_norm_w         = float(sys.argv[2])
    d_norm_w          = float(sys.argv[3])
    h_norm_w          = float(sys.argv[4])
    x0_norm_w         = float(sys.argv[5])
    Ee_electron_keV   = float(sys.argv[6])
    bmin_norm_w_input = float(sys.argv[7])   # from the shell script

    # --------------------------------------------------------
    # Paths and potential filename (must match your .sh script)
    # --------------------------------------------------------
    path_basic = os.getcwd()
    path_data = os.path.join(path_basic, "potential_data")
    if not os.path.isdir(path_data):
        print(f"Error: directory '{path_data}' not found.")
        sys.exit(1)

    Np = 400  # must match Np in the .sh script
    filename_potential = "potential_wp%.1f_d%.1f_h%.1f_N%i_xe%.1f.txt" % (
        wp_norm_w, d_norm_w, h_norm_w, Np, x0_norm_w
    )
    full_path_potential = os.path.join(path_data, filename_potential)

    if not os.path.isfile(full_path_potential):
        print(f"Error: potential file '{full_path_potential}' not found.")
        sys.exit(1)

    # --------------------------------------------------------
    # Load potential and build spline
    # --------------------------------------------------------
    tabla_sh = np.loadtxt(full_path_potential, skiprows=1, delimiter=" ")
    list_z_norm_w_sh, listV_normV0_sh = tabla_sh.T
    z_min = float(np.min(list_z_norm_w_sh))
    z_max = float(np.max(list_z_norm_w_sh))

    V_interp = CubicSpline(list_z_norm_w_sh, listV_normV0_sh)

    # --------------------------------------------------------
    # Constants
    # --------------------------------------------------------
    me_c2_eV = 510998.95069
    Ee_electron = Ee_electron_keV * 1e3

    beta = np.sqrt(1.0 - (1.0 + Ee_electron / me_c2_eV) ** -2)
    gamma_e = 1.0 / np.sqrt(1.0 - beta**2)
    C0 = me_c2_eV * gamma_e / 2.0  # multiplies sin^2(theta)
 
    #re_nm = 0 ## radius of the electron in nm

    # --------------------------------------------------------
    # Plot style
    # --------------------------------------------------------
    tamfig = [4, 3]
    tamletra = 14
    tamtitle = 8
    tamnum = tamletra
    tamlegend = tamletra
    labelpady = 2
    labelpadx = 3
    pad = 3
    dpi = 500

    title = r'$W_{\text{p}}/W$ = %.2f, $h/W$ = %.2f, $d/W$ = %.2f, x/W = %.1f' % (
        wp_norm_w, h_norm_w, d_norm_w, x0_norm_w
    )
    header = title + r', $E_{\text{e}}$ = %i keV' % (Ee_electron_keV)
    label_txt = "_wp%.2f_h%.2f_d%.2f_xe%.1f" % (
        wp_norm_w, h_norm_w, d_norm_w, x0_norm_w
    )
    label_Ee = "_Ee%ikeV" % (Ee_electron_keV)

    # --------------------------------------------------------
    # 1) Compute and plot b(V0, theta) colormap
    # --------------------------------------------------------
    print("Computing b(V0, theta) colormap...")

    theta_min_mrad, theta_max_mrad = 0.1, 4.0  # mrad
    n_theta = 200

    # --------------------------------------------------------
    # 2) Overlay curve (V0, theta) for the given bmin_norm_w_input
    # --------------------------------------------------------
    print(f"Computing V0(theta) curve for bmin_norm_w = {bmin_norm_w_input}...")
    z_star_norm_w = bmin_norm_w_input + h_norm_w
    os.chdir(path_data)

    if z_min <= z_star_norm_w <= z_max:
        V_norm_at_zstar = V_interp(z_star_norm_w)
        if V_norm_at_zstar < 0: ## potential hast to be negative to be repulsive
            theta_curve_mrad = np.linspace(theta_min_mrad, theta_max_mrad, 1000)
            theta_curve_rad = theta_curve_mrad * 1e-3
            term1 =  beta**2 * np.sin(theta_curve_rad)**2
            V0_curve = - C0 *term1 / V_norm_at_zstar
            #print("z/w:", z_star_norm_w, "ratio", term2/term1)
            
            # Save curve data
            curve_table = np.transpose([V0_curve, theta_curve_mrad])
            curve_filename = (
                "V0_theta_mrad_sols_no_image_charge_for_bmin%.2f" % bmin_norm_w_input
                + label_Ee + label_txt + ".txt"
            )
            np.savetxt(
                curve_filename,
                curve_table,
                fmt="%.10f",
                delimiter="\t",
                header="V0 (V)        theta (mrad), " + header,
                encoding=None,
            )
            print(f"Saved V0(theta) curve to {curve_filename}")
        else:
            print("Warning: V_norm(z*) >= 0, cannot compute positive V0 curve at that b.")
    else:
        print("Warning: z* for the given bmin is outside the potential z-range.")

    if plt.gca().get_legend_handles_labels()[0]:
        plt.legend(loc="best", fontsize=tamlegend, frameon=False)

    

    V_norm_at_zstar_delta =  V_interp(z_star_norm_w)+0.001
    for j in range(len(V0_curve)):
    	V0 = V0_curve[j]
    	theta_mrad = theta_curve_mrad[j]
    	theta_rad = theta_mrad * 1e-3
    	term1_ij = beta**2 * np.sin(theta_rad)**2
    	value_denominator = V0*V_norm_at_zstar_delta/C0 + term1_ij
    	if value_denominator <=0: 
    	    print("Error with V0 = %.2f, theta = %.2f mrad, value = %.3e" %(V0,theta_mrad,value_denominator)) 

    n_V0 = 400
    n_theta = 400
    V0_vals = np.linspace(np.nanmin(V0_curve), np.nanmax(V0_curve), n_V0)
    theta_mrad_vals = np.linspace(theta_min_mrad, theta_max_mrad, n_theta)

    bmin_norm_w_map = np.full((n_V0, n_theta), np.nan, dtype=float)
    
    # Loop over grid and solve in z for each (V0, theta)
    for i, V0 in enumerate(V0_vals):
    	
        if V0 <= 0:
            continue
        for j, theta_mrad in enumerate(theta_mrad_vals):
            theta_rad = theta_mrad * 1e-3
            
            
            
            term1_ij = beta**2 * np.sin(theta_rad)**2
            const = C0 * term1_ij / V0
		


            def fz(z):
                return const + V_interp(z)

            try:
                if fz(z_min) * fz(z_max) > 0:
                    # No sign change, skip
                    continue
                z_root = brentq(fz, z_min, z_max)
                bmin_norm_w_map[i, j] = z_root - h_norm_w
            except ValueError:
                # Root finding failed, leave NaN
                continue

    # Convert to microns
    # bmin_microns_map = bmin_norm_w_map * w *1e-3
 

    # # Plot colormap
    # fig, ax = plt.subplots(figsize=tamfig)
    # c = ax.pcolormesh(V0_vals, theta_mrad_vals, bmin_microns_map.T,
    #                    shading="auto")
    
    # # Use axes divider to place two colorbars side by side on the right
    # divider = make_axes_locatable(ax)
    # cax1 = divider.append_axes("right", size="5%", pad=0.05)  # first cbar (nm)
    # cax2 = divider.append_axes("right", size="5%", pad=0.70)  # second cbar (b/W)

 
    # # First colorbar: b (nm)
    # cb1 = fig.colorbar(c, cax=cax1)
    # cb1.ax.set_title(r"$b$ ($\mu$m)", fontsize=tamletra)
    
    # # Second colorbar: same colors, but ticks labeled in b/W
    # cb2 = fig.colorbar(c, cax=cax2)
    # ticks_nm = cb2.get_ticks()
    
    # # avoid empty ticks when data range is narrow
    # if len(ticks_nm) > 0:
    #     ticklabels_bw = [f"{t / w:.3f}" for t in ticks_nm]
    #     cb2.set_ticks(ticks_nm)
    #     cb2.set_ticklabels(ticklabels_bw)
    # cb2.ax.set_title(r"$b/W$", fontsize=tamletra)

    # plt.xlabel(r"External voltage $V_0$ (V)", fontsize=tamletra, labelpad=labelpadx)
    # plt.ylabel(r"Incident angle $\theta$ (mrad)", fontsize=tamletra, labelpad=labelpady)
    # plt.plot(V0_curve, theta_curve_mrad, "k--", linewidth=1.0,
    #          label=r"$b = %.2f\,\mathrm{nm}$" % (bmin_norm_w_input * w))

    # #plt.title(title, fontsize=tamtitle)
    # plt.tick_params(labelsize=tamnum, length=2, width=1,
    #                 direction="in", which="both", pad=pad)

    # plt.tight_layout()
    fig_base = "bmap" + label_Ee + label_txt
    # plt.savefig(fig_base + ".png", format="png",
    #             bbox_inches="tight", pad_inches=0.09, dpi=dpi)
    # plt.savefig(fig_base + ".pdf", format="pdf",
    #             bbox_inches="tight", pad_inches=0.09, dpi=dpi)
    # plt.show()
    
    print('3-Check that the b satisfies the threshold')
    print('Fit the potential with a linear function around zmin')
    def linear_func(z, a, b):
    	return a*z + b
    	
    z_min_val_norm_w = bmin_norm_w_input + h_norm_w

    zdelta = z_min_val_norm_w
    delta = 0.001   # fitting window
    N = 500
    listx_for_fit = np.linspace(zdelta - delta, zdelta + delta, int(N*3)) 
	 
    listy_for_fit = V_interp(listx_for_fit)
    popt, _ = curve_fit(linear_func, listx_for_fit, listy_for_fit)
    slope_fit, offset_fit = popt

    list_z_th = []
    V0_vals_th = []
    theta_mrad_vals_th = []

    cte_e = 1.43996 ## e^2 in eV* nm
 

    for j in range(len(V0_curve)):
        V0 = V0_curve[j]
        theta_mrad = theta_curve_mrad[j]

        den_th = gamma_e*np.abs(slope_fit)*V0
        b_th = 0.5*np.sqrt(cte_e*w/den_th)
        b_th_norm_w = b_th/w
        
        z_th_norm_w = b_th_norm_w + h_norm_w
        
        list_z_th.append(z_th_norm_w)
	    
        if z_min_val_norm_w > z_th_norm_w : ## filter values that dont make sense
    	    V0_vals_th.append(V0)
    	    theta_mrad_vals_th.append(theta_mrad)
	    
    V0_vals_minimum = V0_vals_th[0]
    theta_vals_minimum = theta_mrad_vals_th[0]
    print("V0_th: ", np.round(V0_vals_minimum,4), "V", "theta_th: ", np.round(theta_vals_minimum,4), "mrad")

    bmin_norm_w_map_T = np.transpose(bmin_norm_w_map)
    limits1 = [np.min(V0_vals) , np.max(V0_vals),np.min(theta_mrad_vals) , np.max(theta_mrad_vals)]
    cmap = plt.cm.RdBu   # define the colormap
    tamfig2 = [4.9, 3]
    # another cbar with constant a*1e-3 (real units, in microns)
    cte_cbar2 = w*1e-3
    # Create contour plot
    contour_levels = [bmin_norm_w_input]
    
    vmin1 , vmax1 = np.nanmin(bmin_norm_w_map_T), np.nanmax(bmin_norm_w_map_T)
    bounds1 =  [vmin1,0.1,bmin_norm_w_input,0.5,1]
    ## bounds before was np.log10(0.1) was too big 
    bounds1 =   np.logspace(np.log10(0.05), np.log10(vmax1) , 10) 
    # bounds1 =   np.logspace(np.log10(vmin1), np.log10(100) , 10) 
    norm1 = mpl.colors.BoundaryNorm(bounds1, cmap.N)
    norm2 = mpl.colors.BoundaryNorm(bounds1*cte_cbar2, cmap.N) ## second colorbar with real units 
    
    plt.figure(figsize=tamfig2)

    #plt.title(title1 + r', $E_{\text{e}}$ = %i keV' %(Ee_electron_keV),fontsize=tamtitle)
    im_show = plt.imshow(bmin_norm_w_map_T, extent = limits1, cmap=cmap, aspect='auto', interpolation = 'bicubic',origin = 'lower' , norm = norm1  ) 
        #plt.clabel(contours, fmt='%.2f', colors='green', fontsize=tamletra, manual=[(0.5, 5) ])  # Label contours
    cbar = plt.colorbar(im_show, fraction=0.046, pad=0.18 , format = '%.2f') 
    im_show2 = plt.imshow(np.array(bmin_norm_w_map_T)*cte_cbar2, extent = limits1, cmap=cmap, aspect='auto', interpolation = 'bicubic',origin = 'lower' ,norm=norm2  )  ## second colorbar with real units 
    cbar2 = plt.colorbar(im_show2, fraction=0.046, pad=0.04, orientation = 'vertical' , format = '%.2f')
    cbar.ax.set_title(r'$b/W$',fontsize=tamletra)
    cbar.ax.tick_params(labelsize = tamnum, width=0.1, direction="in",which = 'both', length = 2,pad = pad)
    cbar2.ax.tick_params(labelsize = tamnum, width=0.1, direction="in",which = 'both', length = 2,pad = pad)
    cbar2.ax.set_title(r'$b$ ($\mu$m)',fontsize=tamletra)
    plt.xlabel(r"External voltage $V_0$ (V)",fontsize=tamletra,labelpad =labelpadx)
    plt.ylabel(r"Incident angle $\theta$ (mrad)",fontsize=tamletra,labelpad =labelpady)
    plt.tick_params(labelsize = tamnum, length = 2 , width=1, direction="in",which = 'both', pad = pad)
    plt.plot(V0_curve, theta_curve_mrad, "k--", linewidth=1.0)
    #plt.plot(listx_sorted,listy_sorted,'--',color = 'green')
    plt.xticks([0.25,0.5,0.75,1,1.25,1.5],["","0.5","","1.0","","1.5"])
    plt.yticks([0.5,1,1.5,2,2.5,3,3.5,4],["","1","","2","","3","","4"])
    #plt.text(0.7, 0.22, r"$E_{\text{e}} = %i$ keV" %(Ee_electron_keV),color = 'black',fontsize = tamletra)
    #plt.text(0.7, 0.52, r"$x = %i$ nm" %(x0_norm_w*w),color = 'black',fontsize = tamletra)
    plt.plot(np.ones(len(theta_mrad_vals))*V0_vals_minimum, theta_mrad_vals,'-.',color = "black",label = r"$z_{\text{th}}$")
    plt.plot(V0_vals, np.ones(len(V0_vals))*theta_vals_minimum,'-.',color = "black",label = r"$z_{\text{th}}$")
    os.chdir(path_data)
    plt.savefig(fig_base + "_no_image_charge_for_bmin%.2f" %(bmin_norm_w_input) +  ".png", format='png',bbox_inches='tight',pad_inches = 0.01, dpi=dpi)  
    plt.savefig(fig_base + "_no_image_charge_for_bmin%.2f" %(bmin_norm_w_input) +  ".pdf", format='pdf',bbox_inches='tight',pad_inches = 0.01, dpi=dpi)  
    plt.close()

    print(f"Colormap saved as {fig_base}.png/.pdf")
    print("Done.")

    # pick one angle on the curve
    theta0 = 1.0  # mrad, for example
    j0 = np.argmin(np.abs(theta_mrad_vals - theta0))
    V0_on_curve = np.interp(theta0, theta_curve_mrad, V0_curve)
    i0 = np.argmin(np.abs(V0_vals - V0_on_curve))
    print("b from map:", np.round(bmin_norm_w_map[i0, j0],5), "target b:", bmin_norm_w_input)


if __name__ == "__main__":
    main()
