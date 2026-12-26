#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
@author: leila
calculate the EELS of a rectangular waveguide
integrated over the energy of a mode
and over z (total EELS)
as a function of theta/V0 (silutions for a fixed bmin)
"""
import numpy as np
import os
import matplotlib.pyplot as plt
from scipy.interpolate import make_interp_spline
from scipy.interpolate import CubicSpline
from scipy.optimize import curve_fit
# import concurrent.futures

## fit with a lorentzian EELS vs energy to find the width of a mode and integrate over energy later 

path_basic = os.getcwd()
path_data_EELS_integrated = os.path.join(path_basic, 'EELS_integrated')
path_data_zmin = os.path.join(path_basic, 'potential_data')

compare_with_approx =  False ## compare with the approximation of linear potential with V(z)/V0 = a*z/W + b
compare_with_exp_fit =  False ## compare with the EELS as an exponential
compare_with_no_image_charge =  True ## compare the total amount of photons with the one without image force
compare_different_velocities =  False 
calculate_previous_formula = False
zoom = 1

# Function to smooth data
def smooth_curve(x, y, points=200):
    x_new = np.linspace(x.min(), x.max(), points)
    spline = make_interp_spline(x, y, k=3)  # Cubic spline
    y_smooth = spline(x_new)
    return x_new, y_smooth

def moving_average(y, window=5):
    return np.convolve(y, np.ones(window)/window, mode="same")

from scipy.signal import savgol_filter

list_colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', 
               '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']

#%%

tamfig = [4,3]
tamfig2 = [4.3,3.5]
tamfig2 = [3.5,3]
tamletra = 14
tamtitle  = 8
tamnum = tamletra
tamlegend = tamletra
labelpady = 2
labelpadx = 3
pad = 3
mk = 1
ms = 2.5
hp = 0.3
length_marker = 0
dpi = 500
lw = 1.5

deltax,deltay = 3,8

values = tamfig,tamtitle,tamletra,tamnum,labelpadx,labelpady,pad,deltax,deltay
me_c2_eV = 510998.95069  ## me*c**2 in eV

#%%
print('1-Define the parameters')

############## BEM ############################################################## 
w = 500 ## nm
Ee_electron_keV = 100
Ee_electron = Ee_electron_keV*1e3
epsi1=1
beta = np.sqrt( 1- (1 + Ee_electron/me_c2_eV)**(-2) )  ## beta = v/c
gamma_e = 1/np.sqrt(1-epsi1*beta**2) 
position_of_the_electron = [0,0.4,0.6]
ind_xe=0
xe_norm_w = position_of_the_electron[ind_xe]
N=500
##### potential from c++ code  ##################################################
wp_norm_w = 0.5 ## w'/w
d_norm_w = 0.2  ## d/w distance between the side wires normalized to w
h_norm_w = 0.6   ## aspect ratio height/w
Nc = 400   ## discretization points.
x0 = xe_norm_w    ## V(xe,z) with z from z0 to z1
re_nm = 2.818*1e-6/(gamma_e**2) ## radius of the electron in nm
C0 = me_c2_eV * gamma_e / 2.0  # multiplies beta^2*tan^2(theta), Eq. (9)

# x=0 is in the middle of the center waveguide
# z=0 is at the interface
bmin = 50                           
bmin_norm_w = bmin/w
z_min_val_norm_w = bmin_norm_w + h_norm_w
###################################################################################
h=h_norm_w*w
# mode = 1
# index_mode = -mode ## if mode = 1, is the highest one because is the last element of the list (the array is sorted from min to max)

list_mode = [1,2]
# list_mode = [3]
   
label_txt = '_wp%.2f_h%.2f_d%.2f_xe%.1f' %(wp_norm_w,h_norm_w,d_norm_w,xe_norm_w) ## all normalize to width w
label_Ee = '_Ee%ikeV' %(Ee_electron_keV) 

# Ntot = 3mode0 = 1
bmin_vals0 = bmin/w
mode0=1
#list_bmin = [0.1, 0.15, 0.2]
list_bmin = [50/w, 80/w, 100/w]
list_bmin = [50/w]
#list_bmin = [50/w, 80/w, 100/w]
list_mode = [1,2]
list_mode = [1,2]

 

#%%

print('2-Load data from the code plot_bmin_vs_V0_theta.py of theta,V0 for a fix bmin')

os.chdir(path_data_zmin)
## loading solutions (V0,theta) such that bmin = bmin_vals0 from find_bmin_vs_V0_theta.py
if calculate_previous_formula == False: 
    name_sol = 'V0_theta_mrad_sols_for_bmin%.2f' %(bmin_norm_w) + label_Ee + label_txt + '.txt'

elif calculate_previous_formula == True: 
    name_sol = 'V0_theta_mrad_sols_OLD_for_bmin%.2f' %(bmin_norm_w) + label_Ee + label_txt + '.txt'
    
table_solutions = np.loadtxt(name_sol, delimiter='\t', skiprows=1, encoding=None)
table_solutions2 = np.transpose(table_solutions)
listx_sorted, listy_sorted = table_solutions2

theta_mrad_vals = listy_sorted
V0_vals = listx_sorted

print('3-Check that the b satisfies the threshold')
print('Find the true barrier maximum of U(z) = U_DC(z) + U_im(z) for each V0')

os.chdir(path_data_zmin)
Np=400
name_potential = 'potential_wp%.1f_d%.1f_h%.1f_N%i_xe%.1f.txt' %(wp_norm_w,d_norm_w,h_norm_w,Np,xe_norm_w)
try: 
    tabla_sh = np.loadtxt(name_potential,skiprows=1,delimiter=' ') 
except FileNotFoundError:
    raise FileNotFoundError(f'Data {name_potential} not found in {path_data_zmin}. '
                            'Run run_potential_norm_V0.sh') from None

tabla_sh2 = np.transpose(tabla_sh)
list_z_norm_w_sh, listV_normV0_sh = tabla_sh2
# normalized DC potential V(z)/V0 along x = xe, z/W measured from the substrate
V_interp = CubicSpline(list_z_norm_w_sh, listV_normV0_sh)

cte_e = 1.43996 ## e^2 in eV*nm
cte_e_gaussian = 4.803*1e-10 ## statC

def barrier_top(V0, gamma, n=20000):
    """True maximum of the electron potential energy (eV) at fixed bias V0 (V):
         U(z) = -V0*Vnorm(z) - e^2/(4*gamma*b),  b = z - h  (Eq. 2 + DC part)
    Searched only inside the tabulated potential (no spline extrapolation).
    Returns b_th (nm), U_max (eV). The turning point b exists only if b > b_th.
    """
    z_lo = max(list_z_norm_w_sh.min(), h_norm_w) 
    z = np.linspace(z_lo, list_z_norm_w_sh.max(), n)[1:]   # drop b = 0
    b_nm = (z - h_norm_w)*w
    U = -V0*V_interp(z) - cte_e/(4*gamma*b_nm)
    i = np.argmax(U)
    if i == 0:
        print(f'WARNING: barrier maximum at the lower edge of the potential table '
              f'(V0 = {V0:.4g} V); b_th is only an upper bound.')
    return b_nm[i], U[i]

def critical_angle_mrad(U_max, beta, gamma):
    """Angle above which the electron clears the barrier and hits the waveguide.
    Eq. (9): tan^2(theta) = 2 U / (m v^2 gamma)."""
    return 1e3*np.arctan(np.sqrt(max(U_max, 0.)/(0.5*me_c2_eV*gamma*beta**2)))

def threshold_filter(V0_list, theta_list, gamma):
    """Keep the (V0, theta) solutions for fixed bmin that lie on the outer branch,
    i.e. bmin > b_th(V0). Returns filtered V0, theta, and b_th for every V0."""
    b_th_all = np.array([barrier_top(V0, gamma)[0] for V0 in V0_list])
    ok = bmin_norm_w*w > b_th_all
    if not np.any(ok):
        raise ValueError(f'No (V0, theta) solution satisfies bmin = {bmin_norm_w*w:.0f} nm > b_th.')
    return np.asarray(V0_list)[ok], np.asarray(theta_list)[ok], b_th_all

V0_vals_th, theta_mrad_vals_th, list_b_th = threshold_filter(V0_vals, theta_mrad_vals, gamma_e)
list_z_th = list_b_th/w + h_norm_w   # kept for compatibility (z/W of the threshold)

theta_vals_minimum = np.min(theta_mrad_vals_th)   # lowest theta with bmin > b_th
V0_vals_minimum = V0_vals_th[np.argmin(theta_mrad_vals_th)]
b_th_min, U_max_min = barrier_top(V0_vals_minimum, gamma_e)
print(f'Threshold: theta_min = {theta_vals_minimum:.4f} mrad, V0 = {V0_vals_minimum:.4g} V, '
      f'b_th = {b_th_min:.1f} nm, theta_c(V0) = {critical_angle_mrad(U_max_min, beta, gamma_e):.4f} mrad')
    

#%%

list_V0_curve_image_charge = []
list_V0_curve = []
 
V_norm_at_zstar = V_interp(z_min_val_norm_w)
for theta_curve_rad in theta_mrad_vals: 
 
    theta_curve_rad = theta_curve_rad * 1e-3
    term1 =  beta**2 * np.tan(theta_curve_rad)**2   # Eq. (9) uses tan^2
    term2 =  re_nm/(2*bmin_norm_w*w)
    V0_curve1 = - C0 *(term1 + term2 ) / V_norm_at_zstar
    V0_curve2 = - C0 *term1/ V_norm_at_zstar
    
    #print("z/w:", z_star_norm_w, "ratio", term2/term1)
    list_V0_curve_image_charge.append(V0_curve1)
    list_V0_curve.append(V0_curve2)
    
#%%



os.chdir(path_data_EELS_integrated)
print('2-Plot total EELS from the code plot_EELS_integrated_1mode_vs_theta.py for different modes')

labelx=r'$\theta$ (mrad)'
labely=r'Number of photons $N_j$' 
#labely=r'$\Gamma$ (s)'

title1 = r'$W_{\text{p}}/W$ = %.2f, $h/W$ = %.2f, $d/W$ = %.2f, x/W = %.1f, $E_{\rm e}$ = %i keV' % (wp_norm_w,h_norm_w,d_norm_w,x0,Ee_electron_keV)
title2 = r'$b_{\text{min}} = %i$ nm' %(bmin_vals0*w)
# fig, ax1 = plt.subplots(figsize=tamfig)
# #ax1.title(title1,fontsize=tamtitle)
# ax1.set_xlabel(labelx,fontsize=tamletra,labelpad =labelpadx)
# ax1.set_ylabel(labely,fontsize=tamletra,labelpad =labelpady)
# ax1.plot(list_theta, list_Pvalue ,'.-' ,label = r'$b_{\text{min}}/W = %.2f$' %(bmin_vals0))


fig, ax1 = plt.subplots(figsize=tamfig2)
#plt.title(title1 + ', ' + title2,fontsize=tamtitle)
plt.title('',fontsize=tamtitle)
ax1.set_ylabel(labely,fontsize=tamletra,labelpad =labelpady)
angle_ticks = np.arange(0,2.5,0.5)
 

lw = 0.5

plt.plot([],[],color ="white",label = r"$\mathcal{E} = %i$ keV" %(Ee_electron_keV))
plt.plot([],[],color ="white",label = r"$b = %i$ nm" %(bmin))

# Create a second x-axis sharing the same y
ax1.set_xticks(angle_ticks)
ax1.set_xticklabels(["0" , "0.5", "1.0" , "1.5", "2.0" ])
ax1.set_xlabel(r'Incidence angle $\theta$ (mrad)',fontsize=tamletra,labelpad =labelpadx)
# if zoom == False:
#     plt.yticks(np.arange(0,70,10))
# else:
#     plt.yticks(np.arange(0,40,10))
k = 0
for mode in list_mode: 
    info_label = '_mode%i_w%inm' %(mode,w)  + label_Ee + label_txt + '_bmin%.2f' %(bmin_vals0)
    
    if calculate_previous_formula == False:
        table_P_integrated_over_energy = np.loadtxt('P_integrated_over_z_over' + info_label + '.txt', delimiter='\t', skiprows=1, encoding=None)
    else:
        table_P_integrated_over_energy = np.loadtxt('P_integrated_OLD_over_z_over' + info_label + '.txt', delimiter='\t', skiprows=1, encoding=None)
    #table_P_integrated_over_energy = np.loadtxt('P_integrated_approx_lorentziana_over_z_over' + info_label + '.txt', delimiter='\t', skiprows=1, encoding=None)

    table_P_integrated_over_energy2 = np.transpose(table_P_integrated_over_energy)
    listV0 = table_P_integrated_over_energy2[0]
    list_theta = table_P_integrated_over_energy2[1]
    list_Pvalue = table_P_integrated_over_energy2[2]
    
    # plotted window: from the threshold angle (bmin > b_th) up to 2 mrad, both included
    index1 = np.argmin(np.abs(np.array(list_theta)-theta_vals_minimum))
    index2 = np.argmin(np.abs(np.array(list_theta)-2.0)) + 1
    # Smooth each dataset
    
    # index1 = 128
    #list_theta_smooth, list_Pvalue_smooth = smooth_curve(list_theta, list_Pvalue)
    ax1.plot(list_theta[index1:index2], list_Pvalue[index1:index2] ,'.-',ms = lw, color = list_colors[k] , label =  r'mode = %i' %(mode))
 
 
    if compare_with_no_image_charge == 1:
        table_P_integrated_over_energy_no_image_charge = np.loadtxt('P_integrated_no_image_charge_over_z_over' + info_label + '.txt', delimiter='\t', skiprows=1, encoding=None)
        table_P_integrated_over_energy2_no_image_charge = np.transpose(table_P_integrated_over_energy_no_image_charge)
        listV0_no_image_charge = table_P_integrated_over_energy2_no_image_charge[0]
        list_theta_no_image_charge = table_P_integrated_over_energy2_no_image_charge[1]
        list_Pvalue_no_image_charge = table_P_integrated_over_energy2_no_image_charge[2]
        # own indices: this file need not share the theta grid of the image-force file
        index1_ni = np.argmin(np.abs(np.array(list_theta_no_image_charge)-theta_vals_minimum))
        index2_ni = np.argmin(np.abs(np.array(list_theta_no_image_charge)-2.0)) + 1
        
        #index1_ni = 0
        if k == 1:
            ax1.plot(list_theta_no_image_charge[index1_ni:index2_ni],np.array(list_Pvalue_no_image_charge[index1_ni:index2_ni]),'--',lw = lw*2,color = list_colors[k] , label="no image force")
        else:
            ax1.plot(list_theta_no_image_charge[index1_ni:index2_ni],np.array(list_Pvalue_no_image_charge[index1_ni:index2_ni]),'--',lw = lw*2,color = list_colors[k] )
        
    # if k == 1 and zoom == False:
    #     ax1.plot(np.ones(10)*theta_vals_minimum, np.linspace(0.1,10,10),'-.',lw = lw*2,color = "black",label = r"$b_{\text{th}}$")
    # if k == 1 and zoom == True:
    #     ax1.plot(np.ones(10)*theta_vals_minimum, np.linspace(0.1,20,10),'-.',lw = lw*2,color = "black",label = r"$b_{\text{th}}$")
        #ax1.plot(np.ones(10)*theta_vals_minimum, np.linspace(0.1,5,10),'-.',color = "black",label = r"$b_{\text{th}}$")
        
    k = k + 1

    
# ax1.plot(x_filtered, y_filtered ,'.')

# Create second x-axis sharing the same y-axis
# ax2 = ax1.twiny()
# Set ticks for the top axis
# top_ticks =  np.arange(0.1,1.1,0.1)
# ax2.set_xticks(top_ticks)
# ax2.set_xlabel(r"$V_0$ (eV)",fontsize=tamletra,labelpad =labelpadx)
# ax2.set_xlim(listV0[0], listV0[-1])

# Move ax2 to the bottom
# Create a second y-axis on the right to show V0
# ax2 = ax1.twinx()
# ax2.plot(theta_mrad_vals,list_V0_curve_image_charge,'.-',ms = lw,color = list_colors[k+1],alpha = 0.8)
# ax2.plot(theta_mrad_vals,list_V0_curve,'--',lw = 2,color = list_colors[k+1],)
 
# Secondary axis data and ticks
# ax2.set_yticks([0,0.25,0.5,0.75,1,1.25,1.5])
# ax2.set_yticklabels(["0", "", "0.5" , "", "1.0","", "1.5"])

ax1.set_yticks([0,5,10,15, 20])
# ax2.set_ylabel(r'External voltage $V_0$ (V)',fontsize=tamletra,labelpad =labelpadx)
# if zoom == 1:
#     ax1.set_xlim(theta_vals_minimum*0.8,theta_mrad_vals[-1]*1.05)
#     ax1.set_ylim(-1,37)
#     ax1.set_yticks(np.arange(0,40,5))
#     ax1.set_yticklabels([ "0",  "", "10", "", "20", "", "30", ""])

# ax1.set_xlim(theta_vals_minimum*0.93,np.max(theta_mrad_vals))

# ax1.set_ylim(-0.5,25)
ax1.tick_params(labelsize = tamnum, length = 2 , width=1, direction="in",which = 'both', pad = pad)
# ax2.tick_params(labelsize = tamnum, length = 2 , width=1, direction="in",which = 'both', pad = pad)
#plt.tick_params(labelsize = tamnum, length = 2 , width=1, direction="in",which = 'both', pad = pad)
# plt.plot(peak_x, peak_y, "x")
# plt.plot(x_left_peak_value, np.ones(len(x_left_peak_value))*0, "x",color = 'blue')
# plt.plot(x_right_peak_value, np.ones(len(x_right_peak_value))*0, "x",color = 'red')
ax1.legend(loc = 'best',markerscale=2,fontsize=tamlegend,frameon=0,handletextpad=0.2, handlelength=1)

plt.savefig( 'totalEELS_integrated_vs_modes' + '_w%inm' %(w) + label_Ee + label_txt + '_bmin%.2f' %(bmin_vals0) + '.png',bbox_inches='tight',pad_inches = 0.01, format='png', dpi=dpi)
plt.savefig( 'totalEELS_integrated_vs_modes' + '_w%inm' %(w) + label_Ee + label_txt + '_bmin%.2f' %(bmin_vals0) + '.pdf',bbox_inches='tight',pad_inches = 0.01, format='pdf', dpi=dpi)

 
#%%
#%%

print('4-Effective interaction length L_int')
# -----------------------------------------------------------------------------
# L_int = length of a PARALLEL trajectory at distance b that gives the same
# photon yield as the bent trajectory, i.e. N_j = Gamma_j(b) * L_int, where
# Gamma_j(b) is the peak-integrated EELS per unit length at b (Fig. 3b).
# With the exponential decay Gamma_j(z) ~ Gamma_j(b) exp[-2 kappa_j (z - b)]
# (fits of Fig. 5c), Eq. (6) gives
#     L_int = sqrt(2 m v^2 gamma) * int_b^inf dz exp[-2 kappa_j (z-b)] / sqrt(U(b) - U(z))
# with U(z) = U_DC(z) + U_im(z) as in barrier_top().  The substitution
# z - b = s^2 removes the integrable 1/sqrt singularity at the turning point.
# Check: linear potential near b, U(b)-U(z) = F_b (z-b)  ->  L_int ~ sqrt(pi m v^2 gamma / (kappa F_b)).
# -----------------------------------------------------------------------------

hbar_c_eV_nm = 197.3269804
mode_energies_eV = {1: 0.61, 2: 1.23}   # mode energies for this electron energy (Fig. 3b, 100 keV)
# kappa_j in 1/nm from the exponential fits of Fig. 5(c) [Gamma ~ exp(-2 kappa b)].
# None -> phase-matching estimate kappa = (omega/c) sqrt((c/v)^2 - 1).
kappa_fit_inv_nm = {1: None, 2: None}
include_image_in_Lint = True
theta_report_mrad = [0.6, 1.0]           # angles printed in the summary
mv2g_eV = me_c2_eV*gamma_e*beta**2       # m v^2 gamma (eV)
z_tab_max = list_z_norm_w_sh.max()       # upper edge of the potential table (z/W)

_trapz = getattr(np, 'trapezoid', None) or np.trapz   # numpy >= 2 or < 2

def kappa_inv_nm(mode):
    if kappa_fit_inv_nm.get(mode) is not None:
        return kappa_fit_inv_nm[mode]
    k0 = mode_energies_eV[mode]/hbar_c_eV_nm
    return k0*np.sqrt(1.0/beta**2 - 1.0)

def U_total_eV(z_norm_w, V0, image=True):
    """Electron potential energy (eV), same convention as barrier_top()."""
    b_nm = (z_norm_w - h_norm_w)*w
    U = -V0*V_interp(z_norm_w)
    if image:
        U = U - cte_e/(4*gamma_e*b_nm)
    return U

_warned_kappa = set()

def L_int_nm(V0, kappa, b_nm=bmin, image=True, ns=20000, n_efold=12):
    """Effective interaction length (nm) for bias V0 and decay constant kappa (1/nm).
    Returns (L_int, L_linear_estimate, F_b, U_b); NaN if no turning point at b."""
    zb = b_nm/w + h_norm_w
    Ub = U_total_eV(zb, V0, image)
    # integrate up to n_efold e-foldings of exp(-2 kappa (z-b)) or to the table edge
    dz_max_nm = min(n_efold/(2*kappa), (z_tab_max - zb)*w)
    if dz_max_nm < n_efold/(2*kappa) and kappa not in _warned_kappa:
        _warned_kappa.add(kappa)
        print(f'WARNING: potential table ends {dz_max_nm:.0f} nm above b; '
              f'neglected tail ~ exp(-{2*kappa*dz_max_nm:.1f}) (kappa = {kappa:.4g} 1/nm)')
    s = np.linspace(0, np.sqrt(dz_max_nm), ns)[1:]          # s^2 = z - b (nm)
    dU = Ub - U_total_eV(zb + s**2/w, V0, image)
    if np.any(dU <= 0):
        return np.nan, np.nan, np.nan, Ub                    # not a turning point (inner branch)
    f = 2*s*np.exp(-2*kappa*s**2)/np.sqrt(dU)
    f0 = f[0]                                                # integrand is finite at s -> 0
    integral = _trapz(np.r_[f0, f], np.r_[0.0, s])
    L = np.sqrt(2*mv2g_eV)*integral
    # local force at the turning point (eV/nm) and linear-potential estimate
    dz = 1e-3                                                # nm
    F_b = (Ub - U_total_eV(zb + dz/w, V0, image))/dz
    L_lin = np.sqrt(np.pi*mv2g_eV/(kappa*F_b)) if F_b > 0 else np.nan
    return L, L_lin, F_b, Ub

os.chdir(path_data_EELS_integrated)
fig, axL = plt.subplots(figsize=tamfig2)
k = 0
for mode in list_mode:
    info_label = '_mode%i_w%inm' %(mode,w) + label_Ee + label_txt + '_bmin%.2f' %(bmin_vals0)
    tab = np.loadtxt('P_integrated_over_z_over' + info_label + '.txt', delimiter='\t', skiprows=1, encoding=None)
    listV0_L, list_theta_L, list_N_L = np.transpose(tab)[:3]
    kap = kappa_inv_nm(mode)

    rows = []
    for V0, th, Nj in zip(listV0_L, list_theta_L, list_N_L):
        if th < theta_vals_minimum:          # below threshold (b < b_th)
            continue
        L, L_lin, F_b, Ub = L_int_nm(V0, kap, image=include_image_in_Lint)
        # consistency check with Eq. (9): U(b) = (m v^2 gamma / 2) tan^2(theta)
        Ub_eq9 = 0.5*mv2g_eV*np.tan(th*1e-3)**2
        rows.append([V0, th, L, L_lin, F_b, Nj, Nj/L if L > 0 else np.nan, Ub, Ub_eq9])
    rows = np.array(rows)

    header = ('V0(V)\ttheta(mrad)\tL_int(nm)\tL_linear(nm)\tF_b(eV/nm)\tN_j\t'
              'Gamma_implied=N_j/L_int(1/nm)\tU(b)(eV)\tU(b)_Eq9(eV)'
              + f'\t# kappa = {kap:.5g} 1/nm (1/2kappa = {0.5/kap:.1f} nm)')
    np.savetxt('L_int' + info_label + '.txt', rows, delimiter='\t', header=header, fmt='%.6g')

    print(f'mode {mode}: kappa = {kap:.4g} 1/nm (1/2kappa = {0.5/kap:.0f} nm)')
    for th_r in theta_report_mrad:
        i = np.nanargmin(np.abs(rows[:, 1] - th_r))
        print(f'   theta = {rows[i,1]:.3f} mrad, V0 = {rows[i,0]:.4g} V: '
              f'L_int = {rows[i,2]*1e-6:.3f} mm (linear estimate {rows[i,3]*1e-6:.3f} mm), '
              f'N = {rows[i,5]:.3g}, implied Gamma_j(b) = N/L_int = {rows[i,6]*1e3:.4g} 1/um, '
              f'U(b) = {rows[i,7]*1e3:.3g} meV (Eq. 9: {rows[i,8]*1e3:.3g} meV)')

    axL.plot(rows[:, 1], rows[:, 2]*1e-6, '-', color=list_colors[k], label=r'mode = %i' %(mode))
    axL.plot(rows[:, 1], rows[:, 3]*1e-6, ':', color=list_colors[k])
    k += 1

axL.plot([], [], 'k:', label='linear potential')
axL.set_xlabel(r'Incidence angle $\theta$ (mrad)', fontsize=tamletra, labelpad=labelpadx)
axL.set_ylabel(r'$L_{\rm int}$ (mm)', fontsize=tamletra, labelpad=labelpady)
axL.tick_params(labelsize=tamnum, length=2, width=1, direction="in", which='both', pad=pad)
axL.legend(loc='best', fontsize=tamlegend-2, frameon=0, handletextpad=0.2, handlelength=1)
plt.savefig('L_int_vs_theta' + '_w%inm' %(w) + label_Ee + label_txt + '_bmin%.2f' %(bmin_vals0) + '.png',
            bbox_inches='tight', pad_inches=0.01, format='png', dpi=dpi)
plt.show()
