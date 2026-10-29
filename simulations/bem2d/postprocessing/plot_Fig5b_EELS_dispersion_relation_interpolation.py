#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
@author: leila
plot the dispersion relation of a rectangular waveguide
on top of substrate with epsilon = epsilon_subs
and the waveguide has epsilon_wg = 12.25 + i*0.5

the dispersion relation can be found by varying the velocity of the electron

comparison with the TM and TE modes

--- interpolation (new) ---------------------------------------------------
The BEM data are computed on a regular grid in (photon energy E, electron
energy).  Each electron energy is one electron line omega = v k_y, so in the
(k_y, E) plane the samples lie on a fan of straight lines through the origin.
Triangulating that fan with griddata produces the vertical stripes.

Here we instead interpolate in the natural variables of the data,
(E, n_e = c/v), where the grid is rectangular:
  1) Gamma is floored (it has small negative numerical values) and its log10
     is interpolated with a spline (RectBivariateSpline, bilinear by default) onto a fine
     (E, n_e) grid;
  2) the fine grid is mapped to the dispersion plane with k_y = n_e * E/(hbar c)
     and plotted with pcolormesh on that curvilinear mesh (gouraud shading),
     so no griddata/triangulation is needed and no point falls outside the
     sampled velocity range.
Optionally, the ridge (local maxima of Gamma vs n_e at each E) is extracted
and overlaid as the mode dispersion n_eff(E).
"""
import numpy as np
import os
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.interpolate import RectBivariateSpline
from scipy.signal import find_peaks
from scipy.optimize import brentq

path_basic = os.getcwd()
os.chdir(path_basic)

from global_constants import constants
hb, c, alpha, me_c2_eV = constants()
aux = hb*c                      # hbar*c in eV*um  (E = aux * k)
epsi1, epsi3 = 1, 1

path_data = os.path.join(path_basic, 'datfiles_EELS')

list_colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
               '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']

#%%

print("Define parameters")

# //     N   = the total number of parametrization points is N+50
# //     w   = total width of wg     || x
# //     h   = total thickness of wg  || y
# //     ze  = impact parameter is h/2+ze. ze distance between electron and wg surface

W = 500  # nm
h = 300  # nm

N0 = 500  ### plot vs L for N = N0
L0 = 500

me_c2_eV = 510998.95069  ## me*c**2 in eV
ze = 50

####### susbstrate ################################
epsi_substrate = 3.13 ## permittivity of the substrate
n_subs = np.sqrt(epsi_substrate)
###### waveguide made of silicon ##################
eps_wg = 12.25
n_wg = np.sqrt(np.real(eps_wg))
###################################################

perdidas = 5 ## label of the file in bem2d
im_epsi1 = perdidas*0.1 ## imaginary part of the permittivity of the waveguide

# ---- interpolation settings (new) --------------------------------------
N_E_fine = 600        # points along photon energy
N_n_fine = 600        # points along n_e = c/v
spline_order = 1      # 1 = bilinear (default, no overshoot); 3 = bicubic (smoother, can ring near sharp edges)
floor_rel = 1e-4      # Gamma floored at floor_rel*max before taking log10
show_ridges = False   # True: overlay the extracted mode dispersion (maxima)
ridge_prominence = 0.3  # in decades of log10(Gamma), for the ridge finder
# ------------------------------------------------------------------------

os.chdir(path_data)

#%%

print("Import data")

title1 = r"$W$ = %i nm, $h$ = %i nm, $\epsilon_{\text{subs}} = %.2f$" %(W,h,epsi_substrate)
title2 = r"$\epsilon_{\text{SI}}$ = %.2f + i*%.1f " %(eps_wg,im_epsi1)

title = title1 + ", " + title2

name_new = 'rect_wg_SI_substrate_epsi%i_v_energy_N%i_W%inm_h%inm_L%inm_ze%inm.dat' %(epsi_substrate,N0,W,h,L0,ze)
tabla1_new = np.loadtxt(name_new, delimiter='\t',dtype=None)

# Split columns
energies = tabla1_new[:, 0]               ## photon energy (eV)
electron_energies_keV = tabla1_new[:, 1]  ## keV
EELS = tabla1_new[:, 2]

# === Identify unique values (file ordering: photon energy outer, electron energy inner) ===
energies_vals = np.unique(energies)
Eek_vals = np.unique(electron_energies_keV)

# === Reshape EELS into a 2D matrix (N_E x N_v) ===
EELS_2D = EELS.reshape(len(energies_vals), len(Eek_vals))

# === Velocities and n_e = c/v ===
Ee_eV = Eek_vals * 1e3  # keV -> eV
beta = np.sqrt(1 - (1 + Ee_eV / me_c2_eV)**(-2))
n_e = 1.0 / beta        # c/v, the effective index probed by each electron line

#%%

print("Interpolate in (E, c/v) and map to (k_y, E)")

# sort so that n_e increases (n_e decreases with electron energy)
idx = np.argsort(n_e)
n_sorted = n_e[idx]
G = EELS_2D[:, idx]

# floor the small negative numerical values and interpolate log10(Gamma)
G_floor = floor_rel * np.nanmax(G)
logG = np.log10(np.clip(G, G_floor, None))
spl = RectBivariateSpline(energies_vals, n_sorted, logG,
                          kx=spline_order, ky=spline_order, s=0)

E_fine = np.linspace(energies_vals.min(), energies_vals.max(), N_E_fine)
n_fine = np.linspace(n_sorted.min(), n_sorted.max(), N_n_fine)
logG_fine = spl(E_fine, n_fine)          # shape (N_E_fine, N_n_fine)
G_fine = 10**logG_fine

# curvilinear mesh in the dispersion plane: k_y = n_e * omega/c
E_grid, N_grid = np.meshgrid(E_fine, n_fine, indexing='ij')
Q_grid = N_grid * E_grid / aux           # 1/um

G_norm = G_fine / np.nanmax(G_fine)      # normalized to 1 for the colour scale

# arrays kept for the light/electron lines and the TE/TM section below
energy_new = E_fine
q_new = np.linspace(Q_grid.min(), Q_grid.max(), 400)

# --- optional: ridge = local maxima of Gamma vs n_e at each photon energy ---
ridge_q, ridge_E = [], []
if show_ridges:
    for i, E in enumerate(E_fine):
        pk, _ = find_peaks(logG_fine[i, :], prominence=ridge_prominence)
        ridge_q.extend(n_fine[pk] * E / aux)
        ridge_E.extend([E] * len(pk))
    ridge_q, ridge_E = np.array(ridge_q), np.array(ridge_E)

#%%

tamfig = [3.7,3]

tamletra = 14
tamtitle  = 4
tamnum = tamletra
tamlegend = tamletra-3
labelpady = 2
labelpadx = 3
pad = 3
mk = 1
ms = 2.5
hp = 0.3
length_marker = 0
dpi = 500
lw = 0.8

deltax,deltay = 3,8

values = tamfig,tamtitle,tamletra,tamnum,labelpadx,labelpady,pad,deltax,deltay

# electron lines (E = hbar v k_y)
v_array = beta * c
E_line_min = hb * np.min(v_array) * q_new
E_line_max = hb * np.max(v_array) * q_new
vmin_over_c = np.min(v_array)/c
vmax_over_c = np.max(v_array)/c

#%%  quick-look figure (full range, linear colour scale)

plt.figure(figsize=tamfig)
plt.pcolormesh(Q_grid, E_grid, G_fine, shading="gouraud", cmap="coolwarm")
plt.plot(q_new, aux*q_new, '-', lw=lw, color='white', label=r"$q = \omega/c$")  ## light line
plt.plot(q_new, E_line_min, '--', lw=lw, color='orange', label=r"$v_{\text{min}}/c$ = %.2f" %(vmin_over_c))
plt.plot(q_new, E_line_max, '--', lw=lw, color='orange', label=r"$v_{\text{max}}/c$ = %.2f" %(vmax_over_c))
plt.ylim(E_fine.min(), E_fine.max())
plt.xlim(Q_grid.min(), Q_grid.max())
plt.tick_params(labelsize=tamnum, length=2, width=1, direction="in", which='both', pad=pad)
cbar = plt.colorbar()
cbar.ax.set_title(r"$\Gamma$ (1/eV$\cdot$nm)", fontsize=tamletra)
cbar.ax.tick_params(labelsize=tamnum, length=2, width=1, direction="in", which='both', pad=pad)
plt.xlabel(r"Parallel wave vector $k_y$ ($1/\mu$m)", fontsize=tamletra, labelpad=labelpadx)
plt.ylabel(r"Photon energy (eV)", fontsize=tamletra, labelpad=labelpady)
plt.title(title, fontsize=tamletra-8)
plt.legend(loc=[0.55,0.0004], markerscale=1, fontsize=tamlegend, frameon=0, labelspacing=0.1, handletextpad=0.2, handlelength=1)
plt.savefig('EELS_disp_relation_h%inm_W%inm_epsi_substrate%i.png' %(h,W,epsi_substrate), bbox_inches='tight', pad_inches=0.01, format='png', dpi=dpi)
plt.show()

#%%  figure for the paper (Fig. 5b): log colour scale, light and electron lines

lw = 1.5
plt.figure(figsize=tamfig)
cmap = plt.get_cmap('coolwarm')
im = plt.pcolormesh(Q_grid, E_grid, G_norm, shading='gouraud', cmap=cmap,
                    norm=LogNorm(vmin=1e-3, vmax=1.0), rasterized=True)

q_line = q_new
for n, lab, col in [(n_subs, r'$n_{\text{sapphire}}$', "green"), (n_wg, r'$n_{\text{Si}}$', "green")]:
    plt.plot(q_line, aux*q_line/n, '-', lw=lw, color=col, label=lab)        # light lines E = hbar c q / n
# vacuum light line and 200 keV line, mentioned in Appendix B (uncomment to show)
# plt.plot(q_line, aux*q_line, '-', lw=lw, color='k', label='vacuum')
for E_keV, col in [(100, 'grey')]:              # e.g. [(100,'grey'), (200,'k')]
    b = np.sqrt(1 - (1 + E_keV*1e3/me_c2_eV)**-2)
    plt.plot(q_line, aux*b*q_line, '--', lw=lw, color=col, label=f'{E_keV} keV')

if show_ridges and len(ridge_q):
    plt.plot(ridge_q, ridge_E, '.', ms=1, color='k')

plt.xlim(1.75,15)
plt.xticks([2.5,5.0,7.5,10.0,12.5,15.0])
plt.ylim(0.25,1.25)
plt.tick_params(labelsize=tamnum, length=2, width=1, direction="in", which='both', pad=pad)

cbar = plt.colorbar(im, ax=plt.gca(), pad=0.02, fraction=0.046)
cbar.ax.tick_params(labelsize=tamnum, length=2, width=1, direction="in", which='both', pad=pad)
cbar.ax.set_title(r'$\Gamma$ (a.u.)', fontsize=tamletra)

plt.xlabel(r"Parallel wave vector $k_y$ ($1/\mu$m)", fontsize=tamletra, labelpad=labelpadx)
plt.ylabel(r"Photon energy (eV)", fontsize=tamletra, labelpad=labelpady)
plt.legend(loc="upper left", markerscale=1, fontsize=tamletra, frameon=0, labelspacing=0.1, handletextpad=0.2, handlelength=1)

# Export the interpolated mesh used in manuscript Fig. 5(b).
# Reference lines are evaluated at the same k_y values (the lines are linear).
fig5b_file = os.path.join(
    path_data, "Fig5b_guided_modes_Si_sapphire_W%gnm_h%gnm_b%gnm.txt" % (W, h, ze)
)
fig5b_q = Q_grid.ravel(order="C")
fig5b_beta100 = np.sqrt(1 - (1 + 100e3/me_c2_eV)**-2)
fig5b_header = "\n".join([
    "Fig. 5(b): EELS dispersion map of a rectangular silicon waveguide on sapphire.",
    "Column 1: Parallel wave vector k_y [um^-1].",
    "Column 2: Photon energy hbar*omega [eV] of the EELS mesh point.",
    "Column 3: Normalized EELS Gamma/max(Gamma) [dimensionless, a.u.], as plotted.",
    "Column 4: Sapphire light-line photon energy hbar*c*k_y/n_sapphire [eV].",
    "Column 5: Silicon light-line photon energy hbar*c*k_y/n_Si [eV].",
    "Column 6: 100 keV electron-line photon energy hbar*c*beta_100*k_y [eV].",
    "Columns 4-6 sample the plotted straight reference lines at Column 1 wave vectors.",
    "W = %g nm; h = %g nm; b = %g nm; N = %i; virtual geometry L = %g nm."
    % (W, h, ze, N0, L0),
    "Relative permittivities: silicon = %g + i*%g; sapphire = %g; air = 1."
    % (eps_wg, im_epsi1, epsi_substrate),
    "Reference-line indices: n_Si = %.16g; n_sapphire = %.16g; beta_100 = %.16g."
    % (n_wg, n_subs, fig5b_beta100),
    "Interpolation: spline of log10(EELS) in (photon energy, c/v); order = %i."
    % spline_order,
    "EELS floor before log interpolation = %.16e [eV^-1 nm^-1]; "
    "normalization maximum after interpolation = %.16e [eV^-1 nm^-1]."
    % (G_floor, np.nanmax(G_fine)),
    "Mesh shape = (%i, %i); C order: c/v varies fastest at fixed photon energy."
    % Q_grid.shape,
    "Full plotted mesh is retained, including points outside the visible axes.",
    "Visible axes: k_y = 1.75 to 15 um^-1; photon energy = 0.25 to 1.25 eV.",
    "Logarithmic colour limits: normalized EELS = 1e-3 to 1.",
    "k_y[um^-1]\tPhoton_energy[eV]\tEELS_normalized[dimensionless]\t"
    "Sapphire_light_line[eV]\tSilicon_light_line[eV]\tElectron_100keV_line[eV]",
])
np.savetxt(
    fig5b_file,
    np.column_stack((
        fig5b_q, E_grid.ravel(order="C"), G_norm.ravel(order="C"),
        aux*fig5b_q/n_subs, aux*fig5b_q/n_wg, aux*fig5b_beta100*fig5b_q,
    )),
    fmt="%.16e", delimiter="\t", header=fig5b_header,
)
print("Saved Fig. 5(b) data to:", fig5b_file)

plt.savefig('EELS_disp_relation_zoom_h%inm_W%inm_epsi_substrate%i_v2.png' %(h,W,epsi_substrate), bbox_inches='tight', pad_inches=0.01, format='png', dpi=dpi)
plt.savefig('EELS_disp_relation_zoom_h%inm_W%inm_epsi_substrate%i_v2.pdf' %(h,W,epsi_substrate), bbox_inches='tight', pad_inches=0.01, format='pdf', dpi=dpi)
plt.show()

#%%

## TE and TM modes

# --- parameters (use your existing ones) ---
eps_core = eps_wg + 1j*im_epsi1    # waveguide permittivity (constant)
eps_top  = 1.0                     # air
eps_sub  = epsi_substrate          # substrate
n1 = np.sqrt(np.real(eps_core))
n2 = np.sqrt(eps_top)
n3 = np.sqrt(eps_sub)

h_um = h * 1e-3              # height in µm  (h in nm in your code)

# --- TE and TM asymmetric slab characteristic equation (vertical confinement) ---
print("Define the solver for the TM and TE modes")

def solve_slab_TE(k0, n_core, n_clad1, n_clad2, t):
    bmin = k0*max(n_clad1,n_clad2)*1.0001
    bmax = k0*n_core*0.9999
    def f(beta):
        ky   = np.sqrt((n_core*k0)**2 - beta**2)
        kap1 = np.sqrt(beta**2 - (n_clad1*k0)**2)
        kap2 = np.sqrt(beta**2 - (n_clad2*k0)**2)
        return np.tan(ky*t) - ((kap1+kap2)*ky)/(ky**2 - kap1*kap2)
    try:
        return brentq(f, bmin, bmax)
    except:
        return np.nan

def solve_slab_TM(k0, n_core, n_clad1, n_clad2, t):
    bmin = k0*max(n_clad1,n_clad2)*1.0001
    bmax = k0*n_core*0.9999
    def f(beta):
        ky   = np.sqrt((n_core*k0)**2 - beta**2)
        kap1 = np.sqrt(beta**2 - (n_clad1*k0)**2)
        kap2 = np.sqrt(beta**2 - (n_clad2*k0)**2)
        kap1t = kap1*(n_core**2/n_clad1**2)
        kap2t = kap2*(n_core**2/n_clad2**2)
        return np.tan(ky*t) - ((kap1t+kap2t)*ky)/(ky**2 - kap1t*kap2t)
    try:
        return brentq(f, bmin, bmax)
    except:
        return np.nan


# k0 in 1/µm on your energy grid
k0_um = energy_new / (hb*c)

# Step 1: vertical effective index
beta_vert_TE = np.array([
    solve_slab_TE(k, n1, n2, n3, h_um) for k in k0_um
])
n_eff_vert_TE = beta_vert_TE / k0_um

# Step 2: horizontal confinement using n_eff_vert as new core index
beta_rect_TE = np.array([
    solve_slab_TE(k, n_eff_vert_TE[i], 1.0, 1.0, W*1e-3)
    for i,k in enumerate(k0_um)
])
n_eff_rect_TE = beta_rect_TE / k0_um

# final β(E) to plot:
beta_TE_rect = n_eff_rect_TE * k0_um
