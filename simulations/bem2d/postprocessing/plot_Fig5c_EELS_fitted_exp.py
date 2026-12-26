
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
@author: leila
plot the EELS of a rectangular waveguide
on top of substrate
with epsilon= 12.25 + i*0.2
we increase the losses to decrease the L
of the virtual geometry needed to converge 
    (read notes)
    
fit the EELS with an exponential 

"""
import numpy as np
import os
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d

path_basic = os.getcwd()
os.chdir(path_basic)

from global_constants import constants 
hb,c,alpha,me_c2_eV = constants()
aux = hb*c
epsi1, epsi3 = 1, 1

path_data = os.path.join(path_basic, 'datfiles_EELS')

list_colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', 
               '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']

path_data2 = os.path.join(path_basic, 'datfiles_EELS/along_z')

#%%

tamfig =  [3.42,3.2]
tamfig = [3.5,3]
tamfig = [3.56,3]
tamletra = 14
tamletra = 14
tamtitle  = 6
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

# //     N   = the total number of parametrization points is N+50
# //     w   = total width of wg     || x
# //     h   = total thickness of wg  || y
# //     ze  = impact parameter is h/2+ze. ze distance between electron and wg surface  

W=500 # nm
h=300 ## nm

N=500 ### plot vs L for N = N0
L=500 ## plot vs N for L = L0 for mode = mode0 because mode0 has negative EELS
 
## energy list for EELS vs z ##
step2=0.0005 #integration over freq
list_energy_mode_1 = np.arange(0.4, 0.8 + step2 , step2)
list_energy_mode_2 = np.arange(0.85, 1.5685 + step2 , step2)

mode_for_fitting_exp = 1
if mode_for_fitting_exp == 1: 
    energy = 0.613
elif mode_for_fitting_exp == 2:
    energy =  1.2305
    
step_energy = 0.0005  ## fitting EELS vs z with exponential for all frequencies 

epsi_substrate=3.13
Ee_electron_keV = 100
Ee_electron = Ee_electron_keV*1e3
me_c2_eV = 510998.95069  ## me*c**2 in eV
beta = np.sqrt( 1- (1 + Ee_electron/me_c2_eV)**(-2) )  ## beta = v/c
gamma_e = 1/np.sqrt(1-epsi1*beta**2) ## gamma lorentz
ze = 50

xe = 0

perdidas = 2 ## label of the file in bem2d 
im_epsi1 = perdidas*0.1 

labelx=r'Photon energy $\hbar\omega$ (eV)'
labely=r'$d\Gamma$/$dy$ ($10^{-4}$/eV$\cdot$nm)'
labely=r'$\Gamma(b,\omega)$ (eV$^{-1}$ $\mu$m$^{-1}$)'
extra_cte = 1e3
title = r'$W$ = %i nm, $h$ = %i nm, $z_{\rm e}$ = %i nm, $E_{\rm e}$ = %i keV, Im($\epsilon$) = %.1f' %(W,h,ze,Ee_electron_keV,im_epsi1)

#%% 

os.chdir(path_data2)
mode = mode_for_fitting_exp
print('Plot EELS vs z fitted with a exponential for a fixed energy, the resonance of the mode = %i' %(mode_for_fitting_exp))

from scipy.optimize import curve_fit

def fit_exponential(z, amp, k_par_times_w):
    z_norm_w = z/W
    fit = amp*np.exp(-2*k_par_times_w*(z_norm_w-h/W)) 
    return fit 


labelx2 = r'Impact parameter $b$ (nm)' 
title = r'$W$ = %i nm, $h$ = %i nm, L = %i nm, $E_{\rm e}$ = %i keV, Im($\epsilon$) = 0.2' %(W,h,L,Ee_electron_keV)
info = 'substrate_epsi%i_N%i_w%inm_h%inm_xe%inm_Ee%ikeV' %(epsi_substrate,N,W,h,xe,Ee_electron_keV)


energy1 = 0.613 
energy2 =  1.2305
plt.figure(figsize=tamfig)

# Collect the numerical and fitted curves for manuscript Fig. 5(b).
fig5b_columns = []
fig5b_header = [
    "Fig. 5(b): Spatial decay of EELS and exponential fits for modes 1 and 2.",
    "W = %g nm; h = %g nm; electron kinetic energy = %g keV; "
    "substrate relative permittivity = %g; N = %i; virtual geometry L = %g nm."
    % (W, h, Ee_electron_keV, epsi_substrate, N, L),
    "Impact parameter b = z-h [nm], as plotted.",
    "EELS values include the plotted factor %g converting nm^-1 to um^-1." % extra_cte,
    "Each curve has its own b/EELS column pair; rows of different pairs need not share b.",
    "NaN pads shorter column pairs; no interpolation or extrapolation is applied.",
    "Fit: Gamma(b) = A_fit*exp(-2*(kappa*W)*b/W).",
]
fig5b_labels = []
for mode_index, energy in enumerate([energy1,energy2], start=1):
    name3 = 'rect_wg_SI_substrate_epsi%i_vs_z_N%i_W%inm_h%inm_L%inm_Ee%ikeV_xe0.00_energy%.4f.dat' %(epsi_substrate,N,W,h,L,Ee_electron_keV,energy) ## virtual geometry
    #name3 = 'EELS_comsol2_spectrum_N%i_W%inm_h%inm_L%inm_Ee%ikeV_mode%i.dat' %(N0,W,h,L,Ee_electron_keV,mode) ## virtual geometry
    
    #name3 = 'EELS_N%i_W%inm_h%inm_L%inm_R%inm_Ee%ikeV.dat' %(N,W,h,L,R,Ee_electron_keV) ## virtual geometry
    
    try:
        tabla1 = np.loadtxt(name3, delimiter=' ',dtype=None)
        tabla1_2 = np.transpose(tabla1)
    except (ValueError, FileNotFoundError):
        tabla1 = np.loadtxt(name3, delimiter='\t',dtype=None)
        tabla1_2 = np.transpose(tabla1)
      
    listeV = tabla1_2[0]
    list_z = tabla1_2[3]
    listEELS = tabla1_2[4]
    
    x_data = list_z[1:-1]
    y_data = listEELS[1:-1]
    
    init_conditions = (listEELS[1], 0.001)
    # init_conditions = (max(y_data)-min(y_data), 2, min(y_data))
    # ------------------------
    # Fit curve
    # ------------------------
    popt, pcov = curve_fit(fit_exponential, x_data, y_data, p0=init_conditions)
    A_fit, k_par_times_W_fit = popt
    x_fit = np.linspace(min(x_data), max(x_data), 1000)
    y_fit = fit_exponential(x_fit, *popt)

    fig5b_columns.extend([
        np.asarray(list_z[1:-1])-h,
        np.asarray(listEELS[1:-1])*extra_cte,
        np.asarray(x_fit)-h,
        np.asarray(y_fit)*extra_cte,
    ])
    first_column = 4*(mode_index-1)+1
    fig5b_header.extend([
        "Mode %i: photon energy = %g eV; A_fit = %.16e [eV^-1 um^-1]; "
        "kappa*W = %.16e [dimensionless]."
        % (mode_index, energy, A_fit*extra_cte, k_par_times_W_fit),
        "Column %i: Impact parameter b [nm] for mode %i numerical data."
        % (first_column, mode_index),
        "Column %i: Mode %i numerical EELS [eV^-1 um^-1] at %g eV (solid curve)."
        % (first_column+1, mode_index, energy),
        "Column %i: Impact parameter b [nm] for mode %i exponential fit."
        % (first_column+2, mode_index),
        "Column %i: Mode %i fitted EELS [eV^-1 um^-1] at %g eV (dashed curve)."
        % (first_column+3, mode_index, energy),
    ])
    fig5b_labels.extend([
        "b_data_mode%i[nm]" % mode_index,
        "EELS_data_mode%i[eV^-1_um^-1]" % mode_index,
        "b_fit_mode%i[nm]" % mode_index,
        "EELS_fit_mode%i[eV^-1_um^-1]" % mode_index,
    ])
    
    
    ############### interpolation of P(omega) as a function of z ###############
    EELS_vs_z = interp1d(list_z, listEELS)
                
    
    
    if energy == energy1:
        plt.plot(np.array(list_z[1:-1])-h, np.array(listEELS[1:-1])*extra_cte,'-',lw=1.8,color = list_colors[0],alpha = 0.7, label = 'mode = 1')
        plt.plot(np.array(x_fit)-h, np.array(y_fit)*extra_cte, '--',lw=1.8,color = list_colors[0])
    else:
        plt.plot(np.array(list_z[1:-1])-h, np.array(listEELS[1:-1])*extra_cte,'-',lw=1.8,color = list_colors[1],alpha = 0.7, label = 'mode = 2') ## r'$\hbar\omega$ = %.2f eV' %(energy)
        plt.plot(np.array(x_fit)-h, np.array(y_fit)*extra_cte, '--',lw=1.8,color = list_colors[1], label="Exponential fit")


# Write one table for the complete first plot.
fig5b_table = np.full((max(len(column) for column in fig5b_columns),
                       len(fig5b_columns)), np.nan)
for column_index, column in enumerate(fig5b_columns):
    fig5b_table[:len(column), column_index] = column
fig5b_file = os.path.join(
    path_data2, "Fig5c_EELS_spatial_decay_and_fits_W%gnm_h%gnm_Ee%gkeV.txt"
    % (W, h, Ee_electron_keV)
)
np.savetxt(
    fig5b_file, fig5b_table, fmt="%.16e", delimiter="\t",
    header="\n".join(fig5b_header + ["\t".join(fig5b_labels)]),
)
print("Saved Fig. 5(c) data to:", fig5b_file)

plt.plot([],[],color ="white",label = r"$\mathcal{E} = %i$ keV" %(Ee_electron_keV))
# plt.title(title,fontsize=tamtitle)
plt.xlabel(labelx2,fontsize=tamletra,labelpad =labelpadx)
plt.ylabel(labely,fontsize=tamletra,labelpad =labelpady)

# plt.plot([h+ze-h],[EELS_vs_z(h+ze)*extra_cte],'o',color = 'black')
plt.tick_params(labelsize = tamnum, length = 2 , width=1, direction="in",which = 'both', pad = pad)
plt.legend(loc = 'best',markerscale=2,fontsize=tamlegend,frameon=0,handletextpad=0.2, handlelength=1)
plt.xticks(np.arange(0,450,50),["0", "", "100", "", "200", "", "300", "","400"])
plt.tight_layout()
plt.savefig('EELS_vs_z_mode%i_N%i.png'%(mode,N),bbox_inches='tight',pad_inches = 0.01, format='png', dpi=dpi)
plt.savefig('EELS_vs_z_mode%i_N%i.pdf'%(mode,N),bbox_inches='tight',pad_inches = 0.01, format='pdf', dpi=dpi)
plt.show()

#%% 

print('Plot the parameters of the fit as as function of energy')
#list_integration_over_z = []
list_A_fit_mode_1 = []
list_k_par_times_W_fit_mode_1 = []

for energy in list_energy_mode_1:
    
    energy = np.round(energy,8)
    name3 = "rect_wg_SI_substrate_epsi%i_vs_z_N%i_W%inm_h%inm_L%inm_Ee%ikeV_xe0.00_energy%.4f.dat" %(epsi_substrate,N,W,h,L,Ee_electron_keV,energy) ## virtual geometry
    #name3 = 'EELS_comsol2_spectrum_N%i_W%inm_h%inm_L%inm_Ee%ikeV_mode%i.dat' %(N0,W,h,L,Ee_electron_keV,mode) ## virtual geometry

    #name3 = 'EELS_N%i_W%inm_h%inm_L%inm_R%inm_Ee%ikeV.dat' %(N,W,h,L,R,Ee_electron_keV) ## virtual geometry

    try:
        tabla1 = np.loadtxt(name3, delimiter=' ',dtype=None)
        tabla1_2 = np.transpose(tabla1)
    except (ValueError, FileNotFoundError):
        tabla1 = np.loadtxt(name3, delimiter='\t',dtype=None)
        tabla1_2 = np.transpose(tabla1)
      
    listeV = tabla1_2[0]
    list_z = tabla1_2[3]
    listEELS = tabla1_2[4]

    x_data = list_z[1:-1]
    y_data = listEELS[1:-1]

    init_conditions = (listEELS[1], 0.001)
    # init_conditions = (max(y_data)-min(y_data), 2, min(y_data))
    # ------------------------
    # Fit curve
    # ------------------------
    popt, pcov = curve_fit(fit_exponential, x_data, y_data, p0=init_conditions)
    A_fit, k_par_times_W_fit = popt
    
    list_k_par_times_W_fit_mode_1.append(k_par_times_W_fit)
    list_A_fit_mode_1.append(A_fit)
    print(pcov)
    

list_A_fit_mode_2 = []
list_k_par_times_W_fit_mode_2 = []
for energy in list_energy_mode_2:
    
    energy = np.round(energy,8)
    name3 = "rect_wg_SI_substrate_epsi%i_vs_z_N%i_W%inm_h%inm_L%inm_Ee%ikeV_xe0.00_energy%.4f.dat" %(epsi_substrate,N,W,h,L,Ee_electron_keV,energy) ## virtual geometry
    #name3 = 'EELS_comsol2_spectrum_N%i_W%inm_h%inm_L%inm_Ee%ikeV_mode%i.dat' %(N0,W,h,L,Ee_electron_keV,mode) ## virtual geometry

    #name3 = 'EELS_N%i_W%inm_h%inm_L%inm_R%inm_Ee%ikeV.dat' %(N,W,h,L,R,Ee_electron_keV) ## virtual geometry

    try:
        tabla1 = np.loadtxt(name3, delimiter=' ',dtype=None)
        tabla1_2 = np.transpose(tabla1)
    except (ValueError, FileNotFoundError):
        tabla1 = np.loadtxt(name3, delimiter='\t',dtype=None)
        tabla1_2 = np.transpose(tabla1)
      
    listeV = tabla1_2[0]
    list_z = tabla1_2[3]
    listEELS = tabla1_2[4]

    x_data = list_z[1:-1]
    y_data = listEELS[1:-1]

    init_conditions = (listEELS[1], 0.001)
    # init_conditions = (max(y_data)-min(y_data), 2, min(y_data))
    # ------------------------
    # Fit curve
    # ------------------------
    popt, pcov = curve_fit(fit_exponential, x_data, y_data, p0=init_conditions)
    A_fit, k_par_times_W_fit = popt
    
    list_k_par_times_W_fit_mode_2.append(k_par_times_W_fit)
    list_A_fit_mode_2.append(A_fit)
    print(pcov)

print("Save fit parameters as a function of energy")
name_file = "fitted_parameters_mode1_%s.txt" %(info)
header = 'energy (eV)     A_fit     kappa*w'
table = np.column_stack((list_energy_mode_1, list_A_fit_mode_1, list_k_par_times_W_fit_mode_1))
# Save parameters
np.savetxt(name_file, table, fmt='%.10f', delimiter='\t', header = header, encoding=None)

print("Save fit parameters as a function of energy")
name_file = "fitted_parameters_mode2_%s.txt" %(info)
header = 'energy (eV)     A_fit     kappa*w'
table = np.column_stack((list_energy_mode_2, list_A_fit_mode_2, list_k_par_times_W_fit_mode_2))
# Save parameters
np.savetxt(name_file, table, fmt='%.10f', delimiter='\t', header = header, encoding=None)


#%%

Nint = 1e3

list_A_fit_interp_mode1 =  interp1d(list_energy_mode_1, list_A_fit_mode_1)
list_energy_int_mode1 = np.linspace(np.min(list_energy_mode_1), np.max(list_energy_mode_1),int(len(list_energy_mode_1)*Nint))

list_A_fit_interp_mode2 =  interp1d(list_energy_mode_2, list_A_fit_mode_2)
list_energy_int_mode2 = np.linspace(np.min(list_energy_mode_2), np.max(list_energy_mode_2),int(len(list_energy_mode_2)*Nint))

title = r'$W$ = %i nm, $h$ = %i nm, L = %i nm, $E_{\rm e}$ = %i keV, Im($\epsilon$) = 0.2' %(W,h,L,Ee_electron_keV)
#plt.figure(figsize=[4,3.5])
plt.figure(figsize=[3.3,3])
plt.title("",fontsize=tamtitle)
plt.xlabel(labelx,fontsize=tamletra,labelpad =labelpadx)
plt.ylabel(r'$A$ (eV$^{-1}$ $\mu$m$^{-1}$)',fontsize=tamletra,labelpad =labelpady)
plt.plot(list_energy_int_mode1, np.array(list_A_fit_interp_mode1(list_energy_int_mode1))*1e3, lw = lw,label = "mode 1")
plt.plot(list_energy_int_mode2, np.array(list_A_fit_interp_mode2(list_energy_int_mode2))*1e3, lw = lw,label = "mode 2")
#plt.plot(list_energy, list_k_par_times_W_fit, label=r"$\kappa\cdot W$ from fit")
plt.tick_params(labelsize = tamnum, length = 2 , width=1, direction="in",which = 'both', pad = pad)
plt.legend(loc = 'best',markerscale=2,fontsize=tamlegend,frameon=0,handletextpad=0.2, handlelength=1)

print(np.mean(list_k_par_times_W_fit_mode_1), np.std(list_k_par_times_W_fit_mode_1))
print(np.mean(list_k_par_times_W_fit_mode_2), np.std(list_k_par_times_W_fit_mode_2))
plt.xticks(np.arange(0.5,1.75,0.25))
plt.tight_layout()
#plt.yscale("log")
plt.savefig("fit_parameters_vs_energy" + info + ".png",bbox_inches='tight',pad_inches = 0.01, format='png', dpi=dpi)
plt.savefig("fit_parameters_vs_energy" + info + ".pdf",bbox_inches='tight',pad_inches = 0.03, format='pdf', dpi=dpi)
plt.show()

#%%
