
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
@author: leila
plot the EELS of a rectangular waveguide
on top of substrate (sapphire) of epsilon = 3.13
with epsilon= 12.25 + i*0.2
we increase the losses to decrease the L
of the virtual geometry needed to converge 
    (read notes)

Exports Fig. 3(b) to one Fig3b_*.txt table with column descriptions and units.

"""
import numpy as np
import os
import matplotlib.pyplot as plt
from scipy.signal import find_peaks
from fit_peaks import find_width_of_peak
import pandas as pd
import ast

path_basic = os.getcwd()
os.chdir(path_basic)

from global_constants import constants 
hb,c,alpha,me_c2_eV = constants()
aux = hb*c
epsi1, epsi3 = 1, 1

path_data = os.path.join(path_basic, 'datfiles_EELS')

list_colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', 
               '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']

check_convergency = 0
compare_comsol = 0
find_width_of_mode = 0 ## fit with lorenztian and find delta omega 
                       ## to do a thinner calculation of the EELS vs z around the modes

#%%

tamfig = [4.5,3.5]
tamfig = [4,3]
tamfig2 = [3.55,3]
tamfig2 = [3.69,3]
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

listL = [500]
N0=500 ### plot vs L for N = N0
L0=1000 ## plot vs N for L = L0 for mode = mode0 because mode0 has negative EELS
L0=500

Ee_electron_keV = 161
Ee_electron_keV = 100
Ee_electron_keV = 80
Ee_electron_keV = 90

Ee_electron = Ee_electron_keV*1e3
me_c2_eV = 510998.95069  ## me*c**2 in eV
beta = np.sqrt( 1- (1 + Ee_electron/me_c2_eV)**(-2) )  ## beta = v/c
gamma_e = 1/np.sqrt(1-epsi1*beta**2) ## gamma lorentz
ze = 50

xticks1=[0.70,0.75,0.80,0.85]
xticks2=[0.30,0.35,0.40]
xticks3=[1.45,1.50,1.55,1.60]


perdidas = 5 ## label of the file in bem2d 
im_epsi1 = perdidas*0.1 


labelx=r'Photon energy $\hbar\omega$ (eV)'
labely1=r'$d\Gamma$/$dy$ ($10^{-4}$ eV$^{-1}$ nm$^{-1}$)'
labely1=r'$d\Gamma$/$dy$ (eV$^{-1}$ $\mu$m$^{-1}$)'
labely1=r'$\Gamma(b,\omega)$ (eV$^{-1}$ $\mu$m$^{-1}$)'

extra_cte = 1e3
labely=r'd$\Gamma$/d$y$ (1/eV$\cdot$nm)'
title = r'$W$ = %i nm, $h$ = %i nm, $z_{\rm e}$ = %i nm, $E_{\rm e}$ = %i keV, Im($\epsilon$) = %.1f' %(W,h,ze,Ee_electron_keV,im_epsi1)
os.chdir(path_data)

## convert comsol data
comsol_to_bem2d_units_YINA = 2.4341348*1e-4 ## e**2/hb in SI (Ampere/Volts)
comsol_to_bem2d_units = comsol_to_bem2d_units_YINA*1e-9 ## from Yina <----
comsol_to_bem2d_units_energy = 4.135667696*1e-15

list_energies = [150,180,200]

list_energies = [50,80,90,100]

list_energies = [80,90,100]

#%%

print('Extract info of the modes from data_modes.txt')

# Step 1: Read file, skipping comment lines
with open("data_modes_SI_in_sapphire.txt", "r") as f:
    lines = [line.strip() for line in f if not line.startswith("##") and line.strip()]

# Step 2: Split the remaining data line into parts
data_parts = lines[0].split('\t')  # assuming tab-separated

# Step 3: Convert each string like '[500, 200]' into actual Python lists
parsed_parts = [ast.literal_eval(part) for part in data_parts]

# Step 4: Assign names for clarity (customize as needed)
width_height = parsed_parts[0]
w1 = parsed_parts[1]
w2 = parsed_parts[2]

# Step 5: Put into DataFrame (optional but handy)
df = pd.DataFrame({
    "width": [width_height[0]],
    "height": [width_height[1]],
    "w1_left": [w1[0]],
    "w1_right": [w1[1]],
    "w1": [w1[2]],
    "w2_left": [w2[0]],
    "w2_right": [w2[1]],
    "w2": [w2[2]],
})

if width_height == [W,h]:
    x_left_limits = np.array([w1[0], w2[0]])
    x_right_limits = np.array([w1[1], w2[1]])

def lorentzian(x, A, x0, gamma, offset):
    return A * gamma**2 / ((x - x0)**2 + gamma**2) + offset

#%%
ind0=28
step2 = 0.001
epsi_substrate=3.13
L0=500
 

 
L1=700
L1=400
L2=1000
title = r'$W$ = %i nm, $h$ = %i nm, $\epsilon_{subs} = %i$, $z_{\rm e}$ = %i nm, $E_{\rm e}$ = %i keV, Im($\epsilon$) = %.1f' %(W,h,epsi_substrate,ze,Ee_electron_keV,im_epsi1)
title= ""
plt.figure(figsize=tamfig2)
plt.title(title,fontsize=tamtitle)
plt.xlabel(labelx,fontsize=tamletra,labelpad =labelpadx)
plt.ylabel(labely1,fontsize=tamletra,labelpad =labelpady)

name_new = 'rect_wg_SI_substrate_epsi%i_N%i_W%inm_h%inm_L%inm_Ee%ikeV_ze%inm.dat' %(epsi_substrate,N0,W,h,L0,Ee_electron_keV,ze) 
name_new1 = 'rect_wg_SI_substrate_epsi%i_N%i_W%inm_h%inm_L%inm_Ee%ikeV_ze%inm.dat' %(epsi_substrate,N0,W,h,L1,Ee_electron_keV,ze) 
name_new2 = 'rect_wg_SI_substrate_epsi%i_N%i_W%inm_h%inm_L%inm_Ee%ikeV_ze%inm.dat' %(epsi_substrate,N0,W,h,L2,Ee_electron_keV,ze) 

try:
    tabla1_new = np.loadtxt(name_new, delimiter='\t',dtype=None)
    tabla1_2_new = np.transpose(tabla1_new)
    listeV_new = tabla1_2_new[0]
    listEELS_new = tabla1_2_new[1]
 
    if check_convergency == 1: 
        label0 = r"$L=%i$ nm" %(L0)
    else:
        label0 = "BEM2D"
    label0 = r"$W$ = %.1f $\mu$m, $h$ = %.1f $\mu$m" %(W*1e-3,h*1e-3)
    
    peaks, _ = find_peaks(listEELS_new , height = np.max(listEELS_new)*0.1)
    #plt.plot(listeV_new[peaks],  np.array(listEELS_new[peaks])*extra_cte, "x",color = list_colors[0])
except (ValueError, FileNotFoundError) as error:
    print(error)
    
if find_width_of_mode == 1: 
    sorted_index = np.argsort( listEELS_new[peaks])
    list_index_peaks = peaks[sorted_index]
    listx_peaks_sorted = listeV_new[peaks[sorted_index]] ## sorted modes 
    
    for j in range(len(peaks)):
        index_peak = list_index_peaks[j]
        index_peak0 = int(index_peak*0.8)
        index_peak1 = int(index_peak*1.2)
        listx = listeV_new[index_peak0:index_peak1]
        listy = listEELS_new[index_peak0:index_peak1]
        index_mode = -1
        plot_figure = 0
        results = find_width_of_peak(listx,listy,index_mode,title,plot_figure)
        
        x_left, x_right, A_fit, x0_fit, gamma_fit, offset_fit, lorentzian_integral, fit_success, (x_integrate, popt1) = results['dataset1']
        
        print(j, "W = %i nm"%(W), "h = %i nm"%(h), "Ee = %i keV"%(Ee_electron_keV), np.round(x_left,4), np.round(x_right,4), np.round(x0_fit,4))
        x_lorentzian = np.arange(x_left, x_right + step2, step2)
        function_lorentzian =  lorentzian(x_lorentzian, A_fit, x0_fit, gamma_fit, offset_fit)
        
        plt.plot(x_lorentzian, np.array(function_lorentzian)*extra_cte, "-",color = list_colors[1])
        
        label1 = r"$\hbar\omega_0 = %.3f$ eV" %(x0_fit)
        plt.plot(listeV_new[ind0:-1], np.array(listEELS_new[ind0:-1])*extra_cte,'-',lw=lw,color = list_colors[0] , label = label1)
else:
    plt.plot(listeV_new[ind0:-1], np.array(listEELS_new[ind0:-1])*extra_cte,'-',lw=lw,color = list_colors[0] )
        
if check_convergency == 1:
    try:
        tabla1_new = np.loadtxt(name_new1, delimiter='\t',dtype=None)
        tabla1_2_new = np.transpose(tabla1_new)
        listeV_new = tabla1_2_new[0]
        listEELS_new = tabla1_2_new[1]
     
        plt.plot(listeV_new[ind0:-1], np.array(listEELS_new[ind0:-1])*extra_cte,'-',lw=lw,color = list_colors[1] ,label = r"$L=%i$ nm" %(L1))
     
    except (ValueError, FileNotFoundError) as error:
        print(error)
        
    try:
        tabla1_new = np.loadtxt(name_new2, delimiter='\t',dtype=None)
        tabla1_2_new = np.transpose(tabla1_new)
        listeV_new = tabla1_2_new[0]
        listEELS_new = tabla1_2_new[1]
     
        plt.plot(listeV_new[ind0:-1], np.array(listEELS_new[ind0:-1])*extra_cte,'-',lw=lw,color = list_colors[2] ,label = r"$L=%i$ nm" %(L2))
     
    except (ValueError, FileNotFoundError) as error:
        print(error)

if compare_comsol == 1: 
    
    name_COMSOL = "EELS_COMSOL_sapphire_W%inm_h%inm_Ee%ikeV_ze%inm.txt" %(W,h,Ee_electron_keV,ze)
    #name3 = 'EELS_N%i_W%inm_h%inm_L%inm_R%inm_Ee%ikeV.dat' %(N,W,h,L,R,Ee_electron_keV) ## virtual geometry
    try:
        data = np.loadtxt(name_COMSOL, skiprows=1)
    
        # First column = frequency (Hz), second column = computed values
        freq_THz_comsol = data[:, 0]
        energy_comsol = np.array(freq_THz_comsol)*(comsol_to_bem2d_units_energy)
        EELS_comsol_SI = data[:, 1]
        EELS_comsol = np.array(EELS_comsol_SI)*comsol_to_bem2d_units
        
        plt.plot(energy_comsol, np.array(EELS_comsol)*extra_cte,'.',lw=lw,color = list_colors[3],alpha = 0.8 ,label = "COMSOL")
        
    except (ValueError, FileNotFoundError) as error:
        print(error)
    
plt.tick_params(labelsize = tamnum, length = 2 , width=1, direction="in",which = 'both', pad = pad)
# plt.ylim(-1e-4*1.3,np.max(listEELS)*1.1)
# plt.yticks(np.arange(0,0.0008,0.0001),['0.0000','','0.0002','','0.0004','','0.0006',''])
# plt.yscale('log')
plt.xticks(np.arange(0.5,3,0.5))
plt.legend(loc = 'best',markerscale=1,fontsize=tamlegend-6,frameon=0,handletextpad=0.2, handlelength=1)
plt.tight_layout()
plt.savefig('EELS_compared_comsol_W%inm_h%inm_Ee%ikeV.png'%(W,h,Ee_electron_keV),bbox_inches='tight',pad_inches = 0.01, format='png', dpi=dpi)
plt.savefig('EELS_compared_comsol_W%inm_h%inm_Ee%ikeV.pdf'%(W,h,Ee_electron_keV),bbox_inches='tight',pad_inches = 0.01, format='pdf', dpi=dpi)
plt.show()


#%%
tamfig2 = [3.56,3]
plot_vs_energies = 1

ind0 = 15


header = "# Column 1: Electron energy loss hbar*omega [eV] \n # Column 2: EELS per unit path length [eV^-1 um^-1] for %i keV \n # Column 3: EELS per unit path length [eV^-1 um^-1] for %i keV # Column 4: EELS per unit path length [eV^-1 um^-1] for %i keV"    %(list_energies[0],list_energies[1],list_energies[2])

table_data = []
lw = 2
E_start = 0.42
if plot_vs_energies: 
    
    
    plt.figure(figsize=tamfig2)
    plt.title(title,fontsize=tamtitle)
    plt.xlabel(labelx,fontsize=tamletra,labelpad =labelpadx)
    plt.ylabel(labely1,fontsize=tamletra,labelpad =labelpady)
    
    # Collect exactly the points plotted for each electron energy.
    fig3b_curves = {}
    plt.plot([],[],color = "white",label = r"$b_{\text{fixed}} = %i$ nm" %(ze))
    for Ee_electron_keV in list_energies:
    
        name_new = 'rect_wg_SI_substrate_epsi%i_N%i_W%inm_h%inm_L%inm_Ee%ikeV_ze%inm.dat' %(epsi_substrate,N0,W,h,L0,Ee_electron_keV,ze) 
        try:
            tabla1_new = np.loadtxt(name_new, delimiter='\t',dtype=None)
            tabla1_2_new = np.transpose(tabla1_new)
            listeV_new = tabla1_2_new[0]
            listEELS_new = tabla1_2_new[1]
            
            zero_eV = np.abs(np.array(listeV_new) - E_start)
            ind0 = np.argmin(zero_eV)
 
         
            plt.plot(listeV_new[ind0:-1], np.array(listEELS_new[ind0:-1])*extra_cte,'-',lw=lw,label = r"$\mathcal{E}_0$ = %i keV" %(Ee_electron_keV)  )
 
            fig3b_curves[Ee_electron_keV] = pd.Series(
                np.asarray(listEELS_new[ind0:-1]) * extra_cte,
                index=listeV_new[ind0:-1],
            )

            #plt.plot(listeV_new[peaks],  np.array(listEELS_new[peaks])*extra_cte, "x",color = list_colors[0])
        except (ValueError, FileNotFoundError) as error:
            print(error)
            
        if Ee_electron_keV == list_energies[0]:
        
            table_data.append(listeV_new)
        
        table_data.append(np.array(listEELS_new[ind0:-1])*extra_cte)
        
    
    if fig3b_curves:
        # The curves were computed with different energy steps. Use the union of
        # their energies, so that every computed point (and every peak) is kept:
        # the table then gives exactly the plotted curves. NaN outside the range
        # computed for each electron energy.
        energy_common = np.unique(np.concatenate(
            [np.round(curve.index.to_numpy(), 6) for curve in fig3b_curves.values()]
        ))
    
        table_data = [energy_common]
        header_lines = [
            "Column 1: Electron energy loss hbar*omega [eV]"
        ]
    
        for column, energy in enumerate(list_energies, start=2):
            if energy not in fig3b_curves:
                raise ValueError("Missing EELS data for %g keV." % energy)
    
            curve = fig3b_curves[energy].sort_index()
            energy_curve = np.round(curve.index.to_numpy(), 6)
    
            table_data.append(np.interp(
                energy_common, energy_curve, curve.to_numpy(),
                left=np.nan, right=np.nan,
            ))
    
            header_lines.append(
                "Column %i: EELS per unit path length [eV^-1 um^-1] "
                "for %g keV (computed every %g eV)"
                % (column, energy, np.round(np.median(np.diff(energy_curve)), 6))
            )
    
        header_lines.append("W = %g nm, h = %g nm, b = %g nm" % (W, h, ze))
        header_lines.append(
            "Union of the computed energies, linear interpolation between computed "
            "points; NaN = outside the computed range."
        )
    
        fig3b_file = os.path.join(
            path_data,
            "Fig3b_EELS_W%gnm_h%gnm_b%gnm.txt" % (W, h, ze),
        )
    
        np.savetxt(
            fig3b_file,
            np.column_stack(table_data),
            header="\n".join(header_lines),
            fmt="%.16e",
            delimiter="\t",
        )
        print("Saved Fig. 3(b) data to:", fig3b_file)

    plt.tick_params(labelsize = tamnum, length = 2 , width=1, direction="in",which = 'both', pad = pad)
    # plt.ylim(-1e-4*1.3,np.max(listEELS)*1.1)
    # plt.yticks(np.arange(0,0.0008,0.0001),['0.0000','','0.0002','','0.0004','','0.0006',''])
    # plt.yscale('log')
    plt.xticks(np.arange(0.5,3,0.5))
    plt.yticks([0.00,0.05,0.10,0.15,0.20,0.25],["0.0","","0.1","","0.2",""])
    
    plt.legend(loc = 'best',markerscale=2,fontsize=tamlegend,frameon=0,handletextpad=0.2, handlelength=1)
    plt.tight_layout()
    plt.savefig('EELS_vs_v_W%inm.png'%(W),bbox_inches='tight',pad_inches = 0.01, format='png', dpi=dpi)
    plt.savefig('EELS_vs_v_W%inm.pdf'%(W),bbox_inches='tight',pad_inches = 0.01, format='pdf', dpi=dpi)
    plt.show()