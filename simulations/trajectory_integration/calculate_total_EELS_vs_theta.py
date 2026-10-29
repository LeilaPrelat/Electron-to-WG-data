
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
from fit_peaks import find_width_of_peak
from scipy.interpolate import CubicSpline
from scipy.optimize import curve_fit
# import concurrent.futures
from scipy.interpolate import interp1d

## fit with a lorentzian EELS vs energy to find the width of a mode and integrate over energy later 

path_basic = os.getcwd()
path_data_EELS_integrated = os.path.join(path_basic, 'EELS_integrated')
path_data_zmin = os.path.join(path_basic, 'potential_data')

calculate_no_image_charge = False ## calculate the total amount of photons with the one without image force 
calculate_EELS_exp_fit = False  
calculate_previous_formula = False ## OLD formula with the signs wrong and a different initial condition

if calculate_no_image_charge*calculate_EELS_exp_fit == 1:
    raise TypeError("choose either calculate without image charge or calculate with image charge and EELS as exponential")

## if all False, calculate the full numerical with image charge
#%%

tamfig = [4,3]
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
w = 500
Ee_electron_keV = 100
Ee_electron = Ee_electron_keV*1e3
epsi1=1 ## medium of electron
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
 
# x=0 is in the middle of the center waveguide
# z=0 is at the interface
                             
bmin_norm_w = 50/w ## 80/w ## 100/w
z_min_val_norm_w = bmin_norm_w + h_norm_w
###################################################################################
h=h_norm_w*w
# mode = 1
# index_mode = -mode ## if mode = 1, is the highest one because is the last element of the list (the array is sorted from min to max)
plot_figure = 1    ## plot the lorentzian fitting
step2 = 0.0001      ## thinner range to integrate over energy

list_mode = [1,2]
# list_mode = [3]

if xe_norm_w == 0.4:  
    labelxe ='_xe40W'
    xe_real = xe_norm_w*w
elif xe_norm_w == 0.8:
    labelxe ='_xe80W'
    xe_real = xe_norm_w*w
else:
    labelxe ='_xe0'
    xe_real = 0
    
label_txt = '_wp%.2f_h%.2f_d%.2f_xe%.1f' %(wp_norm_w,h_norm_w,d_norm_w,xe_norm_w) ## all normalize to width w
label_Ee = '_Ee%ikeV' %(Ee_electron_keV) 
 
# list_energy0 = tabla_energy_2[0:-1]
title = r'$W_{\text{p}}/W$ = %.2f, $h/W$ = %.2f, $d/W$ = %.2f, x/W = %.1f, $E_{\rm e}$ = %i keV' % (wp_norm_w,h_norm_w,d_norm_w,x0,Ee_electron_keV)

#%%

print('2-Load data from the code plot_bmin_vs_V0_theta.py of theta,V0 for a fix bmin')

os.chdir(path_data_zmin)
## loading solutions (V0,theta) such that bmin = bmin_vals0 from find_V0_theta_for_fixed_b.py
if calculate_no_image_charge == False and calculate_previous_formula == False: 
    name_sol = 'V0_theta_mrad_sols_for_bmin%.2f' %(bmin_norm_w) + label_Ee + label_txt + '.txt'

elif calculate_no_image_charge == False and calculate_previous_formula == True: 
    name_sol = 'V0_theta_mrad_sols_OLD_for_bmin%.2f' %(bmin_norm_w) + label_Ee + label_txt + '.txt'

elif calculate_no_image_charge == True: 
    name_sol = 'V0_theta_mrad_sols_no_image_charge_for_bmin%.2f' %(bmin_norm_w) + label_Ee + label_txt + '.txt'
table_solutions = np.loadtxt(name_sol, delimiter='\t', skiprows=1, encoding=None)
table_solutions2 = np.transpose(table_solutions)
listx_sorted, listy_sorted = table_solutions2

print("Check if the oscillations of the total number of photons are numerical or not")

os.chdir(path_data_zmin)
Np=400
name_potential = 'potential_wp%.1f_d%.1f_h%.1f_N%i_xe%.1f.txt' %(wp_norm_w,d_norm_w,h_norm_w,Np,xe_norm_w)
try: 
    tabla_sh = np.loadtxt(name_potential,skiprows=1,delimiter=' ') 
except FileNotFoundError:
    raise('Data',name_potential,'not found. Run run_potential_norm_V0.sh' )

tabla_sh2 = np.transpose(tabla_sh)
list_z_norm_w_sh, listV_normV0_sh = tabla_sh2
# derivative respect to x of the potential 
V_interp = CubicSpline(list_z_norm_w_sh, listV_normV0_sh)

#%%

print('3-Check that the b satisfies the threshold')
print('Fit the potential with a linear function around zmin')

# Define linear model
def linear_func(z, a, b):
    return a*z + b


theta_mrad_vals = listy_sorted
V0_vals = listx_sorted


zdelta = z_min_val_norm_w
delta = 0.001   # fitting window
listx_for_fit = np.linspace(zdelta - delta, zdelta + delta, int(N*3)) 
 
listy_for_fit = V_interp(listx_for_fit)
popt, _ = curve_fit(linear_func, listx_for_fit, listy_for_fit)
slope_fit, offset_fit = popt


V_interp_real = V_interp(z_min_val_norm_w)
V_linear_function = linear_func(z_min_val_norm_w, slope_fit, offset_fit)

print(V_interp_real, V_linear_function)

list_z_th = []
V0_vals_th = []
theta_mrad_vals_th = []

cte_e = 1.43996 ## e^2 in eV*nm
cte_e_gaussian = 4.803*1e-10 ## statC
for j in range(len(V0_vals)):
    V0 = V0_vals[j]
    theta_mrad = theta_mrad_vals[j]
    
    den_th = gamma_e*np.abs(slope_fit)*V0
    b_th = 0.5*np.sqrt(cte_e*w/den_th) ## nm
    b_th_norm_w = b_th/w
    
    z_th_norm_w = b_th_norm_w + h_norm_w
    
    
    list_z_th.append(z_th_norm_w)
    
    
    
    if z_min_val_norm_w > z_th_norm_w : ## filter values that dont make sense
        V0_vals_th.append(V0)
        theta_mrad_vals_th.append(theta_mrad)
    
V0_vals_minimum = V0_vals_th[0]
theta_vals_minimum = theta_mrad_vals_th[0]

#%%

tamfig2 = [4.9, 3]
"""
os.chdir(path_data_zmin)
## loading data for plot from find_bmin_vs_V0_theta.py
bmin_vals = np.loadtxt('bmin_for_plot' + label_Ee + label_txt + '.txt', delimiter='\t', skiprows = 1)
V0_vals = np.loadtxt('V0_for_plot_for_bmin%.2f' %(bmin_norm_w) + label_Ee + label_txt + '.txt', delimiter='\t', skiprows = 1)
theta_mrad_vals = np.loadtxt('theta_mrad_for_plot_for_bmin%.2f' %(bmin_norm_w) + label_Ee + label_txt + '.txt', delimiter='\t', skiprows = 1)

print('4-Plot b_min as a function of (V0,theta) and see if they match with the contorn plot')

# another cbar with constant a*1e-3 (real units, in microns)
cte_cbar2 = w*1e-3
vmin1 , vmax1 = np.nanmin(bmin_vals), np.nanmax(bmin_vals)
cmap = plt.cm.RdBu   # define the colormap
bounds1 =   np.logspace(np.log10(0.05), np.log10(vmax1) , 10) 
# bounds1 =   np.logspace(np.log10(vmin1), np.log10(100) , 10) 
norm1 = mpl.colors.BoundaryNorm(bounds1, cmap.N)
norm2 = mpl.colors.BoundaryNorm(bounds1*cte_cbar2, cmap.N) ## second colorbar with real units 


limits1 = [np.min(V0_vals) , np.max(V0_vals),np.min(theta_mrad_vals) , np.max(theta_mrad_vals)]
plt.figure(figsize=tamfig2)
#plt.title(title1 + r', $E_{\text{e}}$ = %i keV' %(Ee_electron_keV),fontsize=tamtitle)
im_show = plt.imshow(bmin_vals, extent = limits1, cmap=cmap, aspect='auto', interpolation = 'bicubic',origin = 'lower' , norm = norm1  ) 
    #plt.clabel(contours, fmt='%.2f', colors='green', fontsize=tamletra, manual=[(0.5, 5) ])  # Label contours
cbar = plt.colorbar(im_show, fraction=0.046, pad=0.18 , format = '%.2f') 
im_show2 = plt.imshow(np.array(bmin_vals)*cte_cbar2, extent = limits1, cmap=cmap, aspect='auto', interpolation = 'bicubic',origin = 'lower' ,norm=norm2  )  ## second colorbar with real units 
cbar2 = plt.colorbar(im_show2, fraction=0.046, pad=0.04 , format = '%.2f', orientation = 'vertical')
cbar.ax.set_title(r'$b/W$',fontsize=tamletra)
cbar.ax.tick_params(labelsize = tamnum, width=0.1, direction="in",which = 'both', length = 2,pad = pad)
cbar2.ax.tick_params(labelsize = tamnum, width=0.1, direction="in",which = 'both', length = 2,pad = pad)
cbar2.ax.set_title(r'$b$ ($\mu$m)',fontsize=tamletra)
plt.xlabel(r'External voltage $V_0$ (eV)',fontsize=tamletra,labelpad =labelpadx)
plt.ylabel(r'Incident angle $\theta$ (mrad)',fontsize=tamletra,labelpad =labelpady)
plt.tick_params(labelsize = tamnum, length = 2 , width=1, direction="in",which = 'both', pad = pad)
plt.plot(listx_sorted,listy_sorted,'--',color = 'green')
plt.savefig('zmin_aux' + label_Ee + label_txt + '.png', format='png',bbox_inches='tight',pad_inches = 0.09, dpi=dpi)  
plt.savefig('zmin_aux' + label_Ee + label_txt + '.pdf', format='pdf',bbox_inches='tight',pad_inches = 0.09, dpi=dpi)  
plt.show()
"""
header = title
Ntot = len(listx_sorted)

## check the oscilations ### 
Ninitial = 0
 
#%%

print('4-Plot EELS vs energy to fit it and find the width for all (V0,theta)')
#print('IMPORTANT: we are assuming the position of the peak DOES vary with V0,theta')

for mode in list_mode: 
    info_label = '_mode%i_w%inm' %(mode,w) + label_Ee + label_txt + '_bmin%.2f' %(bmin_norm_w)
    

    index_mode = -mode  ## if mode = 1, is the highest one because is the last element of the list (the array is sorted from min to max)
    index_mode = -1 ## different arrays for each mode, so its always the highest peak 
    
    list_Pvalue = []
    list_Pvalue_approx_lorentziana = [] ## approximate the integration over energy to
                                        ## f(omega_j)*bandwidth_j
 
    list_term_denominator1 = []
    list_term_denominator2 = []

    header0 = 'energy (eV)    P(omega), '
    
    for j in range(Ninitial,Ntot): ## Ntot
        V0 = listx_sorted[j]
        theta_mrad = listy_sorted[j]
        theta = theta_mrad*1e-3
        
        # if compare_both == True: 
            # V0 = 0.01331 ## eV
            # theta_mrad = 0.25858 ## mrad
        
        Vz_norm_V0 = V_interp(z_min_val_norm_w)
        aux1 = beta*np.sin(theta)
        aux2 = beta*theta
        term_denominator1 = 2.0 * np.abs(Vz_norm_V0) * V0 / (me_c2_eV * gamma_e) - aux1 * aux1
        term_denominator2 = 2.0 * np.abs(Vz_norm_V0) * V0 / (me_c2_eV * gamma_e) - aux2 * aux2
            
        
        info_bmin = '_V0_%.5feV_theta%.5fmrad_bmin%.2f' %(V0,theta_mrad,bmin_norm_w) ## info from contour plot from plot_bmin_vs_V0_theta.py
        all_info_label = '_mode%i_w%inm' %(mode,w) + label_Ee + label_txt + info_bmin
        
        name_P_integrated_over_z1 = 'P_integrated_over_z_NEW_w%inm_mode%i_Ee%ikeV_wp%.2f_h%.2f_d%.2f_xe%.2f' %(w,mode,Ee_electron_keV,wp_norm_w,h_norm_w,d_norm_w,xe_norm_w) + info_bmin + '.dat'
        ## previous formula with different signs and different initial condition ####
        name_P_integrated_over_z1b = 'P_integrated_OLD_over_z_w%inm_mode%i_Ee%ikeV_wp%.2f_h%.2f_d%.2f_xe%.2f' %(w,mode,Ee_electron_keV,wp_norm_w,h_norm_w,d_norm_w,xe_norm_w) + info_bmin + '.dat'
        name_P_integrated_over_z2 = 'P_integrated_over_z_no_image_charge_w%inm_mode%i_Ee%ikeV_wp%.2f_h%.2f_d%.2f_xe%.2f' %(w,mode,Ee_electron_keV,wp_norm_w,h_norm_w,d_norm_w,xe_norm_w) + info_bmin + '.dat'
        name_P_integrated_over_z3 = 'P_integrated_exp_fit_over_z_w%inm_mode%i_Ee%ikeV_wp%.2f_h%.2f_d%.2f_xe%.2f' %(w,mode,Ee_electron_keV,wp_norm_w,h_norm_w,d_norm_w,xe_norm_w) + info_bmin + '.dat'
        
        list_Pnames = [name_P_integrated_over_z1,name_P_integrated_over_z1b,name_P_integrated_over_z2,name_P_integrated_over_z3]
        
        name_list_energy1 = 'list_energy_for_P_integration'  + all_info_label + '.txt'
        name_list_energy2 = 'list_energy_no_image_charge_for_P_integration'  + all_info_label + '.txt'
        name_list_energy3 = 'list_energy_exp_fit_for_P_integration'  + all_info_label + '.txt'
        
        list_name_list_energy = [name_list_energy1, name_list_energy2, name_list_energy3]
        
        final_name1 = 'P_integrated_over_z_over' + info_label + '.txt'
        final_name1b = 'P_integrated_OLD_over_z_over' + info_label + '.txt'
        final_name2 = 'P_integrated_no_image_charge_over_z_over' + info_label + '.txt'
        final_name3 = 'P_integrated_exp_fit_over_z_over' + info_label + '.txt'

        list_final_names = [final_name1,final_name1b,final_name2,final_name3]        
        
        os.chdir(path_data_EELS_integrated)
 
        if calculate_no_image_charge == True:    
            name_P_integrated_over_z = list_Pnames[2] ## with image charge
            name_list_energy = list_name_list_energy[1]
            final_name  = list_final_names[2]
        
 
        elif calculate_EELS_exp_fit == True:
            name_P_integrated_over_z = list_Pnames[3] ## EELS as exponential
            name_list_energy = list_name_list_energy[2]
            final_name  = list_final_names[3]
            
        elif calculate_previous_formula == False:
            name_P_integrated_over_z = list_Pnames[0] ## normal
            name_list_energy = list_name_list_energy[0]
            final_name  = list_final_names[0]
        
        elif calculate_previous_formula == True:
            name_P_integrated_over_z = list_Pnames[1] ## normal
            name_list_energy = list_name_list_energy[0]
            final_name  = list_final_names[1]
            
 
        tabla_P = np.loadtxt(name_P_integrated_over_z, delimiter=' ',dtype=None,skiprows=1)
        tabla_P_2 = np.transpose(tabla_P)
        list_energy0_EELS_positive,list_P_integrated_over_z = tabla_P_2
 
        
        if j == 0:
            print('5-Find the dw of the mode = %i by fitting it with a Lorenztian for Ee = %i keV' %(mode,Ee_electron_keV))
        

        ######### find peaks and sort them by the highest to minimum (then we identify each mode according to its amplitude) by fitting the curve with a lorentzian
        results = find_width_of_peak(list_energy0_EELS_positive,list_P_integrated_over_z,index_mode,title,plot_figure)
        
        x_left, x_right, x0_fit, gamma_fit, A_fit, function_lorentzian, fit_success = results["dataset1"][:7]
        x_integrate = np.arange(x_left, x_right + step2, step2) ## width of the lorenztian
        ## function_lorentzian is the integration of the fit (the lorentzian)
        
        if fit_success:
            ############### interpolation of P(omega) after integration over z --> integration over mode ###############
            try: 
                EELS_vs_energy = interp1d(list_energy0_EELS_positive, list_P_integrated_over_z)
                integration_over_energy = np.sum(EELS_vs_energy(x_integrate))*(step2) # Integration by summation (small steps)
            except ValueError or IndexError:
                print("could not fit with lorenztian")
                integration_over_energy = function_lorentzian
                
        if calculate_no_image_charge == False:    
            name_list_energy = name_list_energy1
            ## with image charge
        else:
            name_list_energy = name_list_energy2
        
        np.savetxt(name_list_energy, x_integrate, fmt='%.10f', delimiter='\t', header = header, encoding=None)
        
        #### approximate the EELS by the w0 : L(eff) \approx L(w0)*delta_omegaj
        maximum = np.argmax(list_P_integrated_over_z)
        max_energy = list_energy0_EELS_positive[maximum]
        
        
        Pvalue_approx_lorentziana = np.pi*A_fit*gamma_fit 
        
        #list_Pvalue.append(function_lorentzian) ## integration using the lorentzian fit 
 
        list_Pvalue.append(Pvalue_approx_lorentziana) ##  L(eff) \approx L(w0)*delta_omegaj
        
        list_term_denominator1.append(term_denominator1)
        list_term_denominator2.append(term_denominator2)
        
        

        list_Pvalue_approx_lorentziana.append(Pvalue_approx_lorentziana)
        print(j,V0,theta_mrad, term_denominator2,gamma_fit, A_fit,integration_over_energy,function_lorentzian,Pvalue_approx_lorentziana)
            
 
    
    print('6-EELS integrated over energy from x_left_peak, x_right_peak as a function of (theta,V0) for a fixed b_min = %.2f' %(bmin_norm_w))


    header1 = 'V0 (eV)    theta (mrad)    P_mode1, '
    ind_max = len(list_Pvalue)
    table_P_integrated_over_energy = np.transpose([listx_sorted[0:ind_max],listy_sorted[0:ind_max], list_Pvalue])
    np.savetxt(final_name, table_P_integrated_over_energy, fmt='%.10f', delimiter='\t', header = header1 + header, encoding=None)


#%%

"""
plt.figure(figsize=[30,3])
plt.xlabel(r"Index $j$",fontsize=tamletra,labelpad =labelpadx)
plt.title(r"$2e\phi(z=b)/(m_{\text{e}}c^2\gamma_{\text{e}})-\beta^2\sin\theta^2$",fontsize=tamletra)
plt.plot(np.arange(Ninitial,ind_max), list_term_denominator1,".-",label =r"no approximation")
plt.plot(np.arange(Ninitial,ind_max), list_term_denominator2,".-",label =r"$\sin\theta=\theta$")
plt.xlim(-5,ind_max+5)
plt.tick_params(labelsize = tamnum, length = 2 , width=1, direction="in",which = 'both', pad = pad)
plt.legend(loc = 'best',markerscale=2,fontsize=tamlegend,frameon=0,handletextpad=0.2, handlelength=1)
plt.savefig( 'oscillations' + '_w%inm' %(w) + label_Ee + label_txt + '_bmin%.2f' %(bmin_norm_w) + '.png',bbox_inches='tight',pad_inches = 0.01, format='png', dpi=dpi)
plt.savefig( 'oscillations' + '_w%inm' %(w) + label_Ee + label_txt + '_bmin%.2f' %(bmin_norm_w) + '.pdf',bbox_inches='tight',pad_inches = 0.01, format='pdf', dpi=dpi)
plt.show()
"""










