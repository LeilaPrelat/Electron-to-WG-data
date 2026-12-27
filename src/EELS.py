
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
@author: leila
EELS
see paper#228 Eqs. 3
see paper#149 Eqs. 25
"""
import numpy as np
from scipy.integrate import quad
from global_constants import constants 

#%%

hb,c,alpha,me_c2_eV = constants()
aux = hb*c
epsi1, epsi3 = 1, 1

#%%
# print('Define the EELS')

def Fresnel_coefficient(omegac,u,d,mode,epsi2):
    """    
    Parameters
    ----------
    omegac : omega/c in 1/microns  
    u: k_parallel/(omega/c) 
    d: thickness of the plane in microns
    mode: s o p
    epsi2: permittivity of medium 2 
    (add small imaginary part to epsilon2)
    Returns
    -------
    r_{123}^mode from paper 370 Eq. C2
    """
    k = omegac
 
    def epsilon(i):
        if i == 1:
            return epsi1
        elif i == 2: 
            return epsi2 
                                
        elif i == 3:
            return epsi3 
     
    ## for python add +1j*0 inside kz as \sqrt{ .. + 1j*0}  
    
    # def k(i):
    #     return np.sqrt(epsilon(i))*k
            
    def kz(i): ## divided by k, but this will cancel on the fresnel coeff
        value = np.sqrt(epsilon(i) - u**2  + 1j*0) ## u: k_parallel/(omega/c)
        if np.imag(value) <= 0: ## has to be positive for convergency 
            value = - value
        return value
    
    def rij(i,j,mode):
        rij_s =  (kz(i) - kz(j))/(kz(i) + kz(j))
        rij_p =  (epsilon(j)*kz(i) - epsilon(i)*kz(j))/(epsilon(j)*kz(i) + epsilon(i)*kz(j))
        
        if mode == 's':
            return rij_s
        else:
            return rij_p
        

    def tij(i,j,mode):
        tij_s =  2*kz(i)/(kz(i) + kz(j))
        tij_p =  2*np.sqrt(epsilon(i)*epsilon(j))*kz(i)/(epsilon(j)*kz(i) + epsilon(i)*kz(j))
        
        if mode == 's':
            return tij_s
        else:
            return tij_p
    
    def r123(mode):
        
        num = tij(1,2,mode)*tij(2,1,mode)*rij(2,3,mode)*np.exp(2*1j*kz(2)*k*d) ## kz is defined divided by k
        den = 1 - rij(2,1,mode)*rij(2,3,mode)*np.exp(2*1j*kz(2)*k*d)           ## kz is defined divided by k
        
        r123 =  rij(1,2,mode) + num/den
        return r123

    return  r123(mode)


# EELS per unit lenght
def EELS_no_QE(energy,kpar_norm_k,ze,d,beta,epsi2):
    """    
    Parameters
    ----------
    energy : hbar*omega in eV
    kx_norm_k: k_x/(omega/c)
    ze: position of electron in microns
    d: thickness of the plane in microns
    beta: v/c
    epsi2: permittivity of medium 2 
    Returns
    -------
    Re(EELS) from paper 149 Eq. 25
    divided by L and in Gaussian units
    (seconds) without integration over k
    no QE approximation made
    """
    # epsi2 = epsilon(hbw,material)
    L = 1
    
    omegac = energy/(aux)
    k = omegac
    
    def epsilon(i):
        if i == 1:
            return epsi1
        elif i == 2: 
            return epsi2 
                                
        elif i == 3:
            return epsi3 
    
 
    ## for python add +1j*0 inside kz as \sqrt{ .. + 1j*0}  
    # kx_norm_k = np.sqrt(u**2 - (1/beta)**2 + 1j*0)
    # def k(i):
    #     return np.sqrt(epsilon(i))*k
            
 
    

    ## integration variable u = k_par_over_omegac (dimensionless)
    r123_s =  Fresnel_coefficient(omegac,kpar_norm_k,d,'s',epsi2)
    r123_p =  Fresnel_coefficient(omegac,kpar_norm_k,d,'p',epsi2)

    kx_norm_k = np.sqrt(kpar_norm_k**2 - 1/(beta**2)  + 1j*0)
    kappa_norm = np.sqrt(kpar_norm_k**2 - 1 + 1j*0) ## typo in jga version 
    # r123_s = 0
    factor_s = (kx_norm_k*beta/kappa_norm)**2
    final_function =  kappa_norm*np.imag(r123_s*factor_s + r123_p)*np.exp(-2*kappa_norm*k*ze)/(kx_norm_k*kpar_norm_k)
    
    # final_function =  np.real(kz(1)*np.exp(2*1j*kz(1)*k*ze)*(r123_s*factor_s - r123_p/epsi1))/(u*kx_norm_k)
    
    # factor_Gamma_norm_Lc  = alpha*2*L/(np.pi*beta**2) ## without L/c multipliying
    factor_Gamma_norm_L  = alpha*2*L/(np.pi*beta**2*c*k) ## without L/c multipliying
    
    
    
    return final_function*factor_Gamma_norm_L


def EELS_integrated_over_kpar_no_QE(energy, ze, d, beta, epsi2):
    """
    Eq. (1a) using u = k_parallel/(omega/c) as integration variable.

    Returns
    -------
    Gamma(b, omega) in units of s/microns.
    """
    omegac = energy / aux
    k = omegac

    def kx_norm(u):
        return np.sqrt(u**2 - 1/beta**2 + 1j*0)

    def kappa_norm(u):
        return np.sqrt(u**2 - 1 + 1j*0)

    r123_s = lambda u: Fresnel_coefficient(omegac, u, d, 's', epsi2)
    r123_p = lambda u: Fresnel_coefficient(omegac, u, d, 'p', epsi2)

    factor_s = lambda u: (kx_norm(u) * beta / kappa_norm(u))**2

    function = lambda u: np.real(
        kappa_norm(u)
        * np.exp(-2 * kappa_norm(u) * k * ze)
        * np.imag(r123_p(u) + factor_s(u) * r123_s(u))
        / (u * kx_norm(u))
    )

    limit1 = 1.001 / beta
    limit2 = 30.0

    # Integral = quad(
    #     function,
    #     limit1,
    #     limit2,
    #     epsabs=1e-12,
    #     epsrel=1e-6,
    #     limit=800
    # )[0]

    Integral = quad(
        function,
        limit1,
        limit2,
        limit=300
    )[0]
    
    factor_Gamma = 2 * alpha / (np.pi * beta**2 * c * k)

    return k * Integral * factor_Gamma
