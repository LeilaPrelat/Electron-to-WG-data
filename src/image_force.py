#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Velocity-dependent image force / potential on a fast electron moving parallel to a
planar waveguide (slab of thickness h in vacuum) and the PEC approximation.

Used by figures/fig2_*.py (electron kinematics) and figures/fig4_*.py.

Equations (labels as in the manuscript)
--------------------------
PEC image potential, Eq. (eq_potential_image_approx):
        U_im(z) = -e^2 / (4 gamma z)             [e^2 = 1.439964547 eV nm]
General image force from Fresnel coefficients r_p, r_s, Eq. (Fimgeneral):
        F_im(z) = -(2 e^2 / pi v) Int_0^inf dw Int_0^inf dkx exp(-2 kappa z)
                  [(1 - k^2/kpar^2) Re{r_p} + (kx^2/kpar^2)(v/c)^2 Re{r_s}]
(evaluated here with eta = kx/(w/(v gamma)) and a slab reflection coefficient r_121).
Threshold distance, Eq. (bthreshold):  F_DC(b_th) = -F_im(b_th);  for the PEC
        b_th = e / sqrt(4 gamma E_DC)  = sqrt(1.439964547 V nm / (4 gamma E_DC)).
"""
import numpy as np

from global_constants import constants
from permittivity_epsilon import epsilon

hb, c, alpha, me_c2_eV = constants()   # hbar [eV s], c [micron/s], alpha, m_e c^2 [eV]

E2_EV_NM = 1.439964547                 # e^2/(4 pi eps0) in eV*nm (= V*nm)

_trapz = getattr(np, 'trapezoid', None) or np.trapz


def electron_kinematics(Ee_keV):
    """Return (beta, gamma) for an electron of kinetic energy Ee_keV."""
    beta = np.sqrt(1 - (1 + Ee_keV * 1e3 / me_c2_eV) ** (-2))
    return beta, 1 / np.sqrt(1 - beta ** 2)


def b_threshold_PEC_nm(E_DC_V_per_m, gamma):
    """PEC threshold distance b_th = sqrt(e^2/(4 gamma E_DC)) in nm."""
    return np.sqrt(E2_EV_NM / (4.0 * gamma * np.asarray(E_DC_V_per_m) * 1e-9))


def U_im_PEC_eV(z_nm, gamma):
    """PEC image potential energy, Eq. (eq_potential_image_approx), in eV."""
    return -E2_EV_NM / (4 * gamma * np.asarray(z_nm))


def fresnel_slab(eta, energy, eps, h_um, beta, gamma):
    """
    Slab reflection coefficients (r123_s, r123_p) seen by the electron, as a function
    of eta = kx gamma v / omega (dimensionless). energy in eV, h_um in microns.
    """
    omegac = energy / (hb * c)
    gamma_eps = 1 / np.sqrt(1 - eps * beta ** 2)
    ratio = gamma / gamma_eps
    kz1 = np.sqrt(1 + eta ** 2)
    kz2 = np.sqrt(ratio ** 2 + eta ** 2)
    r_s = (kz1 - kz2) / (kz1 + kz2)
    r_p = (eps * kz1 - kz2) / (eps * kz1 + kz2)
    phase = np.exp(-2 * omegac * kz2 * h_um / (beta * gamma))
    return (r_s * (1 - phase) / (1 - r_s ** 2 * phase),
            r_p * (1 - phase) / (1 - r_p ** 2 * phase))


def _inner_eta(energy, b_um, h_um, beta, gamma, delta, material, eta):
    eps = epsilon(energy, delta, material)
    r_s, r_p = fresnel_slab(eta, energy, eps, h_um, beta, gamma)
    omegac = energy / (hb * c)
    kappa = omegac * np.sqrt(1 + eta ** 2) / (beta * gamma)
    term1 = beta ** 2 * (eta ** 2 * r_s - gamma ** 2 * r_p) / (gamma ** 2 + eta ** 2)
    I_eta = omegac * (term1 + r_p) * np.exp(-2 * kappa * b_um)
    return _trapz(np.real(I_eta), eta)


def Fz_im_eV_per_um(b_um, h_um, beta, gamma, delta, material='Si',
                    eta_max=100, n_eta=2000, E_max=100.0, n_E=1000, E_min=0.0):
    """
    Image force F_z^im(b) of Eq. (Fimgeneral) for a slab of thickness h_um, in eV/micron
    (negative = attractive). The double integral over (energy, eta) uses the trapezoidal
    rule on uniform grids (eta in [0, eta_max], energy in [E_min, E_max] eV).
    """
    eta = np.linspace(0, eta_max, n_eta)
    energies = np.linspace(E_min, E_max, n_E)
    I = np.array([_inner_eta(E, b_um, h_um, beta, gamma, delta, material, eta)
                  for E in energies])
    return -2 * alpha / (np.pi * beta ** 2 * gamma) * _trapz(I, energies)
