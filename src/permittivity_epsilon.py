#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Permittivity epsilon(omega) of Si and Ge, built from tabulated refractive index
(n, k) data of https://refractiveindex.info (Si: Aspnes).

Data files live in  data/permittivities/ :
    n_<mat>.txt, k_<mat>.txt     tabulated n and k vs wavelength [micron]
    permittivity_<mat>.txt       epsilon vs photon energy [eV]  (columns: eV, Re, Im)
                                 -> produced by convert_nk_to_epsilon()

Usage
-----
    from permittivity_epsilon import epsilon
    eps = epsilon(hbw_eV, delta, 'Si')     # delta = extra Im(epsilon) added as loss
"""
import os
from functools import lru_cache

import numpy as np
from scipy.interpolate import interp1d

data_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         '..', 'data', 'permittivities')


def convert_nk_to_epsilon(material='Si'):
    """Read n_<material>.txt, k_<material>.txt and write permittivity_<material>.txt."""
    table_n = np.loadtxt(os.path.join(data_path, 'n_%s.txt' % material), delimiter='\t', skiprows=1)
    table_k = np.loadtxt(os.path.join(data_path, 'k_%s.txt' % material), delimiter='\t', skiprows=1)

    h = 4.135667696e-15       # Planck constant in eV*s
    c = 299792458 * 1e6       # light velocity in micron/s
    wl, n = table_n[:, 0], table_n[:, 1]   # wavelength in microns
    k = table_k[:, 1]

    eV = c * h / wl
    table = np.transpose([eV, n**2 - k**2, 2 * n * k])
    header = 'Energy (eV)    Re(epsi)    Im(epsi), %s from https://refractiveindex.info' % material
    np.savetxt(os.path.join(data_path, 'permittivity_%s.txt' % material),
               table, fmt='%.10f', delimiter='\t', header=header)


@lru_cache(maxsize=None)
def _interpolators(material):
    table = np.loadtxt(os.path.join(data_path, 'permittivity_%s.txt' % material),
                       delimiter='\t', skiprows=1)
    eV_list, epsi_real, epsi_imag = table.T
    return (interp1d(eV_list, epsi_real), interp1d(eV_list, epsi_imag),
            eV_list.min(), eV_list.max())


def epsilon(hbw, delta, material='Si'):
    """
    Parameters
    ----------
    hbw : photon energy in eV
    delta : extra loss added to the imaginary part (dimensionless)
    material : 'Si' or 'Ge'

    Returns
    -------
    complex permittivity. Outside the tabulated range the nearest tabulated value is used.
    """
    f_real, f_imag, e_min, e_max = _interpolators(material)
    hbw = min(max(hbw, e_min), e_max)
    return f_real(hbw) + 1j * (f_imag(hbw) + delta)


if __name__ == '__main__':
    import matplotlib.pyplot as plt
    material = 'Si'
    energies = np.linspace(1, 10, 1000)
    eps = np.array([epsilon(x, 0.0, material) for x in energies])
    plt.plot(energies, eps.real, label=r'Re($\epsilon$)')
    plt.plot(energies, eps.imag, label=r'Im($\epsilon$)')
    plt.xlabel(r'$\hbar\omega$ (eV)')
    plt.ylabel(r'$\epsilon_{\rm %s}(\omega)$' % material)
    plt.legend()
    plt.show()
