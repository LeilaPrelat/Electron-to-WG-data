#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Fig. 2 (panels b, c, d): trajectory-integrated EELS of a Si waveguide with a DC field
and the image potential. Panel (a) is a schematic and is not produced here.

Panels (for turning-point distances b = 10, 50, 100 nm)
    (b) P(omega)                  EELS probability density      [1/eV]
    (c) N(omega_c)                cumulative (photon) yield     [dimensionless]
    (d) N(omega_c)/N(E_max)       normalized cumulative yield   [dimensionless]

Equations (labels as in the manuscript)
    Eq. (eels_oblique):  P(w) = sqrt(2 m_e v^2 gamma) Int_b^inf dz  Gamma(z,w) / sqrt(U(b) - U(z))
    Eq. (gofz):          U(z) = U_DC(z) + U_im(z),   U_DC = -e E_DC z,
                         U_im = -e^2/(4 gamma z)  (Eq. eq_potential_image_approx)
    Eq. (eq_Gamma_f):    N(w_c) = Int_0^{w_c} dw P(w)   (cumulative trapezoid rule)
    Gamma(z,w) is the EELS probability per unit length for a parallel beam at distance z from
    a slab of thickness h (src/EELS.py: EELS_integrated_over_kpar_no_QE, in s/micron).
    With U(b)-U(z) = E_DC (z-b) + e^2/(4 gamma) (1/z - 1/b) (in eV, z in nm) the integrable
    1/sqrt singularity at z = b is avoided by starting the integral at b(1+1e-10).

Parameters
    Si slab, h = 200 nm; Ee = 200 keV; E_DC = 1e8 V/m; extra loss added to Im(eps): delta = 0.2;
    b_th = e/sqrt(4 gamma E_DC) (PEC, Eq. bthreshold) ~ 5 nm, so all b are above threshold;
    energy grid: 500 points in [0.1, 10] eV; z-integration cut at z = b + 1000 nm.

Usage
    python figures/Fig2_trajectory_integrated_EELS.py                  # plot data/Fig2{b,c,d}.txt (fast)
    python figures/Fig2_trajectory_integrated_EELS.py --recompute      # recompute (long) and overwrite
    python figures/Fig2_trajectory_integrated_EELS.py --recompute --stride 10 --out-data-dir /tmp/x
Runtime: default < 5 s. --recompute: 3 b-values x 500 energies of nested quad integrals,
    of the order of tens of minutes (see --stride to reduce the energy grid).
Outputs: figures/output/Fig2{b,c,d}.{png,pdf}
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
DATA = ROOT / 'data'
OUT = ROOT / 'figures' / 'output'

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from scipy.integrate import quad, cumulative_trapezoid

from global_constants import constants
from permittivity_epsilon import epsilon
from EELS import EELS_integrated_over_kpar_no_QE
from image_force import electron_kinematics, b_threshold_PEC_nm, E2_EV_NM

# ---------------- parameters ----------------
MATERIAL = 'Si'
DELTA = 0.2                   # extra loss added to Im(eps)
H_UM = 0.2                    # waveguide thickness [micron]
EE_KEV = 200.0
E_DC_V_PER_M = 1e8
B_LIST_NM = [10, 50, 100]
ENERGY_GRID_EV = np.linspace(0.1, 10.0, 500)
Z_RANGE_NM = 1000.0           # z-integration extends to b + Z_RANGE_NM

HB, _C, _ALPHA, ME_C2_EV = constants()
BETA, GAMMA = electron_kinematics(EE_KEV)


def P_of_energy(energy_eV, b_nm):
    """Eq. (eels_oblique) for a single (hbar*omega, b); returns P in 1/eV."""
    prefactor = np.sqrt(2.0 * ME_C2_EV * GAMMA * BETA ** 2)
    eps = epsilon(energy_eV, DELTA, MATERIAL)
    E_dc_nm = E_DC_V_PER_M * 1e-9      # V/nm

    def integrand(z_nm):
        denominator = E_dc_nm * (z_nm - b_nm) + E2_EV_NM / (4 * GAMMA) * (1 / z_nm - 1 / b_nm)
        # Gamma is in s/micron -> s/nm
        gamma_s_per_nm = 1e-3 * EELS_integrated_over_kpar_no_QE(
            energy_eV, z_nm * 1e-3, H_UM, BETA, eps)
        return gamma_s_per_nm / np.sqrt(denominator)

    val, _ = quad(integrand, b_nm * (1.0 + 1e-10), b_nm + Z_RANGE_NM,
                  epsabs=1e-10, epsrel=1e-5, limit=300)
    return prefactor * val / HB        # seconds -> 1/eV


def compute(energies, b_list, verbose=True):
    P = np.zeros((len(b_list), len(energies)))
    for j, b in enumerate(b_list):
        for i, E in enumerate(energies):
            P[j, i] = np.real(P_of_energy(E, b))
            if verbose and i % 50 == 0:
                print('  b = %g nm, %i/%i, hbar*omega = %.3f eV, P = %.4f 1/eV'
                      % (b, i, len(energies), E, P[j, i]), flush=True)
    N = np.array([cumulative_trapezoid(p, energies, initial=0.0) for p in P])
    Nn = np.array([n / n[-1] if n[-1] != 0 else n for n in N])
    return P, N, Nn


def _header(descr_col1, descr, units, b_list):
    lines = ['Column 1: %s [eV]' % descr_col1]
    for k, b in enumerate(b_list, start=2):
        lines.append('Column %i: %s at impact parameter b = %g nm [%s]' % (k, descr, b, units))
    lines.append('h = %g nm, Ee = %g keV.' % (H_UM * 1e3, EE_KEV))
    return '\n'.join(lines)


def save_tables(outdir, energies, b_list, P, N, Nn):
    outdir.mkdir(parents=True, exist_ok=True)
    specs = [
        ('Fig2b.txt', P, 'Electron energy loss hbar*omega',
         'Re[P(omega)], EELS probability density', 'eV^-1'),
        ('Fig2c.txt', N, 'Cutoff energy hbar*omega_c',
         'N(omega_c), cumulative yield', 'dimensionless'),
        ('Fig2d.txt', Nn, 'Cutoff energy hbar*omega_c',
         'N(omega_c)/N(E_max), normalized cumulative yield', 'dimensionless'),
    ]
    for name, arr, c1, descr, units in specs:
        np.savetxt(outdir / name, np.column_stack((energies, arr.T)),
                   header=_header(c1, descr, units, b_list), fmt='%.16e')
        print('Saved', outdir / name)


def load_tables(datadir):
    b = np.loadtxt(datadir / 'Fig2b.txt')
    c = np.loadtxt(datadir / 'Fig2c.txt')
    d = np.loadtxt(datadir / 'Fig2d.txt')
    return b[:, 0], b[:, 1:].T, c[:, 1:].T, d[:, 1:].T


def make_plots(energies, b_list, P, N, Nn):
    OUT.mkdir(parents=True, exist_ok=True)
    colors = matplotlib.colormaps['hot'](np.linspace(0, 1, 5))[:len(b_list)]
    figsize, fs, lw, dpi = (3.45, 2.6), 13, 1.5, 500

    def panel(name, y, ylabel, xlabel, yticks=None, legend=False):
        fig, ax = plt.subplots(figsize=figsize)
        for j, b in enumerate(b_list):
            ax.plot(energies, y[j], lw=lw, color=colors[j], label=r'$b=%g$ nm' % b)
        ax.set_xlabel(xlabel, fontsize=fs, labelpad=2)
        ax.set_ylabel(ylabel, fontsize=fs, labelpad=3)
        ax.set_xticks(np.arange(0, 12, 2))
        if yticks is not None:
            ax.set_yticks(yticks[0])
            ax.set_yticklabels(yticks[1])
        if legend:
            ax.legend(loc='best', markerscale=2, fontsize=fs, frameon=False,
                      handletextpad=0.2, handlelength=1)
        ax.tick_params(labelsize=fs, length=2, width=1, direction='in', which='both', pad=2.5)
        for ext in ('png', 'pdf'):
            fig.savefig(OUT / ('%s.%s' % (name, ext)), bbox_inches='tight',
                        pad_inches=0.04, dpi=dpi)
        return fig

    xl_loss = r'Electron energy loss $\hbar\omega$ (eV)'
    xl_cut = r'Cutoff energy $\hbar\omega_{\text{c}}$ (eV)'
    panel('Fig2b', P, r'$P(\omega)$ (eV$^{-1}$)', xl_loss,
          (np.arange(0, 6, 1), ['0', '1', '2', '3', '4', '5']), legend=True)
    panel('Fig2c', N, r'$N(\omega_{\text{c}})$', xl_cut,
          (np.arange(0, 3, 0.5), ['0.0', '0.5', '1.0', '1.5', '2.0', '2.5']))
    panel('Fig2d', Nn, r'$N(\omega_{\text{c}})/N(\omega_{\text{max}})$', xl_cut)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--recompute', action='store_true',
                    help='recompute from src/EELS.py and overwrite the data tables (slow)')
    ap.add_argument('--out-data-dir', type=Path, default=DATA,
                    help='directory read (default mode) / written (--recompute) for Fig2{b,c,d}.txt')
    ap.add_argument('--stride', type=int, default=1,
                    help='with --recompute, use every STRIDE-th point of the energy grid')
    ap.add_argument('--show', action='store_true', help='open plot windows')
    args = ap.parse_args()

    if min(B_LIST_NM) <= b_threshold_PEC_nm(E_DC_V_PER_M, GAMMA):
        print('WARNING: some b is below the PEC threshold distance.')

    if args.recompute:
        energies = ENERGY_GRID_EV[::args.stride]
        print('Recomputing (Ee=%g keV, beta=%.6f, gamma=%.6f)' % (EE_KEV, BETA, GAMMA))
        P, N, Nn = compute(energies, B_LIST_NM)
        save_tables(args.out_data_dir, energies, B_LIST_NM, P, N, Nn)
    else:
        energies, P, N, Nn = load_tables(args.out_data_dir)

    make_plots(energies, B_LIST_NM, P, N, Nn)
    print('Figures saved in', OUT)
    if args.show:
        plt.show()


if __name__ == '__main__':
    main()
