#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Fig. 4: PEC image-potential model versus the image potential of a real Si waveguide.

Panels
    (a) Potential energies versus distance z from the surface: U_DC + U_im(PEC), U_DC,
        U_im(PEC) and U_im(WG) (Si slab); horizontal dashed line = transverse energy
        E_perp = 0.15 eV; vertical dashed lines = threshold distance b_th (PEC) and the
        turning point b where U_DC + U_im(PEC) = E_perp.
    (b) Threshold distance b_th versus DC field E_DC, for the Si waveguide (numerical
        image-force balance) and for the PEC model.

Equations (labels as in the manuscript)
    PEC image potential, Eq. (eq_potential_image_approx):  U_im(z) = -e^2/(4 gamma z)
    DC potential, Eq. (eq_potential_DC):                   U_DC(z) = -e E_DC z (zero set at z_ref)
    General image force from Fresnel coefficients, Eq. (Fimgeneral) (src/image_force.py).
        The Si-waveguide potential is U_im(z) = Int_z^{z_max} F_im(z') dz' (U(z_max)=0).
    Threshold, Eq. (bthreshold):  F_DC(b_th) = -F_im(b_th)
        PEC: b_th = e/sqrt(4 gamma E_DC) = sqrt(1.439964547 V nm /(4 gamma E_DC));
        Si: root of e E_DC = |F_im(b_th)| (Brent), with F_im from Eq. (Fimgeneral).

Parameters
    Si slab, h = 200 nm, Ee = 200 keV (v ~ 0.70 c), extra loss delta = 0.2 added to Im(eps),
    E_DC = 1e8 V/m in (a), E_DC = 1e6..1e9 V/m (100 log-spaced values) in (b).
    (a): z in [0.5, 20] nm (250 points); force integral on eta in [0,70] (500 pts) and
         hbar*omega in [0.02,70] eV (300 pts).  (b): eta in [0,100] (2000), hbar*omega in [0,100] eV (1000).

Usage
    python figures/Fig4_image_potential_threshold.py                  # plot data/Fig4{a,b}.txt (fast)
    python figures/Fig4_image_potential_threshold.py --recompute      # recompute and overwrite
    python figures/Fig4_image_potential_threshold.py --recompute --stride 10 --out-data-dir /tmp/x
Runtime: default < 5 s. --recompute: panel (a) ~ minutes, panel (b) ~ tens of minutes
    (--stride thins the E_DC grid of (b)).
Outputs: figures/output/Fig4a.{png,pdf}, Fig4b.{png,pdf}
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
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq

from image_force import (electron_kinematics, Fz_im_eV_per_um, U_im_PEC_eV,
                         b_threshold_PEC_nm)

# ---------------- parameters ----------------
MATERIAL = 'Si'
DELTA = 0.2
H_UM = 0.2
EE_KEV = 200.0
BETA, GAMMA = electron_kinematics(EE_KEV)

# panel (a)
E_DC_A = 1e8                          # V/m
Z_GRID_NM = np.linspace(0.5, 20, 250)
EPERP_EV = 0.15
Z_REF_INDEX = len(Z_GRID_NM) // 2 + 20   # DC potential is zero at z_ref
FORCE_GRID_A = dict(eta_max=70, n_eta=500, E_max=70.0, n_E=300, E_min=0.02)
XLIM, YLIM = (0, 20), (-0.6, 1.2)

# panel (b)
E_DC_B = np.logspace(6, 9, 100)
FORCE_GRID_B = dict(eta_max=100, n_eta=2000, E_max=100.0, n_E=1000, E_min=0.0)

HEADER_A = '\n'.join([
    'Column 1: Distance z from the surface [nm].',
    'Column 2: Total PEC potential energy U_DC + U_im_PEC [eV].',
    'Column 3: DC potential energy U_DC [eV].',
    'Column 4: PEC image potential energy U_im_PEC [eV].',
    'Column 5: Waveguide image potential energy U_im_WG [eV].',
    'Column 6: Chosen transverse electron energy E_perp [eV] (horizontal dashed line).',
])
HEADER_B = '\n'.join([
    'Column 1: Applied DC electric field E_DC [V/m].',
    'Column 2: Waveguide threshold distance b_th [nm], from numerical image-force balance.',
    'Column 3: PEC threshold distance b_th [nm], from the analytical model.',
    'Material = %s, electron kinetic energy = %g keV, waveguide thickness = %g nm.'
    % (MATERIAL, EE_KEV, H_UM * 1e3),
])


# ---------------- computation ----------------
def compute_4a():
    """Potentials of panel (a) in eV; z in nm."""
    z_nm = Z_GRID_NM
    z_um = z_nm * 1e-3
    # Si waveguide: U(z) = Int_z^{z_max} F dz'   (F in eV/um, z in um -> eV)
    F = np.array([Fz_im_eV_per_um(zz, H_UM, BETA, GAMMA, DELTA, MATERIAL, **FORCE_GRID_A)
                  for zz in z_um])
    fwd = cumulative_trapezoid(F, z_um, initial=0)
    U_wg = fwd[-1] - fwd
    U_pec = U_im_PEC_eV(z_nm, GAMMA)
    U_dc = E_DC_A * 1e-9 * (z_nm[Z_REF_INDEX] - z_nm)      # V/nm * nm = eV
    return np.column_stack((z_nm, U_dc + U_pec, U_dc, U_pec, U_wg,
                            np.full_like(z_nm, EPERP_EV)))


def find_b_wg_um(E_DC, b_min=1e-4, b_max=1e-1, max_expand=100):
    """Root of e*E_DC = |F_im(b)| in microns (nan if no sign change)."""
    target = E_DC * 1e-6          # e*E_DC in eV/micron

    def f(b):
        return target - abs(Fz_im_eV_per_um(b, H_UM, BETA, GAMMA, DELTA, MATERIAL,
                                            **FORCE_GRID_B))

    f_lo, f_hi = f(b_min), f(b_max)
    n = 0
    while f_lo * f_hi > 0 and n < max_expand:
        b_min, b_max = b_min / 10, b_max * 10
        f_lo, f_hi = f(b_min), f(b_max)
        n += 1
    if f_lo * f_hi > 0:
        return np.nan
    try:
        return brentq(f, b_min, b_max)
    except ValueError:
        return np.nan


def compute_4b(E_dc_list):
    rows = []
    for E in E_dc_list:
        b = find_b_wg_um(E)
        if not np.isnan(b):
            rows.append((E, b * 1e3, b_threshold_PEC_nm(E, GAMMA)))
            print('E_DC = %.3e V/m: b_th(Si) = %.3f nm, b_th(PEC) = %.3f nm'
                  % (E, rows[-1][1], rows[-1][2]), flush=True)
    return np.array(rows)


def turning_point_nm(z_nm, U_tot, Eperp):
    """First crossing of U_tot(z) = Eperp (linear interpolation); nan if none."""
    idx = np.where(np.diff(np.sign(U_tot - Eperp)) != 0)[0]
    if len(idx) == 0:
        return np.nan
    i = idx[0]
    return z_nm[i] + (Eperp - U_tot[i]) * (z_nm[i + 1] - z_nm[i]) / (U_tot[i + 1] - U_tot[i])


# ---------------- plotting ----------------
STYLE = dict(figsize=(3.45, 2.6), fs=13, lw=1.5, dpi=500)


def _finish(fig, ax, name, labelpadx, labelpady, pad, pad_inches):
    fs = STYLE['fs']
    ax.tick_params(labelsize=fs, length=2, width=1, direction='in', which='both', pad=pad)
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ('png', 'pdf'):
        fig.savefig(OUT / ('%s.%s' % (name, ext)), bbox_inches='tight', pad_inches=pad_inches,
                    facecolor='white', dpi=STYLE['dpi'])


def plot_4a(tab):
    z, U_tot, U_dc, U_pec, U_wg, Eperp = tab.T
    Eperp = Eperp[0]
    bth = float(b_threshold_PEC_nm(E_DC_A, GAMMA))
    b_turn = turning_point_nm(z, U_tot, Eperp)
    lw, fs = STYLE['lw'], STYLE['fs']
    fig, ax = plt.subplots(figsize=STYLE['figsize'])

    def clipped(y, **kw):       # only draw points inside the visible window
        m = (z >= XLIM[0]) & (z <= XLIM[1]) & (y >= YLIM[0]) & (y <= YLIM[1])
        ax.plot(z[m], y[m], lw=lw, **kw)

    clipped(U_tot, label=r'$U^{\text{dc}} + U^{\text{im}}_{\text{PEC}}$')
    clipped(U_dc, label=r'$U^{\text{dc}}$')
    clipped(U_pec, label=r'$U^{\text{im}}_{\text{PEC}}$')
    clipped(U_wg, label=r'$U^{\text{im}}_{\text{WG}}$')
    ax.plot([bth, bth], YLIM, color='black', ls='--', lw=lw, label=r'$b_{\text{th}}$')
    if XLIM[0] <= b_turn <= XLIM[1]:
        ax.plot([b_turn, b_turn], YLIM, color='gray', ls='--', lw=lw, label=r'$b$')
    ax.plot(XLIM, [Eperp, Eperp], color='gray', ls='--', lw=lw, label=r'$\mathcal{E}_\perp$')
    ax.set_xlim(*XLIM)
    ax.set_ylim(*YLIM)
    ax.set_xticks(np.arange(0, 25, 5))
    ax.set_xlabel(r'$z$ (nm)', fontsize=fs, labelpad=2)
    ax.set_ylabel(r'Potentials (eV)', fontsize=fs, labelpad=3)
    ax.legend(loc='best', markerscale=2, ncols=2, fontsize=fs, frameon=False,
              handletextpad=0.2, handlelength=1)
    _finish(fig, ax, 'Fig4a', 2, 3, 2.5, 0.04)


def plot_4b(tab):
    E, b_wg, b_pec = tab.T
    fs = STYLE['fs']
    fig, ax = plt.subplots(figsize=STYLE['figsize'])
    ax.plot(E, b_wg, '-', lw=STYLE['lw'], label='Si waveguide')
    ax.plot(E, b_pec, '-', lw=STYLE['lw'], label='PEC')
    ax.set_xscale('log')
    ax.set_xlabel(r'$E^{\text{dc}}$ (V/m)', fontsize=fs, labelpad=3)
    ax.set_ylabel(r'$b_{\text{th}}$ (nm)', fontsize=fs, labelpad=2)
    ax.legend(loc='best', markerscale=2, fontsize=fs, frameon=False,
              handletextpad=0.2, handlelength=1)
    _finish(fig, ax, 'Fig4b', 3, 2, 3, 0.01)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--recompute', action='store_true',
                    help='recompute from the Fresnel/image-force integrals and overwrite tables')
    ap.add_argument('--out-data-dir', type=Path, default=DATA,
                    help='directory read (default) / written (--recompute) for Fig4{a,b}.txt')
    ap.add_argument('--stride', type=int, default=1,
                    help='with --recompute, use every STRIDE-th E_DC value for panel (b)')
    ap.add_argument('--only', choices=['a', 'b'], help='only panel a or b')
    ap.add_argument('--show', action='store_true', help='open plot windows')
    args = ap.parse_args()
    d = args.out_data_dir

    bth = float(b_threshold_PEC_nm(E_DC_A, GAMMA))
    print('Ee = %g keV, beta = %.6f, gamma = %.6f, PEC b_th(E_DC=1e8 V/m) = %.3f nm'
          % (EE_KEV, BETA, GAMMA, bth))

    for panel in ('a', 'b'):
        if args.only and args.only != panel:
            continue
        fname = d / ('Fig4%s.txt' % panel)
        if args.recompute:
            d.mkdir(parents=True, exist_ok=True)
            if panel == 'a':
                tab = compute_4a()
                np.savetxt(fname, tab, header=HEADER_A, fmt='%.16e', delimiter='\t')
            else:
                tab = compute_4b(E_DC_B[::args.stride])
                np.savetxt(fname, tab, header=HEADER_B, fmt='%.16e', delimiter='\t')
            print('Saved', fname)
        else:
            tab = np.loadtxt(fname)
        (plot_4a if panel == 'a' else plot_4b)(tab)
    print('Figures saved in', OUT)
    if args.show:
        plt.show()


if __name__ == '__main__':
    main()
