#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Fig. 1 -- EELS of a free electron moving parallel to a planar Si waveguide.

Panels (Fig. 1a is a schematic of the geometry and is not produced here):
  (b)  Wave-vector- and energy-resolved EELS probability per unit path length,
       Gamma_kpar(b, omega), as a colour map in the (k_par, hbar*omega) plane
       for impact parameter b = 50 nm  (data/Fig1b.txt.gz).
  (c)  Same for b = 1 nm                  (data/Fig1c.txt.gz).
  (d)  Close-up of (b) at low energy/wave vector, hbar*omega <= 2 eV,
       k_par <= 20 1/um, where the waveguide modes are resolved (data/Fig1d.txt.gz).
  (e)  EELS probability per unit path length integrated over k_par,
       Gamma(b, omega), versus energy loss for b = 0, 1, 10, 50 nm
       (data/Fig1e.txt). Written as two figures: y axis on the left and on
       the right (the latter is the one used next to panel (d)).
  Green lines in (b-d): light line k_par = omega/c (solid) and electron line
  k_par = omega/v (dashed). Modes are excited below the electron line.

Equations (labels as in the manuscript): Eq. (eels_b_plane), Gamma_kpar(b, omega), is used
for (b-d) via EELS.EELS_no_QE; Eq. (eels_a_plane), its integral over k_par,
is used for (e) via EELS.EELS_integrated_over_kpar_no_QE. Both functions
return seconds; dividing by hbar [eV s] converts to eV^-1 (per um in (e)).

Parameters: waveguide thickness h = 200 nm, electron kinetic energy
Ee = 200 keV (beta = v/c from the relativistic relation), vacuum on both
sides (eps1 = eps3 = 1), core eps2(omega) = Si permittivity from tabulated
n,k data (src/permittivity_epsilon.py) with an extra imaginary part
delta = 0.2 added as loss.

Usage
-----
    python figures/Fig1_planar_waveguide_EELS.py             # plot from data/Fig1*.txt (fast)
    python figures/Fig1_planar_waveguide_EELS.py --recompute # recompute and overwrite data/Fig1*.txt
    options: --n N (grid points per axis, default 400),
             --out-data-dir DIR (where --recompute writes; default data/)
Runtime: plotting a few seconds; full --recompute (N=400) roughly 5 min
(three 400x400 maps at ~0.25 ms/point plus 4x400 integrals at ~0.1 s each).
Figures go to figures/output/ (PNG and PDF).
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
DATA = ROOT / 'data'
OUT = ROOT / 'figures' / 'output'
OUT.mkdir(parents=True, exist_ok=True)

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.ticker as ticker

from global_constants import constants

# ---------------------------------------------------------------- parameters
hb, c, alpha, me_c2_eV = constants()
AUX = hb * c                       # eV*um : hbar*omega = AUX * (omega/c)
H_UM = 0.2                         # waveguide thickness h [um]
EE_EV = 200e3                      # electron kinetic energy [eV]
BETA = np.sqrt(1 - (1 + EE_EV / me_c2_eV) ** (-2))
MATERIAL, DELTA = 'Si', 0.2        # extra loss added to Im(eps2)
ALMOST_ZERO = 1e-21                # log-scale colour map cannot show zero
S_TO_INV_EV = 1 / hb               # EELS_* return seconds -> eV^-1

# panel -> (b [nm], k_par range [1/um], energy range [eV])
MAPS = {
    'Fig1b': (50.0, (1e-1, 80.0), (1e-1, 10.0)),
    'Fig1c': (1.0, (1e-1, 80.0), (1e-1, 10.0)),
    'Fig1d': (50.0, (1e-2, 20.0), (1e-2, 2.0)),
}
B_LIST_NM = [0, 1, 10, 50]         # Fig. 1e
E_RANGE_1E = (1e-1, 10.0)

# plot style
FIGSIZE, FIGSIZE_E = [4.5, 3], [3.45, 3]
FS, PAD, LPX, LPY, DPI = 13, 2.5, 2, 3, 500


def _fmt(x, pos):
    return r'$10^{{{}}}$'.format(int('{:.2e}'.format(x).split('e')[1]))


# ------------------------------------------------------------------ compute
def compute_map(b_nm, krange, erange, N):
    """Gamma_kpar(b,omega) in eV^-1 on an (energy, k_par) grid, flattened C-order."""
    from EELS import EELS_no_QE
    from permittivity_epsilon import epsilon
    ks, es = np.linspace(*krange, N), np.linspace(*erange, N)
    Z = np.empty((N, N))
    for i, e in enumerate(es):
        eps2 = epsilon(e, DELTA, MATERIAL)
        for j, k in enumerate(ks):
            u = k / (e / AUX)              # k_par / (omega/c)
            val = EELS_no_QE(e, u, b_nm * 1e-3, H_UM, BETA, eps2) if u >= 1 / BETA else ALMOST_ZERO
            Z[i, j] = np.real(val)
    X, Y = np.meshgrid(ks, es)
    return X.ravel(), Y.ravel(), (Z * S_TO_INV_EV).ravel()


def compute_spectra(N):
    """Gamma(b,omega) in eV^-1 um^-1: columns energy, then one per b in B_LIST_NM."""
    from EELS import EELS_integrated_over_kpar_no_QE
    from permittivity_epsilon import epsilon
    es = np.linspace(*E_RANGE_1E, N)
    cols = [es]
    for b_nm in B_LIST_NM:
        cols.append(np.array([np.real(EELS_integrated_over_kpar_no_QE(
            e, b_nm * 1e-3, H_UM, BETA, epsilon(e, DELTA, MATERIAL))) for e in es]) * S_TO_INV_EV)
    return np.column_stack(cols)


def save_txt(path, columns, descriptions, notes):
    header = ["Column %i: %s" % (i, d) for i, d in enumerate(descriptions, 1)] + [notes]
    np.savetxt(path, np.column_stack(columns), header="\n".join(header), fmt="%.16e")
    print("wrote", path)


def recompute_all(N, outdir):
    outdir.mkdir(parents=True, exist_ok=True)
    desc = ["Parallel wave vector k_parallel [um^-1]", "Electron energy loss hbar*omega [eV]",
            "Wave-vector-resolved EELS [eV^-1]"]
    for name, (b_nm, kr, er) in MAPS.items():
        print('computing', name)
        x, y, z = compute_map(b_nm, kr, er, N)
        label = "b = %g nm%s" % (b_nm, " with zoom" if name == 'Fig1d' else "")
        save_txt(outdir / (name + '.txt.gz'), [x, y, z], desc,
                 "Grid shape (energy, wave vector) = (%i, %i); %s, h = 200 nm, Ee = 200 keV. " % (N, N, label))
    print('computing Fig1e')
    tab = compute_spectra(N)
    save_txt(outdir / 'Fig1e.txt', tab.T, ["Electron energy loss hbar*omega [eV]"] + [
        "Wave-vector-integrated EELS per unit path length at b = %g nm [eV^-1 um^-1]" % b
        for b in B_LIST_NM], "h = 200 nm, Ee = 200 keV. ")


# --------------------------------------------------------------------- plot
def load_map(datadir, name):
    x, y, z = np.loadtxt(datadir / (name + '.txt.gz'), unpack=True)
    n = int(round(np.sqrt(x.size)))
    return x.reshape(n, n), y.reshape(n, n), z.reshape(n, n)


def plot_map(name, datadir):
    X, Y, Z = load_map(datadir, name)
    zoom = name == 'Fig1d'
    limits = [X.min(), X.max(), Y.min(), Y.max()]
    cmap = plt.cm.hot
    bounds = np.logspace(-5, 0, 21)                 # colour scale saturates at 1e-5 .. 1
    norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
    fig = plt.figure(figsize=FIGSIZE)
    plt.xlabel(r'Parallel wave vector $k_\parallel$ (1/$\mu$m)', fontsize=FS, labelpad=LPX)
    plt.ylabel(r'Electron energy loss $\hbar\omega$ (eV)', fontsize=FS, labelpad=LPY)
    plt.tick_params(labelsize=FS, length=2, width=1, direction="in", which='both', pad=PAD)
    im = plt.imshow(Z, extent=limits, cmap=cmap, aspect='auto', interpolation='bicubic',
                    origin='lower', norm=norm)
    cbar = plt.colorbar(im, fraction=0.2, pad=0.04, format=ticker.FuncFormatter(_fmt))
    cbar.set_ticks([10.0 ** p for p in range(-5, 1)])
    cbar.ax.set_title(r'$\Gamma_{k_\parallel}(b,\omega)$ (eV$^{-1}$)', fontsize=FS, pad=PAD + 8)
    cbar.ax.tick_params(labelsize=FS, width=0.1, direction="in", which='both', length=2, pad=PAD)

    xmin, xmax, ymin, ymax = limits
    ey = Y[:, 0]
    xe = ey / (AUX * BETA)                          # electron line k = omega/v
    m = (xe >= xmin) & (xe <= xmax)
    plt.plot(xe[m], ey[m], '--', color='green')
    kx = X[0]
    yl = kx * AUX                                   # light line  omega = c k
    m = (yl >= ymin) & (yl <= ymax)
    plt.plot(kx[m], yl[m], '-', color='green')
    if zoom:
        plt.text(5, 0.8, r"$k_\parallel = \omega/v$", color='green', rotation=42, fontsize=FS)
        plt.text(0.5, 0.6, r"$k_\parallel = \omega/c$", color='green', rotation=60, fontsize=FS)
    else:
        plt.xticks(np.arange(10, 90, 10))
        plt.text(40, 6.5, r"$k_\parallel = \omega/v$", color='green', rotation=47, fontsize=FS)
        plt.text(11, 3.8, r"$k_\parallel = \omega/c$", color='green', rotation=52, fontsize=FS)
    save(fig, name)


def plot_spectra(datadir):
    tab = np.loadtxt(datadir / 'Fig1e.txt')
    colors = plt.cm.hot(np.linspace(0, 1, 6))[:len(B_LIST_NM)]
    for right in (False, True):
        fig, ax = plt.subplots(figsize=FIGSIZE_E)
        ax.set_xlabel(r'Electron energy loss $\hbar\omega$ (eV)', fontsize=FS, labelpad=LPX)
        ax.set_ylabel(r'$\Gamma(b,\omega)$ (eV$^{-1}$ $\mu$m$^{-1}$)', fontsize=FS, labelpad=LPY)
        for k, b in enumerate(B_LIST_NM):
            ax.plot(tab[:, 0], tab[:, k + 1], '-', lw=1.5, color=colors[k], label=rf'$b = {b} \ \mathrm{{nm}}$')
        ax.tick_params(labelsize=FS, length=2, width=1, direction="in", which='both', pad=PAD)
        if right:
            ax.yaxis.set_ticks_position('both')
            ax.yaxis.tick_right()
            ax.yaxis.set_label_position("right")
            ax.tick_params(axis='y', which='both', direction='in', right=True, left=True)
        ax.set_xticks(np.arange(0, 12, 2))
        ax.legend(loc='best', markerscale=2, fontsize=FS, frameon=False, handletextpad=0.2, handlelength=1)
        save(fig, 'Fig1e_right' if right else 'Fig1e')


def save(fig, stem):
    for ext in ('png', 'pdf'):
        fig.savefig(OUT / f'{stem}.{ext}', bbox_inches='tight', pad_inches=0.04,
                    facecolor='white', dpi=DPI)
    print('saved', OUT / f'{stem}.png')
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    p.add_argument('--recompute', action='store_true',
                   help='recompute from src/EELS.py and overwrite Fig1b-e data files')
    p.add_argument('--n', type=int, default=400, help='grid points per axis for --recompute')
    p.add_argument('--out-data-dir', type=Path, default=DATA,
                   help='where --recompute writes (and the plots then read from)')
    a = p.parse_args()
    datadir = DATA
    if a.recompute:
        recompute_all(a.n, a.out_data_dir)
        datadir = a.out_data_dir
    for name in MAPS:
        plot_map(name, datadir)
    plot_spectra(datadir)


if __name__ == '__main__':
    main()
