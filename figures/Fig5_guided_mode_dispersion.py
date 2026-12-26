#!/usr/bin/env python3
"""
Fig. 5 (b, c): guided modes of a Si waveguide on sapphire, computed with BEM.

Panel (a) of the paper is a cross-section schematic and is not generated here.

Panels
------
(b) Dispersion relation of the guided modes.  The EELS probability Gamma(b,w)
    (electron at b = 50 nm above the waveguide top surface) was computed with
    the 2D (translation-invariant) BEM for many electron energies.  Each
    electron velocity v maps a spectrum onto the (k_y, hbar*omega) plane via
    the phase-matching condition omega = v k_y, i.e. k_y = (c/v) * omega/c.
    Plotted: Gamma/max(Gamma) on a logarithmic colour scale (1e-3 .. 1),
    the light lines of sapphire and Si (E = hbar c k_y / n) and the 100 keV
    electron line (E = hbar v k_y).
(c) Impact-parameter dependence of Gamma(b, w) at the energies of mode 1
    (0.613 eV) and mode 2 (1.2305 eV) for a 100 keV electron (solid), with
    the exponential fit  Gamma(b) = A exp(-2 kappa b)  (dashed).

Data
----
data/Fig5b.txt.gz  (tab-separated, 360000 rows = 600 x 600 mesh, C order:
                 photon energy varies slowest, c/v fastest)
    1  k_y                       [1/um]
    2  photon energy hbar*omega  [eV]
    3  Gamma/max(Gamma)          [dimensionless], from log10-spline
                                 interpolation in (E, c/v)
    4  sapphire light line       [eV]
    5  Si light line             [eV]
    6  100 keV electron line     [eV]
data/Fig5c.txt  (NaN-padded; column pairs, see header)
    1,2  b [nm], Gamma [1/(eV um)] mode 1 numerical
    3,4  b [nm], Gamma             mode 1 fit
    5-8  same for mode 2
    The header holds A_fit [1/(eV um)] and kappa*W for each mode.

Parameters: W = 500 nm, h = 300 nm, eps_Si = 12.25 + 0.5i (panel b) /
12.25 + 0.2i (panel c), eps_sapphire = 3.13, b = 50 nm (panel b).

How the data were generated
---------------------------
BEM2D runs (private software, not included) give Gamma on a grid of
(photon energy, electron energy); the processing (floor, log10 spline,
mapping to k_y) and the exponential fit (scipy curve_fit of Gamma vs
b = z - h) were done in the old scripts
simulations/bem2d/postprocessing/plot_Fig5b_*.py and plot_Fig5c_*.py.  This script only plots.

Usage:  python Fig5_guided_mode_dispersion.py
"""
import re
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
OUT = ROOT / 'figures' / 'output'

W_NM = 500.0            # waveguide width [nm]
KY_LIM = (1.75, 15.0)   # visible axes of panel (b)
E_LIM = (0.25, 1.25)
COLORS = ['#1f77b4', '#ff7f0e']

FONT = 12
TICK = dict(labelsize=FONT, length=2, width=1, direction='in', which='both', pad=3)


def exp_fit(b, amp, kappa_w, width=W_NM):
    """Exponential decay of the EELS probability with impact parameter b.

    Gamma(b) = A * exp(-2 * kappa * b) = A * exp(-2 * (kappa*W) * b / W)

    b and width in the same units (nm); kappa_w = kappa*W is dimensionless.
    """
    return amp * np.exp(-2.0 * kappa_w * np.asarray(b) / width)


def load_Fig5b(path=DATA / 'Fig5b.txt.gz', shape=(600, 600)):
    """Return k_y, E, Gamma_norm (each reshaped to `shape`) and the line columns."""
    t = np.loadtxt(path, comments='#')
    n = shape[0] * shape[1]
    if t.shape[0] != n:
        raise ValueError('Fig5b.txt.gz: expected %d rows, got %d' % (n, t.shape[0]))
    ky, e, g = (t[:, i].reshape(shape) for i in range(3))
    return ky, e, g, t[:, 3:6]


def load_Fig5c(path=DATA / 'Fig5c.txt'):
    """Return list of dicts per mode with data/fit curves and (A, kappa*W, energy)."""
    t = np.loadtxt(path, comments='#')
    text = Path(path).read_text().splitlines()
    pars = []
    for line in text:
        m = re.match(r'#\s*Mode (\d): photon energy = ([\d.eE+-]+) eV; A_fit = '
                     r'([\d.eE+-]+) .*kappa\*W = ([\d.eE+-]+)', line)
        if m:
            pars.append(dict(energy=float(m.group(2)), A=float(m.group(3)),
                             kappa_w=float(m.group(4))))
    modes = []
    for i, p in enumerate(pars):
        c = t[:, 4 * i:4 * i + 4]
        md = ~np.isnan(c[:, 0])
        mf = ~np.isnan(c[:, 2])
        p.update(b_data=c[md, 0], g_data=c[md, 1], b_fit=c[mf, 2], g_fit=c[mf, 3])
        modes.append(p)
    return modes


def plot_panel_b(ax, fig):
    ky, e, g, lines = load_Fig5b()
    # reference lines are straight through the origin: E_line = slope * k_y
    q = np.linspace(KY_LIM[0] - 0.5, KY_LIM[1] + 0.5, 400)
    slopes = lines[-1] / ky.ravel()[-1]
    im = ax.pcolormesh(ky, e, g, shading='gouraud', cmap='coolwarm',
                       norm=LogNorm(vmin=1e-3, vmax=1.0), rasterized=True)
    ax.plot(q, slopes[0] * q, '-', lw=1.5, color='green', label=r'$n_{\text{sapphire}}$')
    ax.plot(q, slopes[1] * q, '-', lw=1.5, color='green', label=r'$n_{\text{Si}}$')
    ax.plot(q, slopes[2] * q, '--', lw=1.5, color='grey', label='100 keV')
    ax.set_xlim(*KY_LIM)
    ax.set_xticks([2.5, 5.0, 7.5, 10.0, 12.5, 15.0])
    ax.set_xticklabels(['2.5', '5.0', '7.5', '10.0', '12.5', '15.0'], fontsize=FONT - 2)
    ax.set_ylim(*E_LIM)
    ax.tick_params(**TICK)
    cbar = fig.colorbar(im, ax=ax, pad=0.02, fraction=0.046)
    cbar.ax.tick_params(**TICK)
    cbar.ax.set_title(r'$\Gamma$ (a.u.)', fontsize=FONT)
    ax.set_xlabel(r'Parallel wave vector $k_y$ ($1/\mu$m)', fontsize=FONT, labelpad=3)
    ax.set_ylabel('Photon energy (eV)', fontsize=FONT, labelpad=2)
    ax.legend(loc='upper left', bbox_to_anchor=(0.0, 0.9), fontsize=FONT, frameon=False, labelspacing=0.1,
              handletextpad=0.2, handlelength=1)


def plot_panel_c(ax):
    for i, m in enumerate(load_Fig5c()):
        ax.plot(m['b_data'], m['g_data'], '-', lw=1.8, color=COLORS[i], alpha=0.7,
                label='mode = %d' % (i + 1))
        # fit curve evaluated from the analytic form with the tabulated A, kappa*W
        ax.plot(m['b_fit'], exp_fit(m['b_fit'], m['A'], m['kappa_w']), '--', lw=1.8,
                color=COLORS[i], label='Exponential fit' if i == 1 else None)
    ax.plot([], [], color='white', label=r'$\mathcal{E} = 100$ keV')
    ax.set_xlabel(r'Impact parameter $b$ (nm)', fontsize=FONT, labelpad=3)
    ax.set_ylabel(r'$\Gamma(b,\omega)$ (eV$^{-1}$ $\mu$m$^{-1}$)', fontsize=FONT, labelpad=2)
    ax.set_xticks(np.arange(0, 450, 50), ['0', '', '100', '', '200', '', '300', '', '400'])
    ax.tick_params(**TICK)
    ax.legend(loc='best', markerscale=2, fontsize=FONT, frameon=False,
              handletextpad=0.2, handlelength=1)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for name, size in (('b', (4.8, 3.6)), ('c', (4.2, 3.6))):
        fig, ax = plt.subplots(figsize=size)
        if name == 'b':
            plot_panel_b(ax, fig)
            ax.text(0.04, 0.96, '(b)', transform=ax.transAxes, fontsize=FONT, fontweight='bold', va='top')
        else:
            plot_panel_c(ax)
            ax.text(0.96, 0.96, '(c)', transform=ax.transAxes, fontsize=FONT, fontweight='bold',
                    va='top', ha='right')
        for ext in ('png', 'pdf'):
            fig.savefig(OUT / ('Fig5%s.%s' % (name, ext)), bbox_inches='tight',
                        pad_inches=0.02, dpi=300)
        plt.close(fig)
        print('saved', OUT / ('Fig5%s.png' % name))


if __name__ == '__main__':
    main()
