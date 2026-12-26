#!/usr/bin/env python3
"""
Fig. 7 (b, c): DC potential of a PEC waveguide above a grounded-type bottom gate.

Panel (a) of the paper is a schematic.  Geometry (lengths in units of the
waveguide width W): a PEC rectangular wire (width W, height h, corner rounding
radius s/W = 0.1, potential V0) at a distance d above a planar PEC bottom gate
(potential V1).  The bottom gate is treated as a mirror (g_eps = -1) of the
wire in the boundary-element solution.

Panels
------
(b) V_DC(x=0, z)/(V1 - V0) above the wire top, h/W = 0.5, for
    d/W = 0.2, 0.5, 1, 2, 3.
(c) same quantity at fixed d/W = 0.2 for h/W = 0.2, 0.5, 1, 2, 3.
The horizontal axis is the distance above the wire top surface,
(z - d - h)/W in the manuscript convention (z = 0 at the bottom PEC gate).
The solver coordinate is measured from the wire center. In the code, both
y and h are already normalized by W, so y - h/2 gives the plotted distance
(0 .. 0.25).

Data (tab-separated, '#' header; potentials are already sign-flipped, i.e.
-phi_solver, where the solver sets wire = 1 and gate = 0, so Delta V = 1)
--------------------------------------------------------------------------
data/Fig7b.txt : 1 distance (shared) ; 2-6 potential for d/W = 0.2,0.5,1,2,3
data/Fig7c.txt : column pairs (distance, potential) for h/W = 0.2,0.5,1,2,3

Method
------
simulations/vertical_gating/dy.cpp (+ d.h): BEM with N = 400 points; prints
"y V" for y from h/2 + 1e-5 to h/2 + 0.25 in 100 steps.  Run as
    dy.out h/W s/W d/W N

Usage
-----
python Fig7_dc_potential_vertical_gating.py                  # plot data/Fig7*.txt
python Fig7_dc_potential_vertical_gating.py --recompute      # -> figures/output/recomputed_data
python Fig7_dc_potential_vertical_gating.py --recompute --out-data-dir data   # overwrite data/
"""
import argparse
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
OUT = ROOT / 'figures' / 'output'
SRC = ROOT / 'simulations' / 'vertical_gating' / 'dy.cpp'

H0, D0 = 0.5, 0.2          # fixed h/W (panel b) and d/W (panel c)
S = 0.1                    # rounding radius s/W
N = 400
LIST_D = [0.2, 0.5, 1, 2, 3]
LIST_H = [0.2, 0.5, 1, 2, 3]

FONT = 12
TICK = dict(labelsize=FONT, length=2, width=1, direction='in', which='both', pad=2.5)
CMAP = plt.get_cmap('hot')
NORM = Normalize(vmin=min(LIST_H), vmax=1.5 * max(LIST_H))


def compile_solver(workdir):
    """Compile simulations/vertical_gating/dy.cpp into <workdir>/dy.out."""
    exe = Path(workdir) / 'dy.out'
    subprocess.run(['g++', '-O2', '-w', '-o', str(exe), str(SRC)], check=True,
                   cwd=SRC.parent)
    return exe


def run_dy(exe, h, s, d, n):
    """Return (distance above wire top, -V) as plotted in the paper."""
    res = subprocess.run([str(exe), str(h), str(s), str(d), str(n)],
                         capture_output=True, text=True, check=True)
    rows = []
    for line in res.stdout.splitlines():
        try:
            rows.append([float(v) for v in line.split()])
        except ValueError:
            continue
    y, v = np.array(rows).T
    # y and h are already normalized by W; this is (z-d-h)/W in the paper.
    return y - h / 2, -v


def recompute(out_dir):
    """Recompute Fig7b.txt and Fig7c.txt with dy.cpp and write them to out_dir."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        exe = compile_solver(tmp)
        cb = [run_dy(exe, H0, S, d, N) for d in LIST_D]
        cc = [run_dy(exe, h, S, D0, N) for h in LIST_H]
    common = ('Recomputed with simulations/vertical_gating/dy.cpp; distance = (z-d-h)/W (z = 0 at the bottom gate), '
              'potential = -phi_solver (Delta V = 1); s/W = %g; N = %d.' % (S, N))
    np.savetxt(out_dir / 'Fig7b.txt', np.column_stack([cb[0][0]] + [c[1] for c in cb]),
               fmt='%.16e', delimiter='\t',
               header='Fig. 7b. ' + common + '\nColumn 1: distance; columns 2-6: d/W = '
               + ', '.join(map(str, LIST_D)) + '; h/W = %g.' % H0)
    # curves may differ by one point (float loop in dy.cpp): NaN-pad shorter ones
    cols = [a for c in cc for a in c]
    tab = np.full((max(map(len, cols)), len(cols)), np.nan)
    for i, col in enumerate(cols):
        tab[:len(col), i] = col
    np.savetxt(out_dir / 'Fig7c.txt', tab,
               fmt='%.16e', delimiter='\t',
               header='Fig. 7c. ' + common + '\nColumn pairs (distance, potential) for h/W = '
               + ', '.join(map(str, LIST_H)) + '; d/W = %g.' % D0)
    return out_dir


def plot_curves(ax, curves, values, title, label):
    """curves: list of (x, y); one 'hot' colour per value."""
    for (x, y), val in zip(curves, values):
        ok = ~(np.isnan(x) | np.isnan(y))      # drop NaN padding
        x, y = x[ok], y[ok]
        ax.plot(x, y, '-', lw=1.5, color=CMAP(NORM(val)), label='%.1f' % val)
    ax.set_xlabel(r'$(z-d-h)/W$', fontsize=FONT, labelpad=2)
    ax.set_xticks(np.arange(0, 0.3, 0.05))
    ax.set_yticks([-1, -0.95, -0.9, -0.85, -0.8])
    ax.set_ylim(-1.01, -0.78)
    ax.tick_params(**TICK)
    ax.legend(loc='upper left', bbox_to_anchor=(0.0, 0.93), title=title,
              title_fontsize=FONT - 2, fontsize=FONT - 1, frameon=False,
              handletextpad=0.2, handlelength=1, labelspacing=0.2)
    ax.text(0.04, 0.96, label, transform=ax.transAxes, fontsize=FONT, fontweight='bold',
            va='top')


def make_figure(tb, tc, stem='Fig7'):
    OUT.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(3.9, 3.2))
    plot_curves(ax, [(tb[:, 0], tb[:, j + 1]) for j in range(len(LIST_D))], LIST_D,
                r'$d/W$', '(b)')
    ax.set_ylabel(r'$V^{\rm dc}(x=0,z)/(V_1-V_0)$', fontsize=FONT, labelpad=3)
    save(fig, stem + 'b')
    fig, ax = plt.subplots(figsize=(3.9, 3.2))
    plot_curves(ax, [(tc[:, 2 * j], tc[:, 2 * j + 1]) for j in range(len(LIST_H))], LIST_H,
                r'$h/W$', '(c)')
    ax.set_ylabel(r'$V^{\rm dc}(x=0,z)/(V_1-V_0)$', fontsize=FONT, labelpad=3)
    save(fig, stem + 'c')


def save(fig, name):
    for ext in ('png', 'pdf'):
        fig.savefig(OUT / (name + '.' + ext), bbox_inches='tight', pad_inches=0.02, dpi=300)
    plt.close(fig)
    print('saved', OUT / (name + '.png'))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--recompute', action='store_true',
                    help='recompute the tables with simulations/vertical_gating/dy.cpp')
    ap.add_argument('--out-data-dir', default=None,
                    help='where to write recomputed tables (default figures/output/'
                         'recomputed_data; pass "data" to overwrite data/)')
    a = ap.parse_args()
    src = DATA
    if a.recompute:
        od = Path(a.out_data_dir) if a.out_data_dir else OUT / 'recomputed_data'
        if not od.is_absolute():
            od = Path.cwd() / od
        src = recompute(od)
    make_figure(np.loadtxt(src / 'Fig7b.txt'), np.loadtxt(src / 'Fig7c.txt'))


if __name__ == '__main__':
    main()
