#!/usr/bin/env python3
"""
Fig. 6 (b, c): DC potential of a biased waveguide flanked by two side gates.

Panel (a) of the paper is a schematic.  Geometry (all lengths in units of the
central-wire width W): three PEC rectangular wires of equal height h on a
dielectric (eps = 9, sapphire at DC); the central wire (width W, potential V0)
is centred at x = 0, the two side gates (width W', potential V1) are separated
from it by a gap d.  z = 0 is the dielectric surface, so b = z - h is the
distance above the wire top.

Panels
------
(b) V_DC(x=0, z) / (V1 - V0) versus z/W (plotted from b/W = (z-h)/W) for
    d/W = 0.2, 1, 2, 3 at W'/W = 0.5, h/W = 0.6 (geometry of Fig. 3).
(c) Map of V_DC(x, z)/(V1 - V0) for d/W = 0.2 (same W', h), discrete colour
    levels, diverging RdBu colour map.

Data (tab-separated, '#' header)
--------------------------------
data/Fig6b.txt : 1  b/W ;  2-5  V_DC/(V1-V0) for d/W = 0.2, 1, 2, 3
data/Fig6c.txt : 1  x/W ;  2  b/W ;  3  V_DC/(V1-V0)    (200 x 200 points,
                 x outer loop, z inner loop; x in [-2, 2], z/W in [1.001 h, h + 2.5])

Equations / method
------------------
The boundary-element method (simulations/dc_potential/e.h) solves for the
induced surface charge on the PEC walls and interface (image-charge factor
(eps-1)/(eps+1) at the dielectric), N = 400 points (as in Fig. 3), and evaluates
V(x,z) = V_ext + integral of charge/(2 pi eps0) log-kernel (2D electrostatics).
The solver returns potential in internal voltage units; it is normalised by
    Delta V = phi(x_side, 1.001 h) - phi(0, 1.001 h),   x_side = 1/2 + d + W'/2
(potential just above the side gate minus just above the central wire), so
V_DC/(V1 - V0) = phi / Delta V.  The electron potential energy is U = -e V_DC.

Usage
-----
python Fig6_dc_potential_lateral_gating.py                  # plot data/Fig6*.txt
python Fig6_dc_potential_lateral_gating.py --recompute      # recompute, write to
                                   figures/output/recomputed_data and plot those
python Fig6_dc_potential_lateral_gating.py --recompute --out-data-dir data
                                   # (overwrites the tables in data/)
"""
import argparse
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.tri as mtri
from matplotlib.colors import Normalize

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
OUT = ROOT / 'figures' / 'output'
SRC = ROOT / 'simulations' / 'dc_potential' / 'e.cpp'

# parameters (units of W)
WP, D0, H, N, EPS = 0.5, 0.2, 0.6, 400, 9
LIST_D = [0.2, 1, 2, 3]
Z1, NZ = H + 2.5, 200         # so that (z-h)/W runs up to 2.5
X0C, X1C = -2.0, 2.0       # x range of panel (c): round(2*xleft) .. round(2*xright)

FONT = 12
TICK = dict(labelsize=FONT, length=2, width=1, direction='in', which='both', pad=2.5)
CMAP_LINES = plt.get_cmap('hot')


# ----------------------------------------------------------------------------
# recomputation with the C++ solver
# ----------------------------------------------------------------------------
def compile_solver(workdir):
    """Compile simulations/dc_potential/e.cpp into <workdir>/e.out."""
    exe = Path(workdir) / 'e.out'
    subprocess.run(['g++', '-O2', '-w', '-o', str(exe), str(SRC)], check=True,
                   cwd=SRC.parent)
    return exe


def run_e(exe, wp, d, h, n, eps, x0, x1, nx, z0, z1, nz):
    """Run e.out; return array with columns (x,) (z,) V depending on nx, nz."""
    cmd = [str(exe)] + [str(v) for v in (wp, d, h, n, eps, x0, x1, nx, z0, z1, nz)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    rows = []
    for line in res.stdout.splitlines():
        try:
            rows.append([float(v) for v in line.split()])
        except ValueError:
            continue          # skip any non-numeric diagnostics
    return np.array(rows)


def delta_v(exe, wp, d, h, n, eps):
    """Normalisation phi(side gate) - phi(central wire), probed at z = 1.001 h."""
    zp = 1.001 * h
    phi_c = run_e(exe, wp, d, h, n, eps, 0.0, 0.0, 1, zp, zp, 2)[0, -1]
    phi_s = run_e(exe, wp, d, h, n, eps, 0.5 + d + 0.5 * wp, 0.5 + d + 0.5 * wp, 1,
                  zp, zp, 2)[0, -1]
    dv = phi_s - phi_c
    if abs(dv) < 1e-12:
        raise ValueError('bad normalisation Delta V = %g' % dv)
    return dv


def recompute(out_dir):
    """Recompute Fig6b.txt and Fig6c.txt with e.cpp and write them to out_dir."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        exe = compile_solver(tmp)
        z0 = 1.001 * H
        cols, b = [], None
        for d in LIST_D:
            t = run_e(exe, WP, d, H, N, EPS, 0.0, 0.0, 1, z0, Z1, NZ)   # columns z, V
            b = t[:, 0] - H
            cols.append(t[:, 1] / delta_v(exe, WP, d, H, N, EPS))
        hdr6b = '\n'.join(
            ['Column 1: Surface distance b/W = (z-h)/W [dimensionless].'] +
            ['Column %d: Normalized potential V_DC/(V1-V0) for d/W = %g.' % (i + 2, d)
             for i, d in enumerate(LIST_D)] +
            ['Fixed parameters: Wp/W = %g; h/W = %g; x/W = 0; eps = %g; N = %d.'
             % (WP, H, EPS, N),
             'Recomputed with simulations/dc_potential/e.cpp.'])
        np.savetxt(out_dir / 'Fig6b.txt', np.column_stack([b] + cols), fmt='%.16e',
                   delimiter='\t', header=hdr6b)
        t = run_e(exe, WP, D0, H, N, EPS, X0C, X1C, NZ, z0, Z1, NZ)    # x, z, V
        v = t[:, 2] / delta_v(exe, WP, D0, H, N, EPS)
        hdr6c = '\n'.join([
            'Column 1: Lateral coordinate x/W.', 'Column 2: Surface distance b/W = (z-h)/W.',
            'Column 3: Normalized potential V_DC(x,z)/(V1-V0).',
            'Fixed parameters: Wp/W = %g; d/W = %g; h/W = %g; eps = %g; N = %d.'
            % (WP, D0, H, EPS, N), 'Recomputed with simulations/dc_potential/e.cpp.'])
        np.savetxt(out_dir / 'Fig6c.txt', np.column_stack((t[:, 0], t[:, 1] - H, v)),
                   fmt='%.16e', delimiter='\t', header=hdr6c)
    return out_dir


# ----------------------------------------------------------------------------
# plotting
# ----------------------------------------------------------------------------
def color_levels(v):
    """Discrete colour boundaries, refined near zero (as in the paper)."""
    vabs = max(abs(np.nanmin(v)), abs(np.nanmax(v)))
    return np.concatenate([np.linspace(-vabs, -0.1, 5), [-0.05, -0.01, 0, 0.01, 0.05],
                           np.linspace(0.1, vabs, 5)])


def plot_panel_b(ax, tab):
    norm = Normalize(vmin=min(LIST_D), vmax=1.5 * max(LIST_D))
    for j, d in enumerate(LIST_D):
        ax.plot(tab[:, 0], tab[:, j + 1], '-', lw=1.5, color=CMAP_LINES(norm(d)),
                label='%.1f' % d)
    ax.set_xlabel(r'$(z-h)/W$', fontsize=FONT, labelpad=2)
    ax.set_ylabel(r'$V^{\rm dc}(0,z)/(V_1-V_0)$', fontsize=FONT, labelpad=3)
    ax.set_xticks([0., 0.5, 1., 1.5, 2., 2.5])
    ax.tick_params(**TICK)
    ax.legend(loc='lower right', title=r'$d/W$', title_fontsize=FONT - 2, fontsize=FONT - 2,
              frameon=False, handletextpad=0.2, handlelength=1, labelspacing=0.2)
    ax.text(0.05, 0.95, '(b)', transform=ax.transAxes, fontsize=FONT, fontweight='bold',
            va='top')


def plot_panel_c(ax, cax, tab):
    x, b, v = tab[:, 0], tab[:, 1], tab[:, 2]
    cmap = plt.get_cmap('RdBu')
    norm = mpl.colors.BoundaryNorm(color_levels(v), cmap.N)
    tpc = ax.tripcolor(mtri.Triangulation(x, b), v, shading='flat', cmap=cmap, norm=norm)
    cb = plt.colorbar(tpc, cax=cax, format='%.1f')
    cb.ax.tick_params(labelsize=FONT - 2, width=0.5, direction='in', which='both',
                      length=2, pad=2.5)
    cb.ax.set_title(r'$V^{\rm dc}(x,z)/(V_1-V_0)$', fontsize=FONT - 3, pad=6, loc='right')
    ax.set_xlabel(r'$x/W$', fontsize=FONT, labelpad=2)
    ax.set_ylabel(r'$(z-h)/W$', fontsize=FONT, labelpad=3)
    ax.set_xlim(x.min(), x.max())
    ax.set_ylim(b.min(), b.max())
    ax.tick_params(**TICK)
    ax.text(0.04, 0.95, '(c)', transform=ax.transAxes, fontsize=FONT, fontweight='bold',
            va='top')


def make_figure(tab_b, tab_c, stem='Fig6'):
    OUT.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(3.9, 3.2))
    plot_panel_b(fig.add_axes([0.2, 0.17, 0.75, 0.77]), tab_b)
    save(fig, stem + 'b')
    fig = plt.figure(figsize=(4.3, 3.2))
    plot_panel_c(fig.add_axes([0.2, 0.17, 0.62, 0.77]), fig.add_axes([0.86, 0.17, 0.03, 0.62]), tab_c)
    save(fig, stem + 'c')


def save(fig, name):
    for ext in ('png', 'pdf'):
        fig.savefig(OUT / (name + '.' + ext), bbox_inches='tight', pad_inches=0.02, dpi=300)
    plt.close(fig)
    print('saved', OUT / (name + '.png'))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--recompute', action='store_true',
                    help='recompute the tables with simulations/dc_potential/e.cpp')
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
    make_figure(np.loadtxt(src / 'Fig6b.txt'), np.loadtxt(src / 'Fig6c.txt'))


if __name__ == '__main__':
    main()
