#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
@author: leila (fixed-V0 version of calculate_total_EELS_vs_theta.py)

Step 5 for Fig. 4 (beam averaging).

Input  : index files written by EELS_integrated_over_z_*_fixed_V0.out
         EELS_integrated_fixed_V0/index_<prefix>_V0<V0>V_w500nm_mode<j>_..._xe0.00.txt
         (one per fixed V0), and the b(theta) tables they come from (theta_c, b_th).
Steps  :
  1. N_j(theta, b(theta), V0 fixed): Lorentzian fit of every P(omega) file and the
     same mode integral as for Fig. 3d (pi*A*gamma, fit_peaks.find_width_of_peak).
  2. Gaussian average over theta:
        Nbar_j(thetabar, sigma) = int_0^theta_c dtheta f(theta) N_j(theta, b(theta), V0)
        P_coll = 1/2 erfc[(theta_c - thetabar)/(sqrt(2) sigma)]
     Electrons with theta > theta_c hit the waveguide and give no guided photons;
     Nbar is per INCIDENT electron.
  3. Sanity check sigma = 0: N_j at the angle where b = bmin_ref (50 nm) must
     equal Fig. 3d (P_integrated_over_z_over_..._bmin0.10.txt) at that angle.
  4. Tables and plots in beam_averaging/:
     (a) N_j(theta) at fixed V0          (b) Nbar_j vs sigma at thetabar_ref
     (c) P_coll vs sigma                 (d) tilt scan Nbar_j(thetabar) at fixed V0
     (e) design rule: best Nbar_j with P_coll <= P_coll_max, vs sigma

Numerics of the average: N_j is interpolated linearly in log(N) between computed
angles. Between the last computed angle and theta_c, N_j grows like
a - c*log(theta_c - theta) (turning point near the barrier top); this form is
fitted to the last points and integrated analytically. Below the first computed
angle N_j is set to 0; the Gaussian weight there is reported (w_below).
"""
import os
import re
import glob
import numpy as np
import matplotlib.pyplot as plt
from scipy.special import erfc, erfcinv
from fit_peaks import find_width_of_peak

trapz = getattr(np, 'trapezoid', None) or np.trapz   # numpy >= 2.0 renamed trapz

#%%
print('1-Define the parameters')

path_basic = os.getcwd()
path_data_EELS_integrated = os.path.join(path_basic, 'EELS_integrated_wrong_interpolation')            # Fig. 3d reference
path_data_EELS_integrated = os.path.join(path_basic, 'EELS_integrated')            # Fig. 3d reference
path_data_fixed_V0 = os.path.join(path_basic, 'EELS_integrated_fixed_V0')         # fixed-V0 C++ output
path_data_zmin = os.path.join(path_basic, 'potential_data')
path_out = os.path.join(path_basic, 'beam_averaging')
os.makedirs(path_out, exist_ok=True)

w = 500                  # nm
Ee_electron_keV = 100
wp_norm_w = 0.5
d_norm_w = 0.2
h_norm_w = 0.6
xe_norm_w = 0.0
bmin_ref_nm = 50         # b of the central ray that defines the operating point (Fig. 3d)

image_force = True       # True: NEW (with image force); False: no image charge
list_mode = [1]          # add 2 once the C++ has been run with mode 2
V0_select = [0.1, 0.2, 0.3, 0.4]         # e.g. [0.113, 0.246] to keep only these biases (V); None = all found

list_sigma_mrad = [0, 0.025, 0.05, 0.075, 0.1, 0.125, 0.15, 0.175, 0.2]  # panels (b),(c),(e)
list_sigma_mrad = np.linspace(0,0.2,100)
list_sigma_tilt = [0, 0.05, 0.1, 0.2]                                    # panel (d)
P_coll_max = 0.01        # design rule (e)
# exact sigmas (mrad) printed in the Fig. 3(f) report (step 7); not restricted to the grid above
list_sigma_report = [0.005, 0.01, 0.025, 0.05, 0.075, 0.1, 0.15, 0.2]

if image_force:
    prefix_cpp = 'P_integrated_over_z_NEW_fixed_V0'
    name_fig3d = 'P_integrated_over_z_over'
    label_case = ''
else:
    prefix_cpp = 'P_integrated_over_z_no_image_charge_fixed_V0'
    name_fig3d = 'P_integrated_no_image_charge_over_z_over'
    label_case = '_no_image_charge'

label_txt = '_wp%.2f_h%.2f_d%.2f_xe%.1f' % (wp_norm_w, h_norm_w, d_norm_w, xe_norm_w)
label_Ee = '_Ee%ikeV' % (Ee_electron_keV)

# plot settings (same as the other scripts)
tamfig = [3.5, 3]
tamletra = 14
tamnum = tamletra
tamlegend = tamletra
labelpady = 2
labelpadx = 3
pad = 3
dpi = 500
list_colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
               '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']


def style(ax, xlabel, ylabel):
    ax.set_xlabel(xlabel, fontsize=tamletra, labelpad=labelpadx)
    ax.set_ylabel(ylabel, fontsize=tamletra, labelpad=labelpady)
    ax.tick_params(labelsize=tamnum, length=2, width=1, direction="in", which='both', pad=pad)


def save(fig, name):
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(path_out, name + '.' + ext), bbox_inches='tight',
                    pad_inches=0.02, format=ext, dpi=dpi)
    # plt.close(fig)

#%%
# --------------------------------------------------------------------------
# Readers
# --------------------------------------------------------------------------

def read_index(path):
    """Index file of the fixed-V0 C++: header with V0 and the b(theta) source,
    rows V0, theta_mrad, b_nm, file."""
    V0, source = None, None
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith('#'):
                m = re.search(r'fixed V0 = ([0-9.eE+-]+) V', line)
                if m:
                    V0 = float(m.group(1))
                m = re.search(r'source = (\S+)', line)
                if m:
                    source = m.group(1)
                continue
            parts = line.split()
            if len(parts) == 4:
                rows.append((float(parts[1]), float(parts[2]), parts[3]))
    return V0, source, rows


def read_b_theta_header(path):
    """theta_c, b_th and the angle where b = bmin_ref, from the b(theta) table header."""
    txt = ''.join(l for l in open(path) if l.startswith('#'))
    key = 'with image' if image_force else 'no image'
    m = re.search(key + r':\s+b_(?:th|min) = ([0-9.eE+-]+) nm, theta_c = ([0-9.eE+-]+) mrad', txt)
    if m is None:
        raise ValueError(f'Cannot read theta_c from {path}')
    b_th, theta_c = float(m.group(1)), float(m.group(2))
    m = re.search(r'b = ([0-9.eE+-]+) nm at theta = ([0-9.eE+naN+-]+) mrad \(no image: ([0-9.eE+naN+-]+) mrad\)', txt)
    if m is None:
        raise ValueError(f'Cannot read the reference angle from {path}')
    b_ref = float(m.group(1))
    theta_ref = float(m.group(2) if image_force else m.group(3))
    if abs(b_ref - bmin_ref_nm) > 1e-9:
        print(f'[WARNING] {os.path.basename(path)} was made with b_ref = {b_ref} nm, not {bmin_ref_nm} nm')
    return b_th, theta_c, theta_ref


def mode_yield(path_dat, title):
    """Same mode integral as calculate_total_EELS_vs_theta.py: pi*A*gamma of the
    Lorentzian fit of P(omega) (highest peak of the per-mode energy list)."""
    data = np.loadtxt(path_dat, comments='#')
    energy, P = data[:, 0], data[:, 1]
    try:
        res = find_width_of_peak(energy, P, -1, title, 0)
        x_left, x_right, x0_fit, gamma_fit, A_fit, f_lor, fit_success = res['dataset1'][:7]
    except Exception as err:          # fit_peaks may fail on bad spectra
        print(f'[WARNING] Lorentzian fit failed for {os.path.basename(path_dat)}: {err}')
        return np.nan, False
    if not fit_success:
        return np.nan, False
    return np.pi*A_fit*gamma_fit, True

#%%
# --------------------------------------------------------------------------
# Single-trajectory yield along a fixed-V0 curve and its Gaussian average
# --------------------------------------------------------------------------

class YieldCurve:
    def __init__(self, theta, b, N, theta_c):
        ok = np.isfinite(N) & (N > 0)
        if np.count_nonzero(~ok):
            print(f'[WARNING] {np.count_nonzero(~ok)} points with failed fit or N <= 0 dropped')
        order = np.argsort(theta[ok])
        self.theta, self.b, self.N = theta[ok][order], b[ok][order], N[ok][order]
        if self.theta.size < 4:
            raise ValueError('Need at least 4 valid angles along the fixed-V0 curve.')
        self.lnN = np.log(self.N)
        self.theta_c = theta_c
        self.theta_lo, self.theta_last = self.theta[0], self.theta[-1]
        # gap (theta_last, theta_c): N = a - c*log(theta_c - theta), fitted to last points
        k = min(5, self.theta.size)
        t = np.log(theta_c - self.theta[-k:])
        if np.all(np.isfinite(t)):
            A = np.c_[np.ones(k), -t]
            self.a, self.c = np.linalg.lstsq(A, self.N[-k:], rcond=None)[0]
        else:
            self.a, self.c = self.N[-1], 0.0
        if not self.c > 0:            # not growing: hold the last value
            self.a, self.c = self.N[-1], 0.0

    def N_of(self, th):
        """Single-trajectory N at angles th (0 above theta_c, 0 below theta_lo)."""
        th = np.atleast_1d(np.asarray(th, float))
        out = np.zeros_like(th)
        m = (th >= self.theta_lo) & (th <= self.theta_last)
        out[m] = np.exp(np.interp(th[m], self.theta, self.lnN))
        g = (th > self.theta_last) & (th < self.theta_c)
        out[g] = self.a - self.c*np.log(self.theta_c - th[g])
        return out

    def b_of(self, th):
        return np.interp(th, self.theta, self.b, left=np.nan, right=np.nan)

    def average(self, thetabar, sigma, n=4001):
        """Nbar per incident electron, P_coll, Gaussian weight below theta_lo,
        and the fraction of Nbar coming from the extrapolated gap below theta_c."""
        if sigma == 0:
            if thetabar >= self.theta_c:
                return 0.0, 1.0, 0.0, 0.0
            if thetabar < self.theta_lo:
                return np.nan, 0.0, 1.0, 0.0
            return float(self.N_of(thetabar)[0]), 0.0, 0.0, 0.0
        f = lambda th: np.exp(-(th - thetabar)**2/(2*sigma**2))/(np.sqrt(2*np.pi)*sigma)
        lo = max(self.theta_lo, thetabar - 8*sigma)
        hi = min(self.theta_last, thetabar + 8*sigma)
        main = 0.0
        if hi > lo:
            th = np.linspace(lo, hi, n)
            main = trapz(f(th)*self.N_of(th), th)
        gap = 0.0
        D = self.theta_c - self.theta_last
        if D > 0 and self.theta_c > thetabar - 8*sigma:
            # int_0^D dt f(theta_c - t) (a - c log t), f ~ constant over the tiny gap
            gap = f(self.theta_c - D/2)*(self.a*D - self.c*(D*np.log(D) - D))
        P_coll = 0.5*erfc((self.theta_c - thetabar)/(np.sqrt(2)*sigma))
        w_below = 0.5*erfc((thetabar - self.theta_lo)/(np.sqrt(2)*sigma))
        Nbar = main + gap
        return Nbar, P_coll, w_below, (gap/Nbar if Nbar > 0 else 0.0)

#%%
print('2-Find the index files of the fixed-V0 C++ runs')

curves = {}   # (mode, V0) -> dict
for mode in list_mode:
    pattern = os.path.join(path_data_fixed_V0,
                           'index_%s_V0*V_w%inm_mode%i%s_wp%.2f_h%.2f_d%.2f_xe%.2f.txt'
                           % (prefix_cpp, w, mode, label_Ee, wp_norm_w, h_norm_w, d_norm_w, xe_norm_w))
    files = sorted(glob.glob(pattern))
    if not files:
        raise FileNotFoundError(f'No index files match {pattern}. Run the fixed-V0 C++ first.')
    for fidx in files:
        V0, source, rows = read_index(fidx)
        if V0_select is not None and not any(abs(V0 - v) < 1e-3*v for v in V0_select):
            continue
        b_th, theta_c, theta_ref = read_b_theta_header(os.path.join(path_basic, source))
        print(f'mode {mode}, V0 = {V0:.6g} V: {len(rows)} angles, theta_c = {theta_c:.4f} mrad, '
              f'b_th = {b_th:.2f} nm, b = {bmin_ref_nm} nm at theta = {theta_ref:.4f} mrad')

        print('3-Lorentzian fit and mode integral for every (theta, b)')
        title = r'$V_0$ = %.4g V, mode %i' % (V0, mode)
        th = np.array([r[0] for r in rows])
        bb = np.array([r[1] for r in rows])
        NN, ok = [], []
        for (t, b, fn) in rows:
            Nv, s = mode_yield(os.path.join(path_basic, fn), title)
            NN.append(Nv); ok.append(s)
        NN = np.array(NN)
        np.savetxt(os.path.join(path_out, 'N_fixed_V0%.6gV_mode%i_w%inm%s%s%s.txt'
                                % (V0, mode, w, label_Ee, label_txt, label_case)),
                   np.c_[th, bb, NN, np.array(ok, int)], fmt=['%.10f', '%.10f', '%.10e', '%d'],
                   delimiter='\t',
                   header=(f'V0 = {V0:.10g} V, mode {mode}, image_force = {image_force}, '
                           f'theta_c = {theta_c:.10g} mrad, b_th = {b_th:.10g} nm\n'
                           'theta_mrad\tb_nm\tN_mode\tfit_success'))
        curves[(mode, V0)] = dict(curve=YieldCurve(th, bb, NN, theta_c), theta_c=theta_c,
                                  b_th=b_th, theta_ref=theta_ref)

#%%
print('4-Sanity check sigma = 0: fixed-V0 yield at b = %g nm vs Fig. 3d' % bmin_ref_nm)

sanity_rows = []
for mode in list_mode:
    name = (name_fig3d + '_mode%i_w%inm' % (mode, w) + label_Ee + label_txt
            + '_bmin%.2f' % (bmin_ref_nm/w) + '.txt')
    path = os.path.join(path_data_EELS_integrated, name)
    if not os.path.isfile(path):
        print(f'[WARNING] {name} not found: no comparison with Fig. 3d for mode {mode}')
        continue
    d = np.loadtxt(path, delimiter='\t', skiprows=1, ndmin=2)
    th3d, N3d = d[:, 1], d[:, 2]
    order = np.argsort(th3d)
    th3d, N3d = th3d[order], N3d[order]
    for (m, V0), c in curves.items():
        if m != mode:
            continue
        t = c['theta_ref']
        if not (th3d[0] <= t <= th3d[-1]) or not np.isfinite(t):
            print(f'  V0 = {V0:.6g} V: theta_ref = {t} outside the Fig. 3d range')
            continue
        N_fix = c['curve'].average(t, 0)[0]
        N_ref = np.exp(np.interp(t, th3d, np.log(N3d)))
        sanity_rows.append([mode, V0, t, N_fix, N_ref, N_fix/N_ref])
        c['N_fig3d'] = N_ref
        print(f'  mode {mode}, V0 = {V0:.6g} V, theta = {t:.4f} mrad: '
              f'fixed-V0 N = {N_fix:.5g}, Fig. 3d N = {N_ref:.5g}, ratio = {N_fix/N_ref:.4f}')
if sanity_rows:
    np.savetxt(os.path.join(path_out, 'sanity_check_sigma0_vs_fig3d%s%s%s.txt' % (label_Ee, label_txt, label_case)),
               sanity_rows, fmt='%.10g', delimiter='\t',
               header='mode\tV0_V\ttheta_ref_mrad\tN_fixed_V0\tN_fig3d\tratio')

#%%
print('5-Gaussian average over theta')

for mode in list_mode:
    keys = sorted(V0 for (m, V0) in curves if m == mode)

    # ---- (b),(c): Nbar and P_coll vs sigma at the operating point thetabar_ref ----
    table = []
    for V0 in keys:
        c = curves[(mode, V0)]
        for s in list_sigma_mrad:
            Nbar, Pc, wb, gf = c['curve'].average(c['theta_ref'], s)
            table.append([V0, c['theta_ref'], s, Nbar, Pc, wb, gf])
            print(f'  mode {mode}, V0 = {V0:.4g} V, thetabar = {c["theta_ref"]:.4f} mrad, '
                  f'sigma = {s:.3f} mrad: Nbar = {Nbar:.4g}, P_coll = {Pc:.3f}')
    table = np.array(table)
    np.savetxt(os.path.join(path_out, 'Nbar_vs_sigma_mode%i%s%s%s.txt' % (mode, label_Ee, label_txt, label_case)),
               table, fmt='%.10g', delimiter='\t',
               header=('Nbar per incident electron at thetabar where the central ray has b = %g nm\n'
                       'V0_V\tthetabar_mrad\tsigma_mrad\tNbar\tP_coll\tw_below_computed_range\tgap_fraction'
                       % bmin_ref_nm))

    # ---- (d): tilt scan at fixed V0 ----
    tilt = {}
    for V0 in keys:
        c = curves[(mode, V0)]
        cv = c['curve']
        tb = np.linspace(cv.theta_lo, c['theta_c'] + 2*max(list_sigma_tilt), 400)
        cols, hdr = [tb], ['thetabar_mrad']
        for s in list_sigma_tilt:
            res = np.array([cv.average(t, s) for t in tb])
            cols += [res[:, 0], res[:, 1]]
            hdr += ['Nbar_sigma%.3g' % s, 'P_coll_sigma%.3g' % s]
        tilt[V0] = (tb, cols)
        np.savetxt(os.path.join(path_out, 'tilt_scan_V0%.6gV_mode%i%s%s%s.txt' % (V0, mode, label_Ee, label_txt, label_case)),
                   np.column_stack(cols), fmt='%.10g', delimiter='\t',
                   header=f'V0 = {V0:.10g} V, theta_c = {c["theta_c"]:.10g} mrad\n' + '\t'.join(hdr))

    # ---- (e): design rule, best Nbar with P_coll <= P_coll_max ----
    zP = np.sqrt(2)*erfcinv(2*P_coll_max)
    design = []
    for V0 in keys:
        c = curves[(mode, V0)]
        cv = c['curve']
        for s in list_sigma_mrad:
            if s == 0:
                continue                      # Nbar diverges (log) as thetabar -> theta_c
            t_max = c['theta_c'] - zP*s
            if t_max <= cv.theta_lo:
                design.append([V0, s, np.nan, np.nan, np.nan, np.nan]); continue
            tb = np.linspace(cv.theta_lo, t_max, 300)
            Nb = np.array([cv.average(t, s)[0] for t in tb])
            i = int(np.nanargmax(Nb))
            design.append([V0, s, tb[i], float(cv.b_of(tb[i])), Nb[i], cv.average(tb[i], s)[1]])
    design = np.array(design)
    np.savetxt(os.path.join(path_out, 'design_rule_Pcoll%.3g_mode%i%s%s%s.txt' % (P_coll_max, mode, label_Ee, label_txt, label_case)),
               design, fmt='%.10g', delimiter='\t',
               header=(f'best Nbar at fixed V0 with P_coll <= {P_coll_max}\n'
                       'V0_V\tsigma_mrad\tthetabar_best_mrad\tb_central_ray_nm\tNbar_best\tP_coll'))

    #%%
    print('7-Fig. 3(f) report: design rule at exact sigmas, mode %i' % mode)
    # Same rule as (e): best Nbar over thetabar <= theta_c - zP*sigma (P_coll <= P_coll_max).
    # Also checks the statement in Sec. III E that the optimum sits at the collision
    # limit, and reports the numerical-accuracy and validity indicators.
    mc2_eV = 510998.95
    gam = 1 + Ee_electron_keV*1e3/mc2_eV
    E0_eV = mc2_eV*gam*(1 - 1/gam**2)/2                 # gamma m v^2 / 2
    lam_e_nm = 1.23984198e-6/np.sqrt(Ee_electron_keV*1e3*(Ee_electron_keV*1e3 + 2*mc2_eV))*1e9
    report = []
    hdr = (f'{"V0(V)":>6} {"sigma":>6} {"theta_c":>8} {"tb_lim":>8} {"tb_best":>8} '
           f'{"at_lim":>6} {"b_cent":>7} {"Nbar":>7} {"P_coll":>7} {"w_below":>8} '
           f'{"gap_frac":>8} {"w0(nm)":>7} {"dEperp":>7}')
    print('  tb_lim = theta_c - %.3f*sigma; at_lim = optimum at the collision limit;'
          ' b_cent = turning point of the central ray (nm)' % zP)
    print('  w_below = Gaussian weight below the first computed angle (N set to 0 there);'
          ' gap_frac = part of Nbar from the log extrapolation near theta_c')
    print('  w0 = lambda_e/(2 pi sigma) (1/e^2 waist); dEperp = 2 E0 thetabar sigma (meV)')
    print('  ' + hdr)
    for V0 in keys:
        c = curves[(mode, V0)]
        cv = c['curve']
        for s in list_sigma_report:
            t_lim = c['theta_c'] - zP*s
            if t_lim <= cv.theta_lo:
                print(f'  {V0:>6.3g} {s:>6.3f}   collision limit below the computed angles: no value')
                continue
            tb = np.linspace(cv.theta_lo, t_lim, 600)
            Nb = np.array([cv.average(t, s)[0] for t in tb])
            i = int(np.nanargmax(Nb))
            Nbar, Pc, wb, gf = cv.average(tb[i], s)
            at_lim = i >= len(tb) - 2
            b_c = float(cv.b_of(tb[i]))
            w0 = lam_e_nm/(2*np.pi*s*1e-3)
            dE = 2*E0_eV*tb[i]*1e-3*s*1e-3*1e3
            report.append([V0, s, c['theta_c'], t_lim, tb[i], int(at_lim), b_c, Nbar, Pc, wb, gf, w0, dE])
            print(f'  {V0:>6.3g} {s:>6.3f} {c["theta_c"]:>8.4f} {t_lim:>8.4f} {tb[i]:>8.4f} '
                  f'{str(at_lim):>6} {b_c:>7.1f} {Nbar:>7.3f} {Pc:>7.4f} {wb:>8.1e} '
                  f'{gf:>8.3f} {w0:>7.1f} {dE:>7.2f}')
    report = np.array(report)
    np.savetxt(os.path.join(path_out, 'fig3f_report_mode%i%s%s%s.txt' % (mode, label_Ee, label_txt, label_case)),
               report, fmt='%.6g', delimiter='\t',
               header=('Fig. 3(f) design rule at exact sigmas, P_coll <= %g\n'
                       'V0_V\tsigma_mrad\ttheta_c\tthetabar_limit\tthetabar_best\tat_limit\t'
                       'b_central_nm\tNbar\tP_coll\tw_below\tgap_fraction\tw0_nm\tdEperp_meV' % P_coll_max))

    # Summary lines for the manuscript and the reply (range over the biases at each sigma)
    print('\n  Summary (range over V0 = %s V):' % ', '.join('%.3g' % v for v in keys))
    for s in list_sigma_report:
        sel = np.isclose(report[:, 1], s) if report.size else []
        if not np.any(sel):
            continue
        Nv, Vv = report[sel, 7], report[sel, 0]
        print(f'    sigma = {s:.3f} mrad: Nbar = {Nv.min():.2f} ({Vv[np.argmin(Nv)]:.3g} V)'
              f' to {Nv.max():.2f} ({Vv[np.argmax(Nv)]:.3g} V)')
    if report.size and np.any(report[:, 5] == 0):
        print('  [NOTE] Some optima are NOT at the collision limit; Sec. III E says that'
              ' Nbar increases with thetabar up to the limit. Check those rows.')
    if report.size and np.any(report[:, 10] > 0.2):
        print('  [NOTE] Some Nbar values take more than 20% from the log extrapolation'
              ' near theta_c (gap_frac); they depend on that extrapolation.')
    if report.size and np.any(report[:, 9] > 1e-3):
        print('  [NOTE] Some rows have Gaussian weight below the first computed angle'
              ' (w_below > 1e-3); Nbar is underestimated there.')
    print('  Validity: the ray picture needs w0 << b (about 50 nm), and dEperp much larger'
          ' than the quantum width of the threshold (about 0.5 meV).')

    #%%
    print('6-Plots for mode %i' % mode)
    tag = '_mode%i%s%s%s' % (mode, label_Ee, label_txt, label_case)

    # (a) single-trajectory N(theta) at fixed V0
    fig, ax = plt.subplots(figsize=tamfig)
    for k, V0 in enumerate(keys):
        c = curves[(mode, V0)]; cv = c['curve']; col = list_colors[k % 10]
        ax.plot(cv.theta, cv.N, '.-', ms=2, lw=1, color=col, label=r'$V_0$ = %.3g V' % V0)
        ax.axvline(c['theta_c'], color=col, ls=':', lw=1)
        if np.isfinite(c['theta_ref']) and cv.theta_lo <= c['theta_ref'] < c['theta_c']:
            ax.plot(c['theta_ref'], cv.average(c['theta_ref'], 0)[0], 'o', color=col, ms=4)
        if 'N_fig3d' in c:
            ax.plot(c['theta_ref'], c['N_fig3d'], 'x', color='black', ms=6)
    ax.plot([], [], 'x', color='black', label='Fig. 3d')
    ax.set_yscale('log')
    style(ax, r'Incident angle $\theta$ (mrad)', 'Number of photons')
    ax.legend(loc='best', fontsize=tamlegend, frameon=0, handletextpad=0.2, handlelength=1)
    save(fig, 'N_vs_theta_fixed_V0' + tag)

    # (b) Nbar vs sigma
    fig, ax = plt.subplots(figsize=tamfig)
    for k, V0 in enumerate(keys):
        sel = table[:, 0] == V0
        ax.plot(table[sel, 2], table[sel, 3], '.-', color=list_colors[k % 10],
                label=r'$\bar\theta$ = %.2f mrad' % table[sel, 1][0])
    style(ax, r'Angular spread $\sigma_\theta$ (mrad)', r'$\overline{N}_%i$' % mode)
    ax.legend(loc='best', fontsize=tamlegend, frameon=0, handletextpad=0.2, handlelength=1)
    save(fig, 'Nbar_vs_sigma' + tag)

    # (c) P_coll vs sigma
    fig, ax = plt.subplots(figsize=tamfig)
    for k, V0 in enumerate(keys):
        sel = table[:, 0] == V0
        ax.plot(table[sel, 2], table[sel, 4], '.-', color=list_colors[k % 10],
                label=r'$\bar\theta$ = %.2f mrad' % table[sel, 1][0])
    style(ax, r'Angular spread $\sigma_\theta$ (mrad)', r'$P_{\rm coll}$')
    ax.set_ylim(0, 0.55)
    ax.legend(loc='best', fontsize=tamlegend, frameon=0, handletextpad=0.2, handlelength=1)
    save(fig, 'Pcoll_vs_sigma' + tag)

    # (d) tilt scan, one figure per V0
    for V0 in keys:
        tb, cols = tilt[V0]
        fig, ax = plt.subplots(figsize=tamfig)
        for k, s in enumerate(list_sigma_tilt):
            ax.plot(tb, cols[1 + 2*k], '-', lw=1.5, color=list_colors[k % 10],
                    label=r'$\sigma_\theta$ = %.3g mrad' % s)
        ax.axvline(curves[(mode, V0)]['theta_c'], color='gray', ls=':', lw=1)
        ax.set_title(r'$V_1 - V_0$ = %.3g V' % V0, fontsize=tamletra)
        style(ax, r'Mean incidence angle $\bar\theta$ (mrad)', r'$\overline{N}_%i$' % mode)
        ax.legend(loc='best', fontsize=tamlegend, frameon=0, handletextpad=0.2, handlelength=1)
        save(fig, 'tilt_scan_V0%.6gV' % V0 + tag)

    # (e) design rule
    if design.size:
        fig, ax = plt.subplots(figsize=tamfig)
        for k, V0 in enumerate(keys):
            sel = design[:, 0] == V0
            ax.plot(design[sel, 1], design[sel, 4], '-', color=list_colors[k % 10],
                    label=r'$V_1 - V_0$ = %.3g V' % V0)
        style(ax, r'Angular spread $\sigma_\theta$ (mrad)',
              r'$\overline{N}_%i$ ($P_{\rm coll}\leq$%g%%)' % (mode, 100*P_coll_max))
        
        ax.set_xticks([0,0.05,0.1,0.15,0.2])
        # ax.set_xticklabels(["0","","0.1","","0.2"])
        ax.set_yticks([1,2,3,4,5,6,7])
        ax.set_yticklabels(["","2","","4","","6",""])
        ax.legend(loc='best', fontsize=tamlegend, frameon=0, handletextpad=0.2, handlelength=1)
        save(fig, 'design_rule' + tag)

        # Manuscript Fig. 3(f): export exactly the curves plotted above.
        sigma_export = design[design[:, 0] == keys[0], 1]
        fig3f_columns = [sigma_export]
        fig3f_header = [
            "Fig. 3(f): Maximum Gaussian-averaged photon yield at fixed voltage.",
            "Column 1: Angular spread sigma_theta [mrad].",
            "Yield is the mean number of photons per incident electron [dimensionless].",
            "Mean incidence angle is optimized subject to P_coll <= %g."
            % P_coll_max,
            "Mode = %i; electron kinetic energy = %g keV; W = %g nm; image force = %s."
            % (mode, Ee_electron_keV, w, image_force),
            "Geometry ratios: wp/W = %g; h/W = %g; d/W = %g; x_e/W = %g."
            % (wp_norm_w, h_norm_w, d_norm_w, xe_norm_w),
            "Values match the plotted data; no interpolation is applied.",
            "NaN marks an angular spread with no feasible operating point.",
        ]
        fig3f_labels = ["sigma_theta[mrad]"]
        for column, V0 in enumerate(keys, start=2):
            selected = design[design[:, 0] == V0]
            if not np.array_equal(selected[:, 1], sigma_export):
                raise ValueError("Fig. 3(f) curves must share the angular-spread grid.")
            fig3f_columns.append(selected[:, 4])
            fig3f_header.append(
                "Column %i: Maximum averaged photon yield Nbar_%i "
                "[dimensionless, photons per incident electron] for V1-V0 = %g V."
                % (column, mode, V0)
            )
            fig3f_labels.append("Nbar_mode%i_voltage%gV[dimensionless]" % (mode, V0))
        fig3f_file = os.path.join(path_out, "Fig3f_Nbar_vs_sigma" + tag + ".txt")
        np.savetxt(
            fig3f_file, np.column_stack(fig3f_columns),
            fmt="%.16e", delimiter="\t",
            header="\n".join(fig3f_header + ["\t".join(fig3f_labels)]),
        )
        print("Saved Fig. 3(f) data to:", fig3f_file)


print('Done. Tables and figures in', path_out)
