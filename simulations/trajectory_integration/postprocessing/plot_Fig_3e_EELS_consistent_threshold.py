#!/usr/bin/env python3
"""Compare modal yields using one identical row-by-row threshold selection.

Run from the project folder containing potential_data/ and EELS_integrated/:
    python plot_EELS_consistent_threshold.py

No spectral or trajectory integration is performed here. Original N_j values
are plotted without interpolation. The optional V0_theta solutions files are
used ONLY to report which starting row the older after_jga script selected.

Added: an energy-dependence report (printed and saved to
EELS_integrated/EELS_energy_dependence_summary.txt) giving, for each energy,
  * the threshold angle and bias,
  * the bias V0 required at common reference angles (fixed b = BMIN_NM), its
    ratio to the reference energy, and the kinematic gamma*m*v^2 prediction,
  * N1, N2, N1/(N1+N2) and N2/N1 at those angles,
  * angle-integrated N1, N2 over the common valid window and peak yields,
  * a one-sentence summary for each energy,
  * a kinematic (gamma*beta^2) extrapolation of the bias to lower energies.
Values at a reference angle are linearly interpolated ONLY between two
adjacent rows that both pass the mask; otherwise they are reported as nan.
The plots themselves are unchanged and still use the raw rows.
"""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline


ENERGIES_KEV = [80, 90, 100]
MODES = [1, 2]
W_NM = 500
H_OVER_W = 0.6
WP_OVER_W = 0.5
D_OVER_W = 0.2
XE_OVER_W = 0.0
BMIN_NM = 50.0
THETA_MAX_MRAD = 2.0
ME_C2_EV = 510998.95069
E2_EV_NM = 1.43996
COLORS = ['#1f77b4', '#ff7f0e', '#2ca02c']

# Energy-dependence report settings.
REFERENCE_ENERGY_KEV = 100          # ratios are taken relative to this energy
REPORT_THETAS_MRAD = None           # e.g. [0.8, 1.0, 1.5, 2.0]; None -> automatic
SUMMARY_THETA_MRAD = None             # angle for the summary sentence; None -> automatic
EXTRAPOLATION_ENERGIES_KEV = [10, 20, 30, 60]   # kinematic bias estimate only

# Plot style from plot_total_EELS_vs_theta_after_jga / different_v.
tamfig2 = [3.5, 3]
tamletra = 14
tamnum = tamletra
tamlegend = tamletra
labelpady = 2
labelpadx = 3
pad = 3
dpi = 500
lw = 1.5
marker_size = 0.5


def load_table(path, minimum_columns):
    table = np.loadtxt(path, skiprows=1, ndmin=2)
    if table.shape[1] < minimum_columns:
        raise ValueError(f'Expected at least {minimum_columns} columns: {path}')
    if not np.all(np.isfinite(table[:, :minimum_columns])):
        raise ValueError(f'Nonfinite input values: {path}')
    return table


# ---------------------------------------------------------------------------
# Helpers for the energy-dependence report
# ---------------------------------------------------------------------------
def gamma_of(ee_kev):
    return 1 + ee_kev * 1000 / ME_C2_EV


def gamma_beta2(ee_kev):
    """gamma*beta^2, proportional to gamma*m*v^2 = p*v (transverse-energy scale)."""
    g = gamma_of(ee_kev)
    return g * (1 - 1 / g**2)


def beta2(ee_kev):
    """beta^2, proportional to the nonrelativistic m*v^2 scale."""
    g = gamma_of(ee_kev)
    return 1 - 1 / g**2


def trapezoid(y, x):
    integrate = getattr(np, 'trapezoid', None) or np.trapz
    return float(integrate(y, x))


def interp_valid(theta, values, valid, t):
    """Linear interpolation at angle t using only two ADJACENT valid rows.

    Returns nan if t is outside the sampled range or if either bracketing row
    fails the mask, so rejected gaps are never bridged.
    """
    i = int(np.searchsorted(theta, t))
    if i < len(theta) and np.isclose(theta[i], t, rtol=0, atol=1e-12):
        return float(values[i]) if valid[i] else np.nan
    if i == 0 or i == len(theta):
        return np.nan
    if not (valid[i - 1] and valid[i]):
        return np.nan
    w = (t - theta[i - 1]) / (theta[i] - theta[i - 1])
    return float(values[i - 1] + w * (values[i] - values[i - 1]))


def fmt(x, digits=4):
    return 'nan' if not np.isfinite(x) else f'{x:.{digits}g}'


def report_energy_dependence(results, integrated_dir):
    energies = [e for e in ENERGIES_KEV if e in results]
    ref = REFERENCE_ENERGY_KEV if REFERENCE_ENERGY_KEV in energies else max(energies)
    bar = '=' * 78
    print(f'\n{bar}\nENERGY-DEPENDENCE REPORT (b = {BMIN_NM:g} nm, '
          f'reference energy {ref} keV)\n{bar}')

    def at(e, m, key, t):
        r = results[e][m]
        return interp_valid(r['theta'], r[key], r['valid'], t)

    # Common angle window where every energy AND every mode has valid rows.
    starts, ends = [], []
    for e in energies:
        for m in MODES:
            r = results[e][m]
            t_ok = r['theta'][r['valid']]
            starts.append(t_ok.min())
            ends.append(t_ok.max())
    lo, hi = max(starts), min(ends)
    if not lo < hi:
        print('No common valid angle window across energies and modes; '
              'nothing to compare.')
        return
    print(f'Common valid window (all energies, all modes): '
          f'{lo:.6g} to {hi:.6g} mrad')

    if REPORT_THETAS_MRAD:
        thetas = [t for t in REPORT_THETAS_MRAD if lo <= t <= hi]
        skipped = [t for t in REPORT_THETAS_MRAD if not lo <= t <= hi]
        if skipped:
            print(f'  (skipped angles outside the common window: {skipped})')
    else:
        thetas = sorted({lo, hi, *[t for t in (0.5, 1.0, 1.5, 2.0) if lo < t < hi]})
    summary_theta = SUMMARY_THETA_MRAD
    if summary_theta is None or not lo <= summary_theta <= hi:
        summary_theta = 1.0 if lo <= 1.0 <= hi else 0.5 * (lo + hi)

    # --- A. Threshold (first accepted row) for each energy -----------------
    print('\nA. Threshold of the scheme (first accepted mode-1 row)')
    print(f'{"E(keV)":>6} {"theta_th(mrad)":>15} {"V0_th(V)":>10} '
          f'{"N1":>9} {"N2":>9} {"bmin-b_th(nm)":>14}')
    for e in energies:
        r = results[e][1]
        i = int(np.flatnonzero(r['valid'])[0])
        t = r['theta'][i]
        print(f'{e:>6} {t:>15.5g} {r["bias"][i]:>10.5g} '
              f'{r["photons"][i]:>9.4g} {fmt(at(e, 2, "photons", t)):>9} '
              f'{BMIN_NM - r["b_th"][i]:>14.4g}')

    # --- B. Bias and modal yields at common reference angles ---------------
    print('\nB. Required bias and modal yields at common angles')
    print('   V0 ratio is compared with the kinematic scalings '
          'gamma*beta^2 (= gamma m v^2) and beta^2 (= m v^2).')
    header = (f'{"E(keV)":>6} {"theta":>7} {"V0(V)":>10} {"V0/V0ref":>9} '
              f'{"gb2 ratio":>9} {"b2 ratio":>9} {"N1":>9} {"N2":>9} '
              f'{"N1/(N1+N2)":>11} {"N2/N1":>8}')
    rows = []
    for t in thetas:
        print(header)
        v_ref = at(ref, 1, 'bias', t)
        for e in energies:
            v1 = at(e, 1, 'bias', t)
            v2 = at(e, 2, 'bias', t)
            if np.isfinite(v1) and np.isfinite(v2) and abs(v1 - v2) > 1e-3 * abs(v1):
                print(f'   WARNING: mode-1 and mode-2 tables give different V0 '
                      f'at {e} keV, theta={t:.4g}: {v1:.6g} vs {v2:.6g} V')
            n1 = at(e, 1, 'photons', t)
            n2 = at(e, 2, 'photons', t)
            v_ratio = v1 / v_ref
            gb2 = gamma_beta2(e) / gamma_beta2(ref)
            b2 = beta2(e) / beta2(ref)
            frac1 = n1 / (n1 + n2)
            r21 = n2 / n1
            rows.append([e, t, v1, v_ratio, gb2, b2, n1, n2, frac1, r21])
            print(f'{e:>6} {t:>7.4g} {fmt(v1, 5):>10} {fmt(v_ratio):>9} '
                  f'{gb2:>9.4f} {b2:>9.4f} {fmt(n1):>9} {fmt(n2):>9} '
                  f'{fmt(frac1):>11} {fmt(r21):>8}')
        print()

    # --- C. Angle-integrated yields and peaks -------------------------------
    print(f'C. Yields integrated over the common window '
          f'[{lo:.4g}, {hi:.4g}] mrad, and peak yields up to '
          f'{THETA_MAX_MRAD:g} mrad')
    print(f'{"E(keV)":>6} {"intN1":>10} {"intN2":>10} {"N1 frac":>8} '
          f'{"N1 peak":>9} {"@theta":>7} {"N2 peak":>9} {"@theta":>7}')
    for e in energies:
        out = []
        for m in MODES:
            r = results[e][m]
            sel = r['valid'] & (r['theta'] >= lo) & (r['theta'] <= hi)
            idx = np.flatnonzero(sel)
            if idx.size >= 2 and np.all(np.diff(idx) == 1):
                integral = trapezoid(r['photons'][sel], r['theta'][sel])
            else:
                integral = np.nan   # gap inside window: not integrated
            ok = np.flatnonzero(r['valid'])
            k = ok[int(np.argmax(r['photons'][ok]))]
            out.append((integral, r['photons'][k], r['theta'][k]))
        (i1, p1, t1), (i2, p2, t2) = out
        print(f'{e:>6} {fmt(i1):>10} {fmt(i2):>10} {fmt(i1 / (i1 + i2)):>8} '
              f'{p1:>9.4g} {t1:>7.4g} {p2:>9.4g} {t2:>7.4g}')
    print('   (int N_j has units of photons x mrad; nan = rejected gap in window)')

    # --- D. Summary sentences -----------------------------------------------
    print(f'\nD. Summary at theta = {summary_theta:.3g} mrad')
    v_ref = at(ref, 1, 'bias', summary_theta)
    n1_ref = at(ref, 1, 'photons', summary_theta)
    n2_ref = at(ref, 2, 'photons', summary_theta)
    for e in energies:
        if e == ref:
            continue
        v = at(e, 1, 'bias', summary_theta)
        n1 = at(e, 1, 'photons', summary_theta)
        n2 = at(e, 2, 'photons', summary_theta)
        print(f'  Lowering the energy from {ref} keV to {e} keV changes the '
              f'required bias from {fmt(v_ref, 3)} V to {fmt(v, 3)} V '
              f'(ratio {fmt(v / v_ref, 3)}; gamma*v^2 scaling predicts '
              f'{gamma_beta2(e) / gamma_beta2(ref):.3f}) for b = {BMIN_NM:g} nm '
              f'and theta = {summary_theta:.3g} mrad, while the mode-1 and mode-2 '
              f'yields change from {fmt(n1_ref, 3)} and {fmt(n2_ref, 3)} to '
              f'{fmt(n1, 3)} and {fmt(n2, 3)} photons per electron; the mode-1 '
              f'fraction N1/(N1+N2) goes from {fmt(n1_ref / (n1_ref + n2_ref), 3)} '
              f'to {fmt(n1 / (n1 + n2), 3)}.')

    # --- E. Kinematic extrapolation of the bias -----------------------------
    print(f'\nE. Kinematic estimate of the bias at lower energies '
          f'(theta = {summary_theta:.3g} mrad, b = {BMIN_NM:g} nm)')
    print('   V0(E) ~ V0(ref) * gamma*beta^2(E) / gamma*beta^2(ref). '
          'Bias only; NOT a yield calculation.')
    computed = {e: at(e, 1, 'bias', summary_theta) for e in energies}
    for e in energies:
        est = v_ref * gamma_beta2(e) / gamma_beta2(ref)
        print(f'   {e:>4} keV: computed {fmt(computed[e], 4)} V, '
              f'scaling estimate {fmt(est, 4)} V')
    for e in EXTRAPOLATION_ENERGIES_KEV:
        est = v_ref * gamma_beta2(e) / gamma_beta2(ref)
        print(f'   {e:>4} keV: scaling estimate {fmt(est, 4)} V')

    # --- Save table B -------------------------------------------------------
    out_path = integrated_dir / 'EELS_energy_dependence_summary.txt'
    np.savetxt(out_path, np.array(rows, dtype=float), fmt='%.8g',
               header=('E_keV theta_mrad V0_V V0_over_V0ref gammabeta2_ratio '
                       f'beta2_ratio N1 N2 N1_fraction N2_over_N1  '
                       f'(b={BMIN_NM:g} nm, ref={ref} keV)'))
    print(f'\nSaved table B to {out_path}')
    print(bar)


def export_fig3e(curves, integrated_dir):
    """Export the exact mode-1 overlay samples without bridging threshold gaps."""
    energies = [ee for ee in ENERGIES_KEV if ee in curves]
    theta_union = np.unique(np.concatenate([curves[ee][0] for ee in energies]))
    table = np.full((len(theta_union), len(energies)+1), np.nan)
    table[:, 0] = theta_union
    header = [
        "Fig. 3(e): Mode-1 photon yield versus incidence angle for different electron energies.",
        "Column 1: Incidence angle theta [mrad].",
        "Yield N1 is the number of photons per electron [dimensionless].",
        "W = %g nm; h/W = %g; Wp/W = %g; d/W = %g; x_e/W = %g; b = %g nm."
        % (W_NM, H_OVER_W, WP_OVER_W, D_OVER_W, XE_OVER_W, BMIN_NM),
        "Threshold mask: finite resolved barrier, b > b_th, 0 <= theta <= %g mrad."
        % THETA_MAX_MRAD,
        "Exact overlay slices are exported, including the original upper-end slicing.",
        "Rows use the sorted union of sampled angles; no interpolation is applied.",
        "NaN marks a rejected threshold point or an angle not sampled for that electron energy.",
    ]
    labels = ["theta[mrad]"]
    for column, ee in enumerate(energies, start=1):
        theta, photons = curves[ee]
        table[np.searchsorted(theta_union, theta), column] = photons
        header.append(
            "Column %i: Mode-1 photon yield N1 for %g keV electrons [dimensionless, photons per electron]."
            % (column+1, ee)
        )
        labels.append("N1_%gkeV[dimensionless]" % ee)
    output = integrated_dir / ("Fig3e_N1_vs_theta_W%gnm_b%gnm.txt" % (W_NM, BMIN_NM))
    np.savetxt(output, table, fmt="%.16e", delimiter="\t",
               header="\n".join(header + ["\t".join(labels)]))
    print("Saved Fig. 3(e) data to:", output)


def main():
    root = Path.cwd()
    potential_dir = root / 'potential_data'
    integrated_dir = root / 'EELS_integrated'
    suffix = (f'_wp{WP_OVER_W:.2f}_h{H_OVER_W:.2f}'
              f'_d{D_OVER_W:.2f}_xe{XE_OVER_W:.1f}')
    potential_name = (f'potential_wp{WP_OVER_W:.1f}_d{D_OVER_W:.1f}'
                      f'_h{H_OVER_W:.1f}_N400_xe{XE_OVER_W:.1f}.txt')
    potential = load_table(potential_dir / potential_name, 2)
    potential = potential[np.argsort(potential[:, 0])]
    if np.any(np.diff(potential[:, 0]) <= 0):
        raise ValueError('Potential coordinates must be distinct.')
    vnorm = CubicSpline(potential[:, 0], potential[:, 1], extrapolate=False)
    z_grid = np.linspace(max(potential[0, 0], H_OVER_W),
                         potential[-1, 0], 20000)[1:]
    b_grid_nm = (z_grid - H_OVER_W) * W_NM
    if len(z_grid) < 2 or np.any(b_grid_nm <= 0):
        raise ValueError('Potential table must extend above the waveguide.')
    v_grid = vnorm(z_grid)

    def barrier_top(bias, gamma):
        energy = -bias * v_grid - E2_EV_NM / (4 * gamma * b_grid_nm)
        index = int(np.argmax(energy))
        # A maximum at either endpoint is unresolved, not a valid threshold.
        if index == 0 or index == len(energy) - 1:
            return np.inf
        return b_grid_nm[index]

    figures_and_axes = [plt.subplots(figsize=tamfig2)
                        for _ in range(len(ENERGIES_KEV) + 1)]
    flat_axes = [axis for _, axis in figures_and_axes]
    overlay = flat_axes[-1]
    mode1_supports = []
    fig3e_curves = {}
    results = {}          # results[energy][mode] -> masked raw rows
    print('All figures use the SAME mask on each integrated-data row:')
    print('  finite resolved barrier, bmin > b_th, 0 <= theta <= 2 mrad')
    print('No interpolation; no clipping to a common starting angle.\n')

    for k, ee in enumerate(ENERGIES_KEV):
        gamma = gamma_of(ee)
        panel = flat_axes[k]
        # Reproduce the older script's threshold angle for diagnosis only.
        old_theta_min = None
        solution_path = potential_dir / (
            f'V0_theta_mrad_sols_for_bmin{BMIN_NM / W_NM:.2f}'
            f'_Ee{ee}keV{suffix}.txt')
        if solution_path.exists():
            solutions = load_table(solution_path, 2)
            sol_threshold = np.array([barrier_top(v, gamma)
                                      for v in solutions[:, 0]])
            sol_ok = BMIN_NM > sol_threshold
            if np.any(sol_ok):
                old_theta_min = solutions[sol_ok, 1].min()

        for mode in MODES:
            path = integrated_dir / (
                f'P_integrated_over_z_over_mode{mode}_w{W_NM}nm'
                f'_Ee{ee}keV{suffix}_bmin{BMIN_NM / W_NM:.2f}.txt')
            table = load_table(path, 3)
            table = table[np.argsort(table[:, 1])]
            bias, theta, photons = table[:, :3].T
            if np.any(np.diff(theta) <= 0) or np.any(photons < 0):
                raise ValueError(f'Repeated angles or negative yields: {path}')
            b_th = np.array([barrier_top(v, gamma) for v in bias])
            valid = ((BMIN_NM > b_th) & (theta >= 0)
                     & (theta <= THETA_MAX_MRAD))
            accepted = np.flatnonzero(valid)

            if accepted.size == 0:
                raise ValueError(f'No valid points: {path}')
            results.setdefault(ee, {})[mode] = dict(
                theta=theta, bias=bias, photons=photons, valid=valid, b_th=b_th)
            # NaNs preserve any rejected gaps; lines never bridge those gaps.
            plotted_y = np.where(valid, photons, np.nan)
            panel.plot(theta, plotted_y, '.-', ms=marker_size,
                       lw=lw, color=COLORS[mode - 1], label=f'mode = {mode}')
            first = accepted[0]
            print(f'{ee} keV, mode {mode}: {accepted.size}/{len(table)} accepted')
            print(f'  first theta={theta[first]:.8g} mrad, '
                  f'V0={bias[first]:.8g} V, N={photons[first]:.8g}, '
                  f'bmin-b_th={BMIN_NM - b_th[first]:.8g} nm')
            if old_theta_min is not None:
                old_first = int(np.argmin(np.abs(theta - old_theta_min)))
                print(f'  older script nearest start: '
                      f'theta={theta[old_first]:.8g} mrad, '
                      f'V0={bias[old_first]:.8g} V, '
                      f'N={photons[old_first]:.8g}, '
                      f'passes current mask={bool(valid[old_first])}')
            if mode == 1:

                theta_max = np.argmin(np.abs(np.array(theta) - 2))

                overlay.plot(theta[0:theta_max], plotted_y[0:theta_max], '-', lw=lw, color=COLORS[k],
                             label=rf'$\mathcal{{E}} = {ee}$ keV')
                fig3e_curves[ee] = (
                    theta[0:theta_max].copy(), plotted_y[0:theta_max].copy())
                mode1_supports.append((theta[valid].min(), theta[valid].max()))
        # Match the reference script's energy annotation inside the legend.
        panel.plot([], [], color='white', label=rf'$\mathcal{{E}} = {ee}$ keV')

    lower = max(support[0] for support in mode1_supports)
    upper = min(support[1] for support in mode1_supports)
    print(f'\nCommon mode-1 sampled range: {lower:.8g} to {upper:.8g} mrad')
    print('Compare energies at the same theta, not at their separate first points.')
    print('The mask checks the barrier branch; it does not validate upstream N_j integration.')

    export_fig3e(fig3e_curves, integrated_dir)

    report_energy_dependence(results, integrated_dir)

    for axis in flat_axes:
        axis.set_xticks(np.arange(0, 2.5, 0.5))
        axis.set_xticklabels(['0', '0.5', '1.0', '1.5', '2.0'])
        axis.set_yticks([0, 5, 10, 15, 20])
        axis.set_xlabel(r'Incidence angle $\theta$ (mrad)',
                        fontsize=tamletra, labelpad=labelpadx)
        axis.set_ylabel(r'Number of photons $N_1$' if axis is overlay
                        else r'Number of photons $N_j$',
                        fontsize=tamletra, labelpad=labelpady)
        axis.tick_params(labelsize=tamnum, length=2, width=1, direction='in',
                         which='both', pad=pad, labelbottom=True, labelleft=True)
        axis.legend(loc='best', markerscale=2, fontsize=tamlegend,
                    frameon=False, handletextpad=0.2, handlelength=1)
        axis.set_ylim(bottom=0)
    # Use the same angle window in all four independent figures.
    all_lower = min(support[0] for support in mode1_supports)
    names = [f'EELS_modes_consistent_threshold_Ee{ee}keV'
             for ee in ENERGIES_KEV]
    names.append('EELS_mode1_consistent_threshold_all_energies')
    for (fig, axis), name in zip(figures_and_axes, names):
        # axis.set_xlim(max(0, all_lower - 0.03), THETA_MAX_MRAD)

        axis.set_xlim(max(0, all_lower - 0.03)*0.95, THETA_MAX_MRAD*1.03)

        output = integrated_dir / name
        fig.savefig(output.with_suffix('.png'), bbox_inches='tight',
                    pad_inches=0.01, dpi=dpi)
        fig.savefig(output.with_suffix('.pdf'), bbox_inches='tight', pad_inches=0.01)
        print(f'Saved {output.name}.png and .pdf in {integrated_dir}')
    plt.show()


if __name__ == '__main__':
    main()
