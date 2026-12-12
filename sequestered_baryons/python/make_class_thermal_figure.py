"""
Generate thermal figure of Riley 2026 Sequestered Baryons paper from CLASS outputs.

Produces fig_class_thermal.pdf (four panels) for the time-dependent thermal-history
sequestered-baryon model (Scenario A):

    (a) Sequestered-sector temperature T_e^{seq}(z) for f_T = 0.39 and 0.10
    (b) CMB TT residuals at extreme y-axis zoom, with constant-c_s^2 T=100 K, 1000 K
        as conservative-bound reference curves
    (c) P_seq(k)/P_LCDM at z = 3 on a linear y-axis near 1.0, showing
        observational indistinguishability through k ~ 10 h/Mpc
    (d) Same ratio extended to k_max, showing the eventual high-k turnover from
        the high-z Compton-coupled phase

Physical model (Scenario A)
---------------------------
The sequestered-baryon sector evolves with a *time-dependent* sound speed
c_s^2(a) = k_B T_e^{seq}(a) / (m_p c^2), where T_e^{seq}(a) follows a piecewise
thermal history:

    z >= z_dec_seq:   T_e = f_T * T_CMB(z)            (Compton-coupled to dark
                                                       photon bath)
    z <  z_dec_seq:   T_e = T_e(z_dec) * ((1+z)/(1+z_dec))^2
                                                      (adiabatic cooling)

For f_T = 0.39 (saturating the N_eff bound) and z_dec_seq = 850, the present-epoch
diffuse-phase temperature is ~1 mK; for f_T = 0.10 it is ~0.04 mK.

Expected CLASS runs
-------------------
Three runs at Planck 2018 best-fit cosmology with z_pk = 0, 3, 5:

    02_lcdm_idm_zero_pressure_z0_3_5     (LCDM denominator: cs2_seq = 0)
    06_thermal_f_T_0_39_z0_3_5            (Scenario A f_T = 0.39, z_dec = 850)
    07_thermal_f_T_0_10_z0_3_5            (Scenario A f_T = 0.10, z_dec = 7500)

Plus the constant-c_s^2 reference runs from Fig. 3:

    04_seq_T100K_z0_3_5                   (constant c_s^2 at T = 100 K)
    05_seq_T1000K_z0_3_5                  (constant c_s^2 at T = 1000 K)

Usage
-----
Run from anywhere; outputs default to ./output and the figure is written to the
current directory. Override with OUTPUT_DIR and FIG_DIR below.
"""

import os
import sys
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


# ======================================================================================
# Configuration
# ======================================================================================

OUTPUT_DIR = './output'
FIG_DIR    = '.'

# Run roots
RUN_LCDM   = 'lcdm_idm_zero_pressure'
RUN_T100   = 'seq_T100K'
RUN_T1000  = 'seq_T1000K'
RUN_TH039  = 'thermal_f_T_0_39_z0_3_5'
RUN_TH010  = 'thermal_f_T_0_10_z0_3_5'

EXPECTED_REDSHIFTS = [0.0, 3.0, 5.0]

# Scenario A parameters (must match what was passed to CLASS)
T_CMB_TODAY = 2.7255             # K
F_T_039 = 0.39
Z_DEC_039 = 850
F_T_010 = 0.10
Z_DEC_010 = 7500


# ======================================================================================
# File loading (copied from make_class_figure.py for self-containment)
# ======================================================================================

def _candidate_paths(root, suffix):
    return [
        os.path.join(OUTPUT_DIR, f'{root}_00_{suffix}'),
        os.path.join(OUTPUT_DIR, f'{root}00_{suffix}'),
        os.path.join(OUTPUT_DIR, f'{root}_{suffix}'),
    ]


def _find_file(root, suffix):
    for p in _candidate_paths(root, suffix):
        if os.path.isfile(p):
            return p
    raise FileNotFoundError(
        f'No file matching root={root!r} suffix={suffix!r} in {OUTPUT_DIR}.'
    )


def load_cl(root):
    path = _find_file(root, 'cl.dat')
    data = np.loadtxt(path, comments='#')
    ell = data[:, 0].astype(int)
    return ell, data[:, 1], data[:, 2], data[:, 3]


def _parse_z_from_header(path):
    with open(path) as f:
        for _ in range(5):
            line = f.readline()
            m    = re.search(r'redshift\s*z\s*=\s*([0-9.+\-eE]+)', line)
            if m:
                return float(m.group(1))
    raise ValueError(f'Could not parse redshift from header of {path}')


def load_pk_at_z(root, z_target):
    prefix = f'{root}_00_'
    candidates = []
    for fn in sorted(os.listdir(OUTPUT_DIR)):
        if fn.startswith(prefix) and fn.endswith('pk.dat') and 'cl' not in fn:
            candidates.append(os.path.join(OUTPUT_DIR, fn))
    for path in candidates:
        try:
            z = _parse_z_from_header(path)
        except ValueError:
            continue
        if abs(z - z_target) < 1e-6:
            data = np.loadtxt(path, comments='#')
            return data[:, 0], data[:, 1]
    raise FileNotFoundError(f'No pk file for root={root!r} at z={z_target}.')


def load_run(root, redshifts):
    print(f'Loading run: {root}')
    ell, cl_tt, cl_ee, cl_te = load_cl(root)
    pk = {}
    for z in redshifts:
        k, p = load_pk_at_z(root, z)
        pk[z] = (k, p)
    print(f'  C_ell: {len(ell)} multipoles')
    print(f'  P(k):  redshifts = {sorted(pk.keys())}')
    return {'ell': ell, 'cl_tt': cl_tt, 'cl_ee': cl_ee, 'cl_te': cl_te, 'pk': pk}


def ratio_on_common_k(k_num, pk_num, k_den, pk_den):
    k_min = max(k_num.min(), k_den.min())
    k_max = min(k_num.max(), k_den.max())
    mask  = (k_den >= k_min) & (k_den <= k_max)
    k     = k_den[mask]
    pk_n  = np.exp(np.interp(np.log(k), np.log(k_num), np.log(pk_num)))
    pk_d  = pk_den[mask]
    return k, pk_n / pk_d


# ======================================================================================
# Scenario A thermal history
# ======================================================================================

def T_seq_scenarioA(z, f_T, z_dec):
    """
    Sequestered-sector temperature at redshift z under Scenario A.
    z can be scalar or array.
    """
    z           = np.asarray(z, dtype=float)
    T_at_dec    = f_T * T_CMB_TODAY * (1.0 + z_dec)
    T_compton   = f_T * T_CMB_TODAY * (1.0 + z)                          # high-z branch
    T_adiabatic = T_at_dec * ((1.0 + z) / (1.0 + z_dec))**2             # low-z branch
    return np.where(z >= z_dec, T_compton, T_adiabatic)


# ======================================================================================
# Figure
# ======================================================================================

def make_figure(lcdm, runs_thermal, runs_constant, outfile_base):
    plt.rcParams.update({
        'font.family':      'serif',
        'font.size':        10,
        'axes.labelsize':   11,
        'axes.titlesize':   11,
        'legend.fontsize':  8,
        'mathtext.fontset': 'cm',
        'figure.dpi':       100,
    })

    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.5))
    (axA, axB), (axC, axD) = axes

    # Style for the two thermal-history runs
    th_styles = {
        r'Scenario A, $f_T=0.39$': {'ls': '-',  'lw': 1.5, 'color': 'k'},
        r'Scenario A, $f_T=0.10$': {'ls': '--', 'lw': 1.5, 'color': 'k'},
    }
    # Style for the conservative-bound reference curves
    const_styles = {
        r'$T_{\mathrm{seq}}=100$ K (constant)':  {'ls': ':',  'lw': 1.5, 'color': 'k'},
        r'$T_{\mathrm{seq}}=1000$ K (constant)': {'dashes': [3, 2, 1, 2, 1, 2, 1, 2], 'lw': 1.5, 'color': 'k'},
    }


    # Panel (a): T_e^seq(z) thermal history
    z_array = np.logspace(-3, 4.5, 1000)
    T_039 = T_seq_scenarioA(z_array, F_T_039, Z_DEC_039)
    T_010 = T_seq_scenarioA(z_array, F_T_010, Z_DEC_010)

    axA.loglog(1.0 + z_array, T_039, **th_styles[r'Scenario A, $f_T=0.39$'], label=r'Scenario A, $f_T=0.39$')#, $z_{\mathrm{dec}}=850$')#, zorder=10)
    axA.loglog(1.0 + z_array, T_010, **th_styles[r'Scenario A, $f_T=0.10$'], label=r'Scenario A, $f_T=0.10$')#, $z_{\mathrm{dec}}=7500$')#, zorder=10)

    # Mark the decoupling redshifts and key temperatures
    axA.axvline(1.0 + Z_DEC_039, color='k', ls='-', lw=0.75, alpha=0.2)
    axA.axvline(1.0 + Z_DEC_010, color='k', ls='-', lw=0.75, alpha=0.2)

    # Reference: constant 100 K, 1000 K
    axA.axhline(100,  color='k', ls=':',  lw=1.5, label=r'$T_{\mathrm{seq}}=100$ K (constant)')
    axA.axhline(1000, color='k', dashes=[3, 2, 1, 2, 1, 2, 1, 2], lw=1.5, label=r'$T_{\mathrm{seq}}=1000$ K (constant)')

    axA.set_xlabel(r'$1+z$', size=14)
    axA.set_ylabel(r'$T_e^{\mathrm{seq}}\ [\mathrm{K}]$', size=14)
    axA.set_title(r'(a) Scenario A thermal history', size=15)
    axA.set_xlim(1, 3e4)
    axA.set_ylim(1e-5, 1e5)
    axA.grid(True, which='both', alpha=0.2)
    axA.legend(loc='lower right', fontsize=10, handlelength=5)


    # Panel (b): CMB TT residuals at extreme zoom
    ell_lcdm = lcdm['ell']
    cl_lcdm  = lcdm['cl_tt']

    for label, run in runs_thermal.items():
        ell          = run['ell']
        cl_run       = run['cl_tt']
        residual_pct = 100.0 * (cl_run - cl_lcdm) / cl_lcdm
        axB.plot(ell, residual_pct, label=label, **th_styles[label])

    for label, run in runs_constant.items():
        ell          = run['ell']
        cl_run       = run['cl_tt']
        residual_pct = 100.0 * (cl_run - cl_lcdm) / cl_lcdm
        axB.plot(ell, residual_pct, label=label, **const_styles[label])

    # Numerical precision floor band
    axB.axhspan(-5e-3, 5e-3, color='lightgrey', alpha=0.3)#, label=r'$5\times 10^{-5}$ precision floor')
    axB.axhline(0.0, color='k', ls='-.', lw=0.5, alpha=0.7)

    axB.set_xlabel(r'Multipole $\ell$', size=14)
    axB.set_ylabel(r'$\Delta C_\ell^{TT}/C_\ell^{TT}\ [\%]$', size=14)
    axB.set_title(r'(b) CMB TT residuals vs $\Lambda$CDM', size=15)
    axB.set_xlim(2, 2500)
    axB.set_ylim(-2e-2, 2e-2)
    axB.grid(True, alpha=0.25)
    axB.legend(loc='lower left', fontsize=10, handlelength=5)


    # Panel (c): P_seq/P_LCDM at z=3, linear zoom near 1
    k_lcdm, pk_lcdm = lcdm['pk'][3.0]

    for label, run in runs_thermal.items():
        k_run, pk_run = run['pk'][3.0]
        k, r          = ratio_on_common_k(k_run, pk_run, k_lcdm, pk_lcdm)
        axC.semilogx(k, r, label=label, **th_styles[label])

    for label, run in runs_constant.items():
        k_run, pk_run = run['pk'][3.0]
        k, r          = ratio_on_common_k(k_run, pk_run, k_lcdm, pk_lcdm)
        axC.semilogx(k, r, label=label, **const_styles[label])

    axC.axhline(1.0, color='k', ls=':', lw=0.5, alpha=0.7)
    # Iršič bound at the pivot
    axC.axhline(0.9, color='k', ls='-.', lw=1.0, alpha=0.7, label='Iršič+17 ($P/P_{\\Lambda\\mathrm{CDM}}=0.9$)')
    #axC.axvline(10.0, color='0.6', ls=':', lw=0.6, alpha=0.5)

    axC.set_xlabel(r'$k\ [h/\mathrm{Mpc}]$', size=14)
    axC.set_ylabel(r'$P_{\mathrm{seq}}/P_{\Lambda\mathrm{CDM}}$ at $z=3$', size=14)
    axC.set_title(r'(c) $P(k)$ ratio: $k\leq 30\,h/$Mpc', size=15)
    axC.set_xlim(1e-3, 30)
    axC.set_ylim(0.88, 1.02)
    axC.grid(True, which='both', alpha=0.2)
    axC.legend(loc='lower left', fontsize=10, handlelength=5)


    # Panel (d): P_seq/P_LCDM at z=3, full k range
    for label, run in runs_thermal.items():
        k_run, pk_run = run['pk'][3.0]
        k, r          = ratio_on_common_k(k_run, pk_run, k_lcdm, pk_lcdm)
        axD.semilogx(k, r, label=label, **th_styles[label])

    for label, run in runs_constant.items():
        k_run, pk_run = run['pk'][3.0]
        k, r          = ratio_on_common_k(k_run, pk_run, k_lcdm, pk_lcdm)
        axD.semilogx(k, r, label=label, **const_styles[label])

    axD.axhline(1.0, color='k', ls=':',  lw=0.5, alpha=0.7)
    axD.axhline(0.9, color='k', ls='-.', lw=1.0, alpha=0.7, label='Iršič+17 ($P/P_{\\Lambda\\mathrm{CDM}}=0.9$)')
    axD.axhline(0.5, color='k', ls=':',  lw=0.75, alpha=0.3)
    axD.text(0.0015, 0.51, 'half-mode', fontsize=7, alpha=0.6)

    axD.set_xlabel(r'$k\ [h/\mathrm{Mpc}]$', size=14)
    axD.set_ylabel(r'$P_{\mathrm{seq}}/P_{\Lambda\mathrm{CDM}}$ at $z=3$', size=14)
    axD.set_title(r'(d) $P(k)$ ratio: full $k$ range', size=15)
    axD.set_xlim(1e-3, 2e2)
    axD.set_ylim(0.0, 1.1)
    axD.grid(True, which='both', alpha=0.2)
    axD.legend(loc='lower left', fontsize=10, handlelength=5)

    fig.tight_layout()

    pdf = outfile_base + '.pdf'
    png = outfile_base + '.png'
    fig.savefig(pdf, dpi=300, bbox_inches='tight')
    fig.savefig(png, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f'Wrote {pdf}')
    print(f'Wrote {png}')


# ======================================================================================
# Print summary
# ======================================================================================

def interp_loglog(k_arr, pk_arr, k_target):
    if k_target < k_arr[0] or k_target > k_arr[-1]:
        return np.nan
    return np.exp(np.interp(np.log(k_target), np.log(k_arr), np.log(pk_arr)))


def print_summary(lcdm, runs_thermal):
    print()
    print('=' * 70)
    print('QUANTITATIVE SUMMARY: Scenario A')
    print('=' * 70)
    print()
    print('CMB TT residuals (max |delta C_ell / C_ell|, ell in [2, 2500]):')
    ell_l = lcdm['ell']
    cl_l  = lcdm['cl_tt']
    mask  = (ell_l >= 2) & (ell_l <= 2500)
    for label, run in runs_thermal.items():
        cl_s = run['cl_tt']
        rel  = np.abs((cl_s[mask] - cl_l[mask]) / cl_l[mask])
        print(f'  {label:<35s}: {100*rel.max():.5f} %   (precision floor: 5e-5)')

    print()
    print('P_seq/P_LCDM at k = 10 h/Mpc (Lyman-alpha pivot):')
    print(f'  {"run":<35s}  {"z=0":<10s}{"z=3":<10s}{"z=5":<10s}')
    for label, run in runs_thermal.items():
        row = f'  {label:<35s}  '
        for z in [0.0, 3.0, 5.0]:
            k_l, p_l = lcdm['pk'][z]
            k_s, p_s = run['pk'][z]
            r        = interp_loglog(k_s, p_s, 10.0) / interp_loglog(k_l, p_l, 10.0)
            row += f'{r:<10.6f}'
        print(row)

    print()
    print('P_seq/P_LCDM at z=3, various k:')
    print(f'  {"run":<35s}  {"k=0.1":<12s}{"k=1":<12s}{"k=10":<12s}{"k=100":<12s}')
    for label, run in runs_thermal.items():
        row = f'  {label:<35s}  '
        for k in [0.1, 1.0, 10.0, 100.0]:
            k_l, p_l = lcdm['pk'][3.0]
            k_s, p_s = run['pk'][3.0]
            r        = interp_loglog(k_s, p_s, k) / interp_loglog(k_l, p_l, k)
            row += f'{r:<12.6f}'
        print(row)


# ======================================================================================
# Main
# ======================================================================================

def main():
    if not os.path.isdir(OUTPUT_DIR):
        print(f'ERROR: {OUTPUT_DIR} not found', file=sys.stderr)
        sys.exit(1)

    redshifts = EXPECTED_REDSHIFTS

    lcdm = load_run(RUN_LCDM, redshifts)

    runs_thermal = {
        r'Scenario A, $f_T=0.39$': load_run(RUN_TH039, redshifts),
        r'Scenario A, $f_T=0.10$': load_run(RUN_TH010, redshifts),
    }

    runs_constant = {
        r'$T_{\mathrm{seq}}=100$ K (constant)':  load_run(RUN_T100,  redshifts),
        r'$T_{\mathrm{seq}}=1000$ K (constant)': load_run(RUN_T1000, redshifts),
    }

    print_summary(lcdm, runs_thermal)

    outfile_base = os.path.join(FIG_DIR, 'fig_class_thermal')
    print()
    make_figure(lcdm, runs_thermal, runs_constant, outfile_base)


if __name__ == '__main__':
    main()
