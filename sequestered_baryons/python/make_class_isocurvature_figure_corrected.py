"""
Generate isocurvature figure of Riley 2026 Sequestered Baryons paper from CLASS outputs.

Produces fig_class_isocurvature.pdf (four panels) for the empirical CLASS
verification of the analytic isocurvature analysis:

    (a) CMB TT fractional residuals vs LCDM at four primordial beta_iso values,
        spanning Planck saturation (0.038) down to the numerical precision floor
        (10^-5), demonstrating linear scaling in beta_iso.
    (b) Per-mode CL contributions: adiabatic mode bit-identical across runs,
        baryon-isocurvature mode scaling as f_bi^2.
    (c) Maximum |TT residual| vs primordial beta_iso (log-log) at low ell,
        showing linear scaling and indicating the geometric-sequestration
        prediction far below the precision floor.
    (d) Orthogonality verification: Scenario A + isocurvature run vs
        isocurvature-only run, showing the two extensions compose with no
        spurious cross-terms.

Physical model
--------------
The CLASS implementation supports primordial baryon-isocurvature initial
conditions via the standard ic = ad,bi parameter combined with a primordial
amplitude ratio f_bi. In our CLASS version the convention is:

    P_II/P_RR = f_bi^2     (scale-invariant, n_bi = n_s)

so the standard Planck primordial beta_iso = P_II/(P_RR + P_II) maps to
f_bi = sqrt(beta_iso/(1 - beta_iso)).

Expected CLASS runs
-------------------
Four production runs at Planck 2018 cosmology with the IDM module (cs2 = 0,
LCDM-equivalent):

    08_isocurvature_planck_saturation     (f_bi = 0.1987, beta_iso = 0.038)
    09_isocurvature_intermediate          (f_bi = 0.0316, beta_iso = 0.001)
    10_isocurvature_predicted             (f_bi = 0.00316, beta_iso = 1e-5)
    10_isocurvature_ScenarioA             (f_bi = 0.00316 + Scenario A)

Plus an LCDM reference run for residual computation.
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
RUN_LCDM       = 'lcdm_idm_zero_pressure'
RUN_ISO_PLANCK = 'iso_planck_saturation'
RUN_ISO_INTER  = 'iso_intermediate'
RUN_ISO_PRED   = 'iso_predicted'
RUN_ISO_SCEN   = 'iso_ScenarioA'

# Calibrated f_bi -> primordial beta_iso mapping (this CLASS version)
BETA_ISO = {
    'planck_saturation': 0.038,
    'intermediate':      0.001,
    'predicted':         1e-5,
    'ScenarioA':         1e-5,
}
F_BI = {
    'planck_saturation': 0.1987,
    'intermediate':      0.0316,
    'predicted':         0.00316,
    'ScenarioA':         0.00316,
}

# Predicted geometric-sequestration beta_iso (analytic, Sec. V F.4)
# This is the volume-fraction upper bound; the Poisson-suppressed value at
# CMB scales is many orders smaller.
BETA_PREDICTED_UPPER = 5e-25 # 1e-65  # upper-count edge of viable window
BETA_PREDICTED_LOWER = 5e-19 # 1e-50  # lower-count edge


# ======================================================================================
# File loading
# ======================================================================================

def _find_file(root, suffix):
    paths = [
        os.path.join(OUTPUT_DIR, f'{root}_00_{suffix}'),
        os.path.join(OUTPUT_DIR, f'{root}00_{suffix}'),
    ]
    for p in paths:
        if os.path.isfile(p):
            return p
    raise FileNotFoundError(f'No file for root={root!r}, suffix={suffix!r}')


def load_cl_total(root):
    """Load total CL spectrum: returns (ell, C_TT)."""
    path = _find_file(root, 'cl.dat')
    data = np.loadtxt(path, comments='#')
    return data[:, 0].astype(int), data[:, 1]


def load_cl_per_mode(root, mode):
    """Load per-mode CL: returns (ell, C_TT_mode). mode = 'ad' or 'bi'."""
    path = _find_file(root, f'cls_{mode}.dat')
    data = np.loadtxt(path, comments='#')
    return data[:, 0].astype(int), data[:, 1]


# ======================================================================================
# Figure
# ======================================================================================

def make_figure(outfile_base):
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

    # Use the AD-only mode from the iso runs as the LCDM reference
    # (verified bit-identical to standalone LCDM at all multipoles).
    # This avoids ell-range mismatch between separately-run files.
    ell_lcdm, cl_lcdm = load_cl_per_mode(RUN_ISO_PRED, 'ad')

    ell_p, cl_p = load_cl_total(RUN_ISO_PLANCK)
    ell_i, cl_i = load_cl_total(RUN_ISO_INTER)
    ell_d, cl_d = load_cl_total(RUN_ISO_PRED)
    ell_s, cl_s = load_cl_total(RUN_ISO_SCEN)

    # Sanity: all ell arrays should match
    assert np.array_equal(ell_p, ell_lcdm), "ell mismatch"

    # Style for the four iso runs
    iso_styles = {
        'planck_saturation': {'ls': '-',  'lw': 2.0, 'color': 'k', 'label': r'$\beta_{\mathrm{iso}}=0.038$ (Planck saturation)'},
        'intermediate':      {'ls': '--', 'lw': 1.5, 'color': 'k', 'label': r'$\beta_{\mathrm{iso}}=10^{-3}$'},
        'predicted':         {'ls': ':',  'lw': 1.5, 'color': 'k', 'label': r'$\beta_{\mathrm{iso}}=10^{-5}$ (floor anchor)'}
    }


    # Panel (a): CMB TT residuals vs LCDM at three amplitudes
    runs_data = [
        ('planck_saturation', ell_p, cl_p),
        ('intermediate',      ell_i, cl_i),
        ('predicted',         ell_d, cl_d),
    ]
    for key, ell, cl in runs_data:
        residual_pct = 100.0 * (cl - cl_lcdm) / cl_lcdm
        axA.semilogy(ell, np.abs(residual_pct), **iso_styles[key])                                          # abs - sign oscillates with acoustic peaks

    #axA.axhline(5e-3, color='grey', ls='-.', lw=1.0, alpha=0.7, label=r'$5\times 10^{-5}$ precision floor') # precision floor line
    axA.axhline(5e-3, color='grey', ls='-.', lw=1.0, alpha=0.7, label=r'precision floor $5\times10^{-5}$ fractional ($0.005\%$)') # precision floor line
    axA.set_xlabel(r'Multipole $\ell$', size=14)
    axA.set_ylabel(r'$|\Delta C_\ell^{TT}/C_\ell^{TT}|\ [\%]$', size=14)
    axA.set_title(r'(a) CMB TT residuals vs $\Lambda$CDM', size=14)
    axA.set_xlim(2, 2500)
    axA.set_ylim(1e-6, 2)
    axA.grid(True, which='both', alpha=0.2)
    #axA.legend(loc='upper right', fontsize=10, handlelength=4)
    axA.legend(loc='upper right', fontsize=9, handlelength=4)


    # Panel (b): BI mode CL — scaling as f_bi^2
    # Show only the BI mode (AD is identical across runs and not informative to plot multiple times)
    # demonstrate the f_bi^2 scaling via the three parallel curves on log-log axes.
    ell_bi_p, cbi_p = load_cl_per_mode(RUN_ISO_PLANCK, 'bi')
    ell_bi_i, cbi_i = load_cl_per_mode(RUN_ISO_INTER,  'bi')
    ell_bi_d, cbi_d = load_cl_per_mode(RUN_ISO_PRED,   'bi')

    axB.loglog(ell_bi_p, cbi_p, color='k', lw=2.0, ls='-',  label=r'$f_{\mathrm{bi}}=0.199$ ($\beta_{\mathrm{iso}}=0.038$)')
    axB.loglog(ell_bi_i, cbi_i, color='k', lw=1.5, ls='--', label=r'$f_{\mathrm{bi}}=0.0316$ ($\beta_{\mathrm{iso}}=10^{-3}$)')
    axB.loglog(ell_bi_d, cbi_d, color='k', lw=1.5, ls=':',  label=r'$f_{\mathrm{bi}}=0.00316$ ($\beta_{\mathrm{iso}}=10^{-5}$)')

    axB.set_xlabel(r'Multipole $\ell$', size=14)
    axB.set_ylabel(r'$\ell(\ell+1)C_\ell^{\mathrm{BI}}/2\pi$', size=14)
    axB.set_title(r'(b) Baryon-isocurvature mode: $C_\ell^{\mathrm{BI}}\propto f_{\mathrm{bi}}^2$', size=14)
    axB.set_xlim(2, 2500)
    axB.set_ylim(1e-22, 1e-11)
    axB.grid(True, which='both', alpha=0.2)
    #axB.legend(loc='lower left', fontsize=10, handlelength=4)
    axB.legend(loc='lower left', fontsize=9, handlelength=4)


    # Panel (c): Linear scaling demonstration
    # Plot max |residual| vs primordial beta_iso (log-log)
    # plus arrows indicating predicted geometric-sequestration values
    beta_iso_values  = [BETA_ISO['planck_saturation'],
                        BETA_ISO['intermediate'],
                        BETA_ISO['predicted']]
    max_resid_values = []
    for key, _, cl in runs_data:
        residual = (cl - cl_lcdm) / cl_lcdm

        # Use max over low-ell (ell <= 100) where SW dominates
        mask      = (ell_lcdm >= 2) & (ell_lcdm <= 100)
        max_resid = np.max(np.abs(residual[mask]))
        max_resid_values.append(max_resid)

    axC.loglog(beta_iso_values, max_resid_values, 'o-', color='k', lw=1.5, markersize=6, label=r'CLASS measurements (low $\ell$)')

    # Linear-scaling reference line: max_resid ~ beta_iso * (anchor)
    # Through the Planck-saturation point
    anchor_beta  = beta_iso_values[0]
    anchor_resid = max_resid_values[0]
    beta_line    = np.logspace(-70, 0, 100)
    resid_line   = anchor_resid * (beta_line / anchor_beta)
    axC.loglog(beta_line, resid_line, color='0.5', ls='--', lw=1.5, alpha=0.7, label=r'Linear scaling $\propto \beta_{\mathrm{iso}}$')

    # Floor
    axC.axhspan(0, 5e-7, color='lightgrey', alpha=0.4)
    #axC.axhline(5e-7, color='grey', ls='-.', lw=1.0, alpha=0.7, label=r'$5\times 10^{-7}$ floor (mode-difference)')
    axC.axhline(5e-7, color='grey', ls='-.', lw=1.0, alpha=0.7, label=r'$5\times10^{-7}$ fractional ($5\times10^{-5}\,\%$) mode-difference floor')

    # Markers for predicted geometric-sequestration values (analytic from Sec. V F.4)
    # Volume-fraction upper bounds at the two edges of the viable window
    # Lower: 1e-65 (upper-count edge of N), upper: 1e-50 (lower-count edge of N)
    axC.axvspan(BETA_PREDICTED_UPPER, BETA_PREDICTED_LOWER, color='lightgrey', alpha=0.4)

    # Vertical line at the upper bound (most pessimistic)
    axC.axvline(BETA_PREDICTED_UPPER, color='k', ls=':', lw=1.0, alpha=0.4)
    axC.axvline(BETA_PREDICTED_LOWER, color='k', ls=':', lw=1.0, alpha=0.4)
    axC.text(BETA_PREDICTED_UPPER * 2.2, 4e-11, '  Poisson floor\n   (predicted)', fontsize=8, ha='left', alpha=0.8)

    # Planck bound vertical line
    axC.axvline(0.038, color='k', ls=':', lw=1.0, alpha=0.5)
    #axC.text(3e-15, 2e-1, 'Planck 2018', fontsize=9, alpha=0.8)
    axC.text(1.5e-6, 2e-1, 'Planck 2018', fontsize=8, alpha=0.8)

    axC.set_xlabel(r'Primordial $\beta_{\mathrm{iso}}$', size=14)
    axC.set_ylabel(r'$\max|\Delta C_\ell^{TT}/C_\ell^{TT}|$ at $\ell\leq 100$', size=14)
    axC.set_title(r'(c) Linear scaling of CMB residual with $\beta_{\mathrm{iso}}$', size=14)
    #axC.set_xlim(1e-70, 1)
    axC.set_xlim(1e-28, 1e-1)
    axC.set_ylim(1e-15, 1)
    axC.grid(True, which='major', alpha=0.25)
    #axC.legend(loc='lower left', fontsize=10, handlelength=4)
    #axC.legend(loc='upper left', fontsize=10, handlelength=4)
    axC.legend(loc=(0.01, 0.725), fontsize=9, handlelength=4)


    # Panel (d): Orthogonality verification
    # The two runs (iso-only and iso+ScenarioA) have residuals at the precision
    # floor; what matters is whether the *difference* between them shows any
    # structure. Plot the per-mode AD and BI fractional differences.

    ad_d_ell, ad_d_cl = load_cl_per_mode(RUN_ISO_PRED, 'ad')
    ad_s_ell, ad_s_cl = load_cl_per_mode(RUN_ISO_SCEN, 'ad')
    bi_d_ell, bi_d_cl = load_cl_per_mode(RUN_ISO_PRED, 'bi')
    bi_s_ell, bi_s_cl = load_cl_per_mode(RUN_ISO_SCEN, 'bi')

    # Fractional difference per mode (Scenario A version vs iso-only version)
    ad_diff = (ad_s_cl - ad_d_cl) / ad_d_cl
    bi_diff = (bi_s_cl - bi_d_cl) / bi_d_cl

    axD.semilogx(ad_d_ell, np.abs(ad_diff), color='k', lw=2.0, ls='-',  label=r'$|\Delta C_\ell^{\mathrm{AD}}|$: Scenario A vs iso-only')
    axD.semilogx(bi_d_ell, np.abs(bi_diff), color='k', lw=1.5, ls='--', label=r'$|\Delta C_\ell^{\mathrm{BI}}|$: Scenario A vs iso-only')

    #axD.axhline(5e-5, color='grey', ls='-.', lw=1.0, alpha=0.7, label=r'$5\times 10^{-5}$ precision floor') # precision floor line
    axD.axhline(5e-5, color='grey', ls='-.', lw=1.0, alpha=0.7, label=r'precision floor $5\times10^{-5}$ fractional ($0.005\%$)') # precision floor line

    axD.set_yscale('log')
    axD.set_xlabel(r'Multipole $\ell$', size=14)
    axD.set_ylabel(r'$|C_\ell(\mathrm{Sc.A+iso})-C_\ell(\mathrm{iso})|/C_\ell$', size=14)
    axD.set_title(r'(d) Scenario A and isocurvature', size=14)
    axD.set_xlim(2, 2500)
    axD.set_ylim(1e-12, 3.75e-3)
    axD.grid(True, which='both', alpha=0.2)
    #axD.legend(loc='upper right', fontsize=10, handlelength=4)
    axD.legend(loc='upper right', fontsize=9, handlelength=4)

    fig.tight_layout()

    pdf = outfile_base + '.pdf'
    png = outfile_base + '.png'
    fig.savefig(pdf, dpi=300, bbox_inches='tight')
    fig.savefig(png, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f'Wrote {pdf}')
    print(f'Wrote {png}')


# ======================================================================================
# Main
# ======================================================================================

def main():
    if not os.path.isdir(OUTPUT_DIR):
        print(f'ERROR: {OUTPUT_DIR} not found', file=sys.stderr)
        sys.exit(1)

    outfile_base = os.path.join(FIG_DIR, 'fig_class_isocurvature')
    make_figure(outfile_base)


if __name__ == '__main__':
    main()
