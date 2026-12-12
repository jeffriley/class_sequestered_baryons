"""
Generate constant figure of Riley 2026 Sequestered Baryons paper from CLASS outputs.

Produces fig_class_constant.pdf (six panels) for the constant-sound-speed
sequestered-baryon model:

    (a) P(k)/P_LCDM at z=0 for three sequestered-baryon temperatures
    (b) P(k)/P_LCDM at z=3
    (c) P(k)/P_LCDM at z=5
    (d) CMB TT residuals (C_ell^seq - C_ell^LCDM)/C_ell^LCDM in percent
    (e) Absolute P(k) at z=3 (Lyman-alpha redshift)
    (f) P(k=10 h/Mpc)/P_CDM vs redshift, with the Irsic et al. (2017) bound

Physical model
--------------
The sequestered-baryon sector is implemented as an IDM fluid with a constant sound
speed c_s^2 = k_B T_seq / (m_p c^2), reflecting the assumption that the sequestered
sector is held at a fixed temperature T_seq by internal thermal equilibrium rather
than free adiabatic cooling. An adiabatic T ~ 1/a^2 treatment would require specifying
a decoupling history and is deferred to future work.

Expected CLASS runs
-------------------
Four runs with cosmology fixed at Planck 2018 best-fit and z_pk = 0, 3, 5:

    02_lcdm_idm_zero_pressure_z0_3_5   (f_idm=1, cs2_seq=0, LCDM denom)
    03_seq_T10K_z0_3_5                 (cs2_seq=9.18e-13)
    04_seq_T100K_z0_3_5                (cs2_seq=9.18e-12)
    05_seq_T1000K_z0_3_5               (cs2_seq=9.18e-11)

CLASS output files per run:
    <root>00_cl.dat           CMB C_ell (unlensed)
    <root>00_cl_lensed.dat    CMB C_ell (lensed)
    <root>00_z1_pk.dat        P(k) at z = z_pk[0] = 0
    <root>00_z2_pk.dat        P(k) at z = z_pk[1] = 3
    <root>00_z3_pk.dat        P(k) at z = z_pk[2] = 5

Note: the numerical suffix on the pk files is the *index* into the z_pk list, not the
redshift value. The mapping is verified at load time by reading the header of each file.

Usage
-----
Run from anywhere; pass the CLASS output directory explicitly, or set the OUTPUT_DIR
variable below. The figure is written to the current directory (or FIG_DIR below).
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

# Run root names. Each run has files named <root>_00_cl.dat etc.
RUN_LCDM  = 'lcdm_idm_zero_pressure'
RUN_T10   = 'seq_T10K'
RUN_T100  = 'seq_T100K'
RUN_T1000 = 'seq_T1000K'

# Redshifts we expect CLASS to have output. The order must match the z_pk list in the
# .ini files. CLASS writes the first redshift to <root>_00_pk.dat (no suffix) OR to
# <root>_00_z1_pk.dat, depending on the CLASS version. The loader handles both.
EXPECTED_REDSHIFTS = [0.0, 3.0, 5.0]

# Wavenumber for the redshift evolution panel (f).
K_LYMAN_ALPHA = 10.0    # h/Mpc

# Iršič et al. (2017) Lyman-alpha bound on P/P_LCDM at k ~ few h/Mpc, translated to the
# k=10 h/Mpc pivot. This is a heuristic line, not a likelihood bound; see paper sec VI.F.
IRSIC_BOUND = 0.9


# ======================================================================================
# File loading
# ======================================================================================

def _candidate_paths(root, suffix):

    # Return paths to try, in order of preference
    
    return [
        os.path.join(OUTPUT_DIR, f'{root}_00_{suffix}'),
        os.path.join(OUTPUT_DIR, f'{root}00_{suffix}'),
        os.path.join(OUTPUT_DIR, f'{root}_{suffix}')
    ]


def _find_file(root, suffix):
    for p in _candidate_paths(root, suffix):
        if os.path.isfile(p):
            return p
    raise FileNotFoundError(f'No file matching root={root!r} suffix={suffix!r} in {OUTPUT_DIR}. Tried: {_candidate_paths(root, suffix)}')


def load_cl(root):

    # Load a CLASS C_ell file. Returns (ell, C_TT, C_EE, C_TE)
    
    path = _find_file(root, 'cl_lensed.dat')
    data = np.loadtxt(path, comments='#')
    
    # CLASS default ordering: ell, TT, EE, TE, BB, phiphi, ...
    ell = data[:, 0].astype(int)
    return ell, data[:, 1], data[:, 2], data[:, 3]


def _parse_z_from_header(path):

    # Read the CLASS pk file header and extract the redshift
    
    with open(path) as f:
        for _ in range(5):
            line = f.readline()
            m    = re.search(r'redshift\s*z\s*=\s*([0-9.+\-eE]+)', line)
            if m:
                return float(m.group(1))
    raise ValueError(f'Could not parse redshift from header of {path}')


def load_pk_at_z(root, z_target):
    
    # Load P(k) at the requested redshift. Tries both the indexed (<root>_00_z<i>_pk.dat)
    # and un-indexed (<root>_00_pk.dat for z[0]) naming conventions, and verifies the
    # redshift by reading the file header.
    
    # Enumerate candidate files matching the pattern *_pk.dat for this root
    prefix = f'{root}_00_'
    candidates = []
    for fn in sorted(os.listdir(OUTPUT_DIR)):
        if fn.startswith(prefix) and fn.endswith('pk.dat') and 'cl' not in fn:
            candidates.append(os.path.join(OUTPUT_DIR, fn))
    if not candidates:
        raise FileNotFoundError(f'No *_pk.dat files matching {prefix}* in {OUTPUT_DIR}')

    # Read each candidate's header and find the matching z
    for path in candidates:
        try:
            z = _parse_z_from_header(path)
        except ValueError:
            continue

        if abs(z - z_target) < 1e-6:
            data = np.loadtxt(path, comments='#')
            if data.ndim != 2 or data.shape[1] < 2:
                raise ValueError(f'pk file {path} malformed, shape {data.shape}')
            return data[:, 0], data[:, 1]

    found_zs = []
    for path in candidates:
        try:
            found_zs.append(_parse_z_from_header(path))
        except ValueError:
            pass

    raise FileNotFoundError(f'No pk file for root={root!r} at z={z_target}. Found redshifts: {found_zs} in files: {candidates}')


def load_run(root, redshifts):

    # Load C_ell and P(k) at all requested redshifts for one run
    
    print(f'Loading run: {root}')
    
    ell, cl_tt, cl_ee, cl_te = load_cl(root)
    pk = {}
    
    for z in redshifts:
        k, p  = load_pk_at_z(root, z)
        pk[z] = (k, p)
    
    print(f'  C_ell: {len(ell)} multipoles (ell = {ell[0]}..{ell[-1]})')
    print(f'  P(k):  {len(pk)} redshifts = {sorted(pk.keys())}')
    
    return {'ell': ell, 'cl_tt': cl_tt, 'cl_ee': cl_ee, 'cl_te': cl_te, 'pk': pk}


# ======================================================================================
# Helpers
# ======================================================================================

def interp_loglog(k_arr, pk_arr, k_target):
    
    # log-log interpolation of P(k) at k_target

    if k_target < k_arr[0] or k_target > k_arr[-1]:
        return np.nan
    return np.exp(np.interp(np.log(k_target), np.log(k_arr), np.log(pk_arr)))


def ratio_on_common_k(k_num, pk_num, k_den, pk_den):
    
    # Return (k_den, pk_num_interp / pk_den) on the denominator's k-grid

    k_min = max(k_num.min(), k_den.min())
    k_max = min(k_num.max(), k_den.max())
    mask  = (k_den >= k_min) & (k_den <= k_max)
    k     = k_den[mask]
    pk_n  = np.exp(np.interp(np.log(k), np.log(k_num), np.log(pk_num)))
    pk_d  = pk_den[mask]

    return k, pk_n / pk_d


# ======================================================================================
# Figure
# ======================================================================================

def make_figure(lcdm, runs, styles, widths, outfile_base):
    
    # Six-panel figure

    plt.rcParams.update({
        'font.family':      'serif',
        'font.size':        10,
        'axes.labelsize':   11,
        'axes.titlesize':   11,
        'legend.fontsize':  8,
        'mathtext.fontset': 'cm',
        'figure.dpi':       100,
    })

    fig, axes = plt.subplots(2, 3, figsize=(13.5, 8.0))
    (axA, axB, axC), (axD, axE, axF) = axes


    # Panels (a-c): P(k)/P_LCDM at z = 0, 3, 5
    panel_for_z = {0.0: (axA, '(a) $z=0$'),
                   3.0: (axB, r'(b) $z=3$ (Lyman-$\alpha$)'),
                   5.0: (axC, '(c) $z=5$')}

    for z, (ax, title) in panel_for_z.items():
        k_lcdm, pk_lcdm = lcdm['pk'][z]

        for label, run in runs.items():
            k_run, pk_run = run['pk'][z]
            k, r          = ratio_on_common_k(k_run, pk_run, k_lcdm, pk_lcdm)

            ax.semilogx(k, r, color='k', ls=styles[label], lw=widths[label], label=label)

        ax.axhline(1.0, color='k', ls=':', lw=1.0, alpha=0.7)
        ax.axhline(IRSIC_BOUND, color='k', ls='-.', lw=1.0, alpha=0.7, label=f'Iršič+17 reference level ({IRSIC_BOUND})')

        ax.set_xlabel(r'$k\ [h/\mathrm{Mpc}]$', size=14)
        ax.set_ylabel(r'$P_\mathrm{seq}(k)/P_{\Lambda\mathrm{CDM}}(k)$', size=14)
        ax.set_title(title, size=16)
        ax.set_xlim(1e-3, 2e2)
        ax.set_ylim(0.0, 1.12)

        ax.grid(True, alpha=0.25)

        ax.legend(loc='lower left', fontsize=9, handlelength=5)


    # Panel (d): CMB TT residuals
    ell_lcdm = lcdm['ell']
    cl_lcdm  = lcdm['cl_tt']

    for label, run in runs.items():
        ell = run['ell']

        # Match ell arrays (should be identical)
        common       = np.intersect1d(ell, ell_lcdm)
        m_run        = np.isin(ell, common)
        m_lcdm       = np.isin(ell_lcdm, common)
        cl_run       = run['cl_tt'][m_run]
        cl_ref       = cl_lcdm[m_lcdm]
        ell_c        = ell[m_run]
        residual_pct = 100.0 * (cl_run - cl_ref) / cl_ref

        axD.plot(ell_c, residual_pct, color='k', ls=styles[label], lw=widths[label], label=label)

    axD.axhline(0.0, color='k', ls='-.', lw=1.0, alpha=0.7)

    axD.set_xlabel(r'Multipole $\ell$', size=14)
    axD.set_ylabel(r'$\Delta C_\ell^{TT}/C_\ell^{TT}\ [\%]$', size=14)
    axD.set_title(r'(d) CMB TT residuals vs $\Lambda$CDM', size=16)
    axD.set_xlim(2, 2500)
    axD.set_ylim(-0.001, 0.001)
    axD.grid(True, alpha=0.25)
    axD.legend(loc='lower left', fontsize=9, handlelength=5)


    # Panel (e): Absolute P(k) at z=3
    for label, run in runs.items():
        k, pk = run['pk'][3.0]
        axE.loglog(k, pk, color='k', ls=styles[label], lw=widths[label], label=label)
    
    k_lcdm, pk_lcdm = lcdm['pk'][3.0]
    axE.loglog(k_lcdm, pk_lcdm, color='k', lw=4.0, ls='-.', alpha=0.4, label=r'$\Lambda$CDM')

    axE.set_xlabel(r'$k\ [h/\mathrm{Mpc}]$', size=14)
    axE.set_ylabel(r'$P(k,\,z=3)\ [(\mathrm{Mpc}/h)^3]$', size=14)
    axE.set_title(r'(e) Absolute $P(k)$ at $z=3$', size=16)
    axE.set_xlim(1e-3, 2e2)
    axE.grid(True, which='both', alpha=0.2)
    axE.legend(loc='lower left', fontsize=9, handlelength=5)

    # Panel (f): P(k=10 h/Mpc)/P_LCDM vs redshift
    zs = sorted(lcdm['pk'].keys())
    
    for label, run in runs.items():
        ratios = []

        for z in zs:
            k_l, p_l = lcdm['pk'][z]
            k_s, p_s = run['pk'][z]
            pl       = interp_loglog(k_l, p_l, K_LYMAN_ALPHA)
            ps       = interp_loglog(k_s, p_s, K_LYMAN_ALPHA)

            ratios.append(ps / pl)
        
        axF.plot(zs, ratios, marker='o', color='k', ls=styles[label], lw=widths[label], ms=6, label=label)

    axF.axhline(IRSIC_BOUND, color='k', ls='-.', lw=1.0, alpha=0.7, label=f'Iršič+17 reference level ({IRSIC_BOUND})')
    axF.axhline(1.0, color='k', ls=':', lw=1.0, alpha=0.7)
    axF.set_xlabel(r'Redshift $z$', size=14)
    axF.set_ylabel(rf'$P(k\!=\!{K_LYMAN_ALPHA:.0f}\,h/\mathrm{{Mpc}})/P_{{\Lambda\mathrm{{CDM}}}}$', size=14)
    axF.set_title(r'(f) Lyman-$\alpha$ pivot vs redshift', size=16)
    axF.set_xlim(-0.3, 5.3)
    axF.set_ylim(0.88, 1.02)
    axF.grid(True, alpha=0.25)
    axF.legend(loc='lower right', fontsize=9, handlelength=5)

    #fig.suptitle(r'CLASS Boltzmann computation: sequestered baryons with constant $c_s^2 = k_B T_{\mathrm{seq}}/(m_p c^2)$', fontsize=12, y=1.00)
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
import hashlib, time
def print_provenance(roots=(RUN_LCDM, RUN_T10, RUN_T100, RUN_T1000)):
    print('\nINPUT FILE PROVENANCE:')
    for root in roots:
        for suffix in ('cl.dat', 'cl_lensed.dat'):
            try: paths = [_find_file(root, suffix)]
            except FileNotFoundError: continue
            for p in paths:
                h = hashlib.sha256(open(p,'rb').read()).hexdigest()[:12]
                print(f'  {p}  mtime={time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(p)))}  sha256={h}')
        prefix = f'{root}_00_'
        for fn in sorted(os.listdir(OUTPUT_DIR)):
            if fn.startswith(prefix) and fn.endswith('pk.dat'):
                p = os.path.join(OUTPUT_DIR, fn)
                h = hashlib.sha256(open(p,'rb').read()).hexdigest()[:12]
                print(f'  {p}  mtime={time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(p)))}  sha256={h}')

def load_cl_suffix(root, suffix):
    # Load a CLASS C_ell file by explicit suffix ('cl.dat' or 'cl_lensed.dat').
    path = _find_file(root, suffix)
    data = np.loadtxt(path, comments='#')
    ell  = data[:, 0].astype(int)
    return ell, data[:, 1], data[:, 2], data[:, 3]

def print_summary(lcdm, runs):
    print()
    print('=' * 70)
    print('QUANTITATIVE SUMMARY')
    print('=' * 70)

    # P(k) suppression at k=10 h/Mpc, all redshifts
    print()
    print('P_seq / P_LCDM at k = 10 h/Mpc:')
    header = '    run            ' + ''.join(f'z={z:<10.0f}' for z in sorted(lcdm['pk'].keys()))
    print(header)
    for label, run in runs.items():
        row = f'    {label:<16s} '
        
        for z in sorted(lcdm['pk'].keys()):
            k_l, p_l = lcdm['pk'][z]
            k_s, p_s = run['pk'][z]
            pl       = interp_loglog(k_l, p_l, K_LYMAN_ALPHA)
            ps       = interp_loglog(k_s, p_s, K_LYMAN_ALPHA)
            row     += f'  {ps/pl:<9.4f}'
        
        print(row)

    # Half-mode k where ratio = 0.5 at z=0
    print()
    print('Half-mode k_{1/2} (ratio = 0.5) at z=0:')
    k_l, p_l = lcdm['pk'][0.0]
    for label, run in runs.items():
        k_s, p_s = run['pk'][0.0]
        k, r     = ratio_on_common_k(k_s, p_s, k_l, p_l)
        below    = np.where(r < 0.5)[0]
        if len(below):
            j = below[0]
            if j == 0:
                k_hm = k[0]
            else:  # log-k interpolation between bracketing points
                k_hm = k[j-1] * (k[j]/k[j-1]) ** ((r[j-1]-0.5)/(r[j-1]-r[j]))
            print(f'    {label:<16s}  k_1/2 = {k_hm:7.2f} h/Mpc')
        else:
            print(f'    {label:<16s}  k_1/2 > k_max = {k.max():.1f} h/Mpc')

    # CMB TT max residual
    print()
    print('CMB |delta C_ell^TT / C_ell^TT| max over ell in [2, 2500]:')
    ell_l = lcdm['ell']
    cl_l  = lcdm['cl_tt']
    mask  = (ell_l >= 2) & (ell_l <= 2500)

    for label, run in runs.items():
        cl_s = run['cl_tt']
        rel  = np.abs((cl_s[mask] - cl_l[mask]) / cl_l[mask])
        print(f'    {label:<16s}  max |delta| = {100*rel.max():.5f} %')

    # Lensed TT residuals, for comparison with the unlensed block above
    print()
    print('CMB |delta C_ell^TT / C_ell^TT| max over ell in [2, 2500], UNLENSED:')
    try:
        ell_l2, cl_l2, _, _ = load_cl_suffix(RUN_LCDM, 'cl.dat')
        mask2 = (ell_l2 >= 2) & (ell_l2 <= 2500)
        for label, (root) in [(r'$T_{\mathrm{seq}}=10$ K',   RUN_T10),
                              (r'$T_{\mathrm{seq}}=100$ K',  RUN_T100),
                              (r'$T_{\mathrm{seq}}=1000$ K', RUN_T1000)]:
            ell_s, cl_s, _, _ = load_cl_suffix(root, 'cl.dat')
            # align on common multipoles, as panel (d) does
            common = np.intersect1d(ell_s, ell_l2)
            cs = cl_s[np.isin(ell_s, common)]
            cr = cl_l2[np.isin(ell_l2, common)]
            msk = (common >= 2) & (common <= 2500)
            rel = np.abs((cs[msk] - cr[msk]) / cr[msk])
            print(f'    {label:<28s}  max |delta| = {100*rel.max():.5f} %')
    except FileNotFoundError:
        print('    (no cl_lensed.dat files found)')

    print_provenance()


# ======================================================================================
# Main
# ======================================================================================

def main():
    if not os.path.isdir(OUTPUT_DIR):
        print(f'ERROR: {OUTPUT_DIR} not found', file=sys.stderr)
        sys.exit(1)

    redshifts = EXPECTED_REDSHIFTS

    lcdm = load_run(RUN_LCDM, redshifts)
    runs = {
        r'$T_{\mathrm{seq}}=10$ K':    load_run(RUN_T10, redshifts),
        r'$T_{\mathrm{seq}}=100$ K':   load_run(RUN_T100, redshifts),
        r'$T_{\mathrm{seq}}=1000$ K':  load_run(RUN_T1000, redshifts)
    }

    styles = {
        r'$T_{\mathrm{seq}}=10$ K':   '-',
        r'$T_{\mathrm{seq}}=100$ K':  '--',
        r'$T_{\mathrm{seq}}=1000$ K': ':'
    }

    widths = {
        r'$T_{\mathrm{seq}}=10$ K':   1.5,
        r'$T_{\mathrm{seq}}=100$ K':  1.5,
        r'$T_{\mathrm{seq}}=1000$ K': 2.0
    }

    print_summary(lcdm, runs)

    outfile_base = os.path.join(FIG_DIR, 'fig_class_constant')
    print()
    make_figure(lcdm, runs, styles, widths, outfile_base)


if __name__ == '__main__':
    main()
