"""
Linear transfer function for the geometric sequestration scenario.

Solves the linearised cosmological perturbation equations for the matter
sector in the sub-horizon (quasi-static) approximation, with sequestered
baryons replacing cold dark matter as the gravitating component. The
sequestered baryons carry an optional sound speed c_s that produces a
Jeans cutoff in the matter transfer function.

Generates Figure (fig_transfer_function.pdf) of Riley 2026 (Paper 2):
the matter transfer function and its ratio to standard CDM for several
sequestered-baryon temperatures.

Note: this script does NOT solve the full Boltzmann hierarchy. It uses
the quasi-static (sub-horizon) approximation, in which the gravitational
potential is determined algebraically from the density perturbations via
the Poisson equation. This is sufficient to capture the Jeans suppression
on small scales, which is the physics of interest for this figure. The
full Boltzmann calculation (including CMB anisotropies, recombination,
and photon-baryon coupling) is performed separately by the modified
CLASS code that produces fig_class_adiabatic.pdf.

Usage:
    python transfer_function.py

Output:
    fig_transfer_function.pdf
    fig_transfer_function.png
    Half-mode scales printed to stdout.
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


# ======================================================================
# Cosmological parameters (Planck 2018 best-fit LCDM)
# ======================================================================

h_hubble    = 0.6736
H0          = h_hubble * 100         # km/s/Mpc
Omega_b     = 0.04930
Omega_c     = 0.2607                 # becomes Omega_seq in this model
Omega_gamma = 5.38e-5
Omega_r     = 9.14e-5                # photons + massless neutrinos
Omega_nu    = Omega_r - Omega_gamma
Omega_m     = Omega_b + Omega_c
Omega_L     = 1.0 - Omega_m - Omega_r

T_CMB       = 2.7255                 # K

# Distance scale
H0_inv_Mpc  = 2997.9 / h_hubble      # c/H0 in Mpc

# Particle physics
k_B_eV      = 8.617e-5               # eV/K
m_p_eV      = 938.272e6              # eV

# Thomson scattering
sigma_T_Mpc = 6.6524e-29 * (3.086e22) ** -2     # Mpc^2
n_e0_Mpc    = 11.2 * Omega_b * h_hubble ** 2 * (3.086e22) ** 3   # Mpc^-3

# Recombination (simplified tanh model)
Z_REC       = 1089.8
DZ_REC      = 80.0


# ======================================================================
# Background cosmology
# ======================================================================

def compute_background():
    
    # Tabulate conformal time tau as a function of scale factor a

    a_arr   = np.logspace(-8, 0, 5000)
    H_arr   = np.sqrt(Omega_r / a_arr ** 4 + Omega_m / a_arr ** 3 + Omega_L) / H0_inv_Mpc
    dtau    = np.diff(a_arr) / (a_arr[:-1] ** 2 * H_arr[:-1])
    tau_arr = np.concatenate([[0.0], np.cumsum(dtau)])

    return {
        'a':        a_arr,
        'tau':      tau_arr,
        'a_of_tau': interp1d(tau_arr, a_arr, kind='cubic', fill_value='extrapolate'),
        'tau_of_a': interp1d(a_arr, tau_arr, kind='cubic', fill_value='extrapolate'),
    }


def x_e(a):

    # Free electron fraction from a simple tanh recombination model

    z = 1.0 / a - 1.0
    return 0.5 * (1.0 + np.tanh((z - Z_REC) / DZ_REC))


# ======================================================================
# Perturbation equations (sub-horizon, Newtonian gauge)
# ======================================================================

def solve_mode(k, c_s_seq, bg, a_init=1e-4, a_final=1.0):
    """
    Evolve a single Fourier mode k from a_init to a_final.

    Variables:
        y[0] = delta_c   (sequestered-baryon density contrast)
        y[1] = delta_b   (visible baryon density contrast)
        y[2] = v_c       (sequestered-baryon velocity, v = theta/k)
        y[3] = v_b       (visible baryon velocity)

    The gravitational potential Phi is obtained algebraically from the
    Poisson equation at each step (sub-horizon quasi-static
    approximation, valid for k >> aH). Radiation perturbations are
    neglected at the late times relevant to the matter transfer function.

    Parameters
    ----------
    k : float
        Comoving wavenumber in Mpc^-1.
    c_s_seq : float
        Sequestered-baryon sound speed in units of c (dimensionless).
    bg : dict
        Background cosmology tables from compute_background().
    """
    
    tau_init  = float(bg['tau_of_a'](a_init))
    tau_final = float(bg['tau_of_a'](a_final))

    def equations(tau, y):
        delta_c, delta_b, v_c, v_b = y

        a  = max(float(bg['a_of_tau'](tau)), 1e-8)
        aH = a * np.sqrt(Omega_r / a ** 4 + Omega_m / a ** 3 + Omega_L) / H0_inv_Mpc

        # Poisson equation: k^2 Phi = -(3/2)(aH)^2 (Omega_c delta_c + Omega_b delta_b)/a
        Phi = -1.5 * aH ** 2 * (Omega_c * delta_c + Omega_b * delta_b) / (a * k ** 2)

        # Thomson rate (used to set the tight-coupling/free-streaming boundary for baryons)
        kappa_dot = x_e(a) * n_e0_Mpc * sigma_T_Mpc / a ** 2

        # Sequestered-baryon equations (with Jeans pressure)
        ddelta_c = -k * v_c
        dv_c     = -aH * v_c + k * Phi + k * c_s_seq ** 2 * delta_c

        # Visible baryon equations:
        # include photon-baryon sound speed while tight-coupled, drop it after recombination
        R_b    = 0.75 * Omega_b / Omega_gamma * a
        c_s_b2 = k_B_eV * T_CMB / (a * m_p_eV * 3.0 * (1.0 + R_b))

        ddelta_b = -k * v_b
        if kappa_dot > aH:
            dv_b = -aH * v_b + k * Phi + k * c_s_b2 * delta_b
        else:
            dv_b = -aH * v_b + k * Phi

        return [ddelta_c, ddelta_b, dv_c, dv_b]

    # Adiabatic growing-mode initial conditions
    y0 = [1.0, 1.0, 0.0, 0.0]

    return solve_ivp(equations, [tau_init, tau_final], y0,
                     rtol=1e-8, atol=1e-12,
                     max_step=(tau_final - tau_init) / 500,
                     dense_output=True)


def compute_transfer_function(k_arr, c_s_seq, bg):
    """
    Matter transfer function T(k) for a given sequestered sound speed.

    Returns the total-matter transfer function (mass-weighted average of
    sequestered and visible baryon perturbations), normalised so that
    T(k_min) = 1.
    """
    T_k = np.zeros(len(k_arr))
    for i, k in enumerate(k_arr):
        try:
            sol = solve_mode(k, c_s_seq, bg)
            delta_c = sol.y[0, -1]
            delta_b = sol.y[1, -1]
            T_k[i] = abs((Omega_c * delta_c + Omega_b * delta_b) / Omega_m)
        except Exception:
            T_k[i] = 0.0

    if T_k[0] > 0:
        T_k /= T_k[0]
    return T_k


# ======================================================================
# Plot
# ======================================================================

def make_plot(k_arr, results, outfile_base='fig_transfer_function'):

    # Two-panel transfer function figure

    plt.rcParams.update({
        'font.family':    'serif',
        'font.size':      11,
        'axes.labelsize': 13,
        'mathtext.fontset': 'cm',
    })

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    colors = ['black', 'blue', 'green', 'orange', 'red']

    styles = ['-', ':', '-.', '--']
    widths = [1.5, 2.0, 1.5, 1.5]

    # Panel (a): T^2(k)
    for idx, (label, T_k) in enumerate(results.items()):
        #if idx < len(styles):
        #    ax1.loglog(k_arr, T_k ** 2, c='k', ls=styles[idx], lw=widths[idx], label=label)
        #else:
        #    ax1.loglog(k_arr, T_k ** 2, c='k', dashes=[3, 2, 1, 2, 1, 2, 1, 2], lw=2.0, label=label)
        if idx == 0:
            ax1.loglog(k_arr, T_k ** 2, c='k', dashes=[3, 2, 1, 2, 1, 2, 1, 2], lw=2.0, label=label)
        else:
            ax1.loglog(k_arr, T_k ** 2, c='k', ls=styles[idx-1], lw=widths[idx-1], label=label)

    ax1.axhline(0.5, color='k', ls=':',  lw=0.75, alpha=0.45)
    ax1.text(0.0015, 0.55, r'half-mode ($P/P_{\Lambda\rm CDM} = 1/2$)', fontsize=7, alpha=0.65)

    ax1.set_xlabel(r'$k$ [$h$/Mpc]', size=14)
    #ax1.set_ylabel(r'$T^2(k)$ (normalised)', size=14)
    ax1.set_ylabel(r'${D^2}_{\rm seq}/{D^2}_{\rm CDM}$' + ' ' + r'$at$' + ' ' + r'$z=0$', size=14)
    #ax1.set_title('(a) Matter transfer function', size=16)
    ax1.set_title('(a) Jeans suppression of the growth factor, normalised', size=13)
    ax1.legend(fontsize=10, loc='lower left', handlelength=5)
    ax1.set_xlim(0.001, 100)
    ax1.set_ylim(1e-6, 2)
    ax1.grid(True, alpha=0.2)
    ax1.axvspan(1, 100, alpha=0.1, color='grey')
    ax1.text(5, 1e-5, 'Lyman-' + r'$\alpha$' + '\nconstraint\nregion', size=10, c='k', alpha=0.7, ha='center')#, style='italic')

    # Panel (b): ratio to CDM
    T_cdm = results['CDM (T=0)']
    for idx, (label, T_k) in enumerate(results.items()):
        if label == 'CDM (T=0)': continue
        
        ax2.semilogx(k_arr, T_k / np.maximum(T_cdm, 1e-30), c='k', ls=styles[idx-1], lw=widths[idx-1], label=label)

    #ax2.axhline(1.0, c='k', dashes=[3, 2, 1, 2, 1, 2, 1, 2], lw=5.0, alpha=0.4)

    ax2.axhline(0.707, color='k', ls=':',  lw=0.75, alpha=0.45)
    ax2.text(0.0015, 0.715, r'half-mode (amplitude $1/\sqrt{2}$)', fontsize=7, alpha=0.65)

    ax2.set_xlabel(r'$k$ [$h$/Mpc]', size=14)
    ax2.set_ylabel(r'$D_{\rm seq}/D_{\rm CDM}$' + ' ' + r'$at$' + ' ' + r'$z=0$', size=14)
    ax2.set_title('(b) Ratio to CDM', size=13)
    ax2.legend(fontsize=10, loc='lower left', handlelength=5)
    ax2.set_xlim(0.001, 100)
    ax2.set_ylim(0, 1.5)
    ax2.grid(True, alpha=0.2)
    ax2.axvspan(1, 100, alpha=0.1, color='grey')
    ax2.text(5, 0.2, 'Lyman-' + r'$\alpha$' + '\nconstraint\nregion', size=10, c='k', alpha=0.7, ha='center')#, style='italic')

    plt.tight_layout()
    plt.savefig(outfile_base + '.pdf', dpi=300, bbox_inches='tight')
    plt.savefig(outfile_base + '.png', dpi=150, bbox_inches='tight')
    plt.close()


def report_half_mode_scales(k_arr, results):
    """Interpolated crossings. ratio = D_seq/D_CDM (amplitude).
    True half-mode (P/P_LCDM = 1/2) is amplitude = 1/sqrt(2);
    amplitude = 1/2 would be P = 1/4 (quarter-mode) -- not used."""
    T_cdm = results['CDM (T=0)']
    def crossing(ratio, level):
        below = np.where(ratio < level)[0]
        if len(below) == 0: return None
        j = below[0]
        if j == 0: return k_arr[0]
        k1, k2, r1, r2 = k_arr[j-1], k_arr[j], ratio[j-1], ratio[j]
        return k1 * (k2 / k1) ** ((r1 - level) / (r1 - r2))   # log-k interpolation
    print('\nHalf-mode scales (P/P_LCDM = 1/2, interpolated):')
    for label, T_k in results.items():
        if label == 'CDM (T=0)': continue
        ratio = T_k / np.maximum(T_cdm, 1e-30)
        kh = crossing(ratio, 1/np.sqrt(2))
        i50 = np.argmin(np.abs(k_arr - 50.0)); p50 = ratio[i50]**2
        print(f'  {label}: k_1/2 = ' + (f'{kh:.1f} h/Mpc' if kh else 'none in range')
              + f' | power suppression at k=50: {100*(1-p50):.1f}%')


# ======================================================================
# Main
# ======================================================================

def main():
    print('Computing background evolution...')
    bg = compute_background()

    # Wavenumbers (h/Mpc) and the corresponding Mpc^-1 array used by the
    # perturbation solver.
    k_arr = np.logspace(np.log10(0.001), np.log10(100), 80)
    k_Mpc = k_arr * h_hubble

    temperatures = [
        ('CDM (T=0)',    0),
        ('T=1 K',        1),
        ('T=10 K',      10),
        ('T=100 K',    100),
        ('T=1000 K',  1000),
    ]

    print(f'Computing transfer functions for {len(k_arr)} k modes...')
    results = {}
    for label, T_seq in temperatures:
        cs = 0.0 if T_seq == 0 else np.sqrt(k_B_eV * T_seq / m_p_eV)
        print(f'  {label}: c_s/c = {cs:.6e}')
        results[label] = compute_transfer_function(k_Mpc, cs, bg)

    make_plot(k_arr, results)
    print('\nSaved: fig_transfer_function.pdf, fig_transfer_function.png')

    report_half_mode_scales(k_arr, results)


if __name__ == '__main__':
    main()
