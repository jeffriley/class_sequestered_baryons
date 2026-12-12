# Sequestered Baryons: CLASS Modification

This directory contains the input files, run scripts, and reproducibility
materials for the Boltzmann-code computations in:

Dark matter as geometrically sequestered baryons: Effective electromagnetic disconnection in throat spacetimes.
Riley, J. (2026), arXiv:XXXX.XXXXX

The repository as a whole is a modified copy of CLASS (Cosmic Linear Anisotropy Solving System; Lesgourgues et al.,
https://github.com/lesgourg/class_public).

The following source and header files were modified:

source/input.c
source/perturbations.c

include/background.h
include/precisions.h
include/common.h

The Makefile was also modified slightly.


This directory (`sequestered_baryons/`) contains everything specific to the paper: parameter files, run scripts,
and a description of the experimental matrix used to produce the associated figures in the paper and its
Technical Supplement.


## Overview of the modification

The standard CLASS Interacting Dark Matter (IDM) module is repurposed to represent sequestered baryons — ordinary
baryonic matter dynamically indistinguishable from CDM on large scales but supporting a small-scale Jeans cutoff
from residual thermal pressure. The new input parameters are:

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `cs2_seq` | double | 0 | Sequestered-baryon sound speed squared (dimensionless, c=1 units) |
| `cs2_adiabatic_scaling` | yes/no | no | Evolve `cs2(a) = cs2_seq / a^2` (adiabatically cooling gas, hotter in the past), capped at c^2/3 at the relativistic threshold |
| `cs2_thermal_history` | yes/no | no | Evolve `cs2(a)` from the Compton-coupled Scenario-A electron-temperature history instead of a constant |
| `f_T` | double | — | Sequestered photon-bath temperature ratio `T_seq,γ = f_T · T_CMB(z)` (used with `cs2_thermal_history = yes`) |
| `z_dec_seq` | double | — | Redshift at which the sequestered gas decouples from its own photon bath (used with `cs2_thermal_history = yes`) |
| `f_bi` | double | 0 | Amplitude of the uncorrelated baryon-isocurvature (BI) mode, used with CLASS `ic = ad,bi`; primordial `beta_iso = f_bi^2 / (1 + f_bi^2)` |
| `n_bi` | double | — | Spectral index of the BI mode |
| `alpha_bi` | double | 0 | AD–BI cross-correlation (0 = uncorrelated) |

When `cs2_seq > 0`, the sequestered fluid is evolved with the specified sound speed instead of the default IDM
thermodynamics.
When `cs2_seq = 0` (default), the modification is inert and CLASS reverts to its unmodified behaviour. Setting
`f_idm = 1` routes all of the dark matter density through the modified module; setting `f_idm = 0` bypasses it
entirely.

The temperature-to-sound-speed mapping is

    cs2_seq = k_B * T_seq / (m_p * c^2)
            ≈ 9.18e-14 * T_seq[K]   (dimensionless)

so e.g. `T_seq = 100 K` corresponds to `cs2_seq = 9.18e-12`.


## Directory contents
```
sequestered_baryons/
├── README.md                                       ← this file
├── ini/
│   ├── 01_lcdm_baseline.ini                        ← f_idm=0, cs2_seq=0, z_pk = 0
│   ├── 01_lcdm_baseline_cooling.ini                ← as 01, cooling-branch baseline
│   ├── 02_lcdm_idm_zero_pressure_z0_3_5.ini        ← f_idm=1, cs2_seq=0, z_pk = 0, 3, 5
│   ├── 02_lcdm_idm_zero_pressure_z0_3_5_cooling.ini← as 02, cooling-branch baseline
│   ├── 03_seq_T10K_z0_3_5.ini                      ← f_idm=1, cs2_seq=9.18e-13, z_pk = 0, 3, 5
│   ├── 03_seq_T10K_z0_3_5_cooling.ini              ← as 03, cs2_adiabatic_scaling=yes
│   ├── 04_seq_T100K_z0_3_5.ini                     ← f_idm=1, cs2_seq=9.18e-12, z_pk = 0, 3, 5
│   ├── 04_seq_T100K_z0_3_5_cooling.ini             ← as 04, cs2_adiabatic_scaling=yes
│   ├── 05_seq_T1000K_z0_3_5.ini                    ← f_idm=1, cs2_seq=9.18e-11, z_pk = 0, 3, 5
│   ├── 05_seq_T1000K_z0_3_5_cooling.ini            ← as 05, cs2_adiabatic_scaling=yes
│   ├── 06_thermal_f_T_0_39_z0_3_5.ini              ← cs2_thermal_history=yes, f_T=0.39, z_dec_seq=850
│   ├── 07_thermal_f_T_0_10_z0_3_5.ini              ← cs2_thermal_history=yes, f_T=0.10, z_dec_seq=7500
│   ├── 08_isocurvature_planck_saturation.ini       ← ic=ad,bi, f_bi=0.1987 (beta_iso=0.038)
│   ├── 09_isocurvature_intermediate.ini            ← ic=ad,bi, f_bi=0.0316 (beta_iso=1e-3)
│   ├── 10_isocurvature_predicted.ini               ← ic=ad,bi, f_bi=0.00316 (beta_iso=1e-5)
│   └── 11_isocurvature_ScenarioA.ini               ← as 10, plus cs2_thermal_history=yes, f_T=0.39
├── python/
│   ├── make_class_figure.py                        ← main-text Fig. 2 (six-panel constant-sound-speed CMB/P(k) figure)
│   ├── make_class_thermal_figure.py                ← Supplement Fig. S1 (Scenario-A thermal-history runs 06-07 vs references)
│   ├── make_class_isocurvature_figure_corrected.py ← Supplement Fig. S2 (isocurvature runs 08-11)
│   ├── fig_transfer_function_corrected.py          ← Supplement Fig. S3 and the quasi-static growth-equation verification of the CLASS half-modes (Table S1)
├── scripts/
│   ├── run_all.sh                                  ← runs all 16 .ini files in sequence
└── output/                                         ← created by run_all.sh; CLASS outputs are created here
```


## Experimental matrix

The 16 runs form five groups: two validation runs, the constant-sound-speed production runs, their
adiabatic-cooling variants, the Scenario-A thermal-history runs, and the isocurvature validation runs.

### Validation runs

| # | f_idm | cs2_seq | Purpose |
|---|---|---|---|
| 01 | 0.0 | 0 | Pure ΛCDM. Bypasses the IDM module entirely; tests that the patches do not break the standard CLASS code path. |
| 02 | 1.0 | 0 | ΛCDM via the IDM module with zero pressure. Exercises the modified code path with the modification set to be physically inert; tests that IDM-with-zero-pressure is mathematically equivalent to standard CDM. |

Both runs should reproduce the standard ΛCDM C_ℓ and P(k) to CLASS precision (~10⁻⁴). Passing both checks gives full
coverage: run 01 catches breakage in unmodified code paths, run 02 catches breakage in the modified code path's degenerate
limit.

### Constant sound speed (no adiabatic cooling)

| # | f_idm | cs2_seq | T_seq | Notes |
|---|---|---|---|---|
| 03 | 1.0 | 9.18e-13 | 10 K | Deep sub-Lyman-α regime: P(k=10)/P_CDM > 0.9999 at z=3. |
| 04 | 1.0 | 9.18e-12 | 100 K | Benchmark Lyman-α case: P(k=10)/P_CDM ~ 0.996 at z=3. |
| 05 | 1.0 | 9.18e-11 | 1000 K | Stress test: above the Lyman-α benchmark; CMB residuals still <0.0003%. |

These runs (with 01 and 02 as references) produce the main-text CMB and matter-power figure.

### Adiabatic-cooling variants (01_cooling – 05_cooling)

Each of runs 01–05 has a `*_cooling.ini` variant with `cs2_adiabatic_scaling = yes`: the sound speed evolves as
`cs2(a) = cs2_seq / a^2` (capped at c^2/3 at the relativistic threshold), describing a sector at temperature T_0
today that was hotter in the past (T ∝ a^-2). In runs 01_cooling and 02_cooling the flag is physically inert
(cs2_seq = 0) and they serve as the cooling-branch baselines.

These runs support the Supplement's constant-sound-speed discussion (Sec. S2): this warm-today/hot-in-the-past
branch is excluded at every tested temperature, with half-mode scales of 1.2, 0.47 and 0.19 h/Mpc for
T_0 = 10, 100 and 1000 K, and CMB residuals up to ~2% at high multipole.

### Scenario-A thermal-history runs (06, 07)

| # | f_T | z_dec_seq | Notes |
|---|---|---|---|
| 06 | 0.39 | 850 | Top of the bracket domain, T_seq,γ = 0.39 · T_CMB(z). |
| 07 | 0.10 | 7500 | Cooler bath; earlier decoupling. |

With `cs2_thermal_history = yes`, the sound speed follows the Compton-coupled Scenario-A electron-temperature
history `cs2(a) = k_B T_e_seq(a) / (m_p c^2)` instead of a constant. These runs produce the Supplement's
thermal-history figure (Fig. S1): CMB TT residuals relative to ΛCDM are below the 5e-5 numerical precision floor
of the modified code at all multipoles ℓ ≤ 2500 for both runs, and the matter-power deviations lie below both
plotted constant-temperature references at every computed wavenumber and redshift.

### Isocurvature runs (08 – 11)

Uncorrelated baryon-isocurvature initial conditions (CLASS `ic = ad,bi`, `alpha_bi = 0`), imposed on the
visible-baryon component as a numerically convenient proxy (see the Supplement, Sec. S3, for the physical
interpretation in the pocket completion).

| # | f_bi | beta_iso | Notes |
|---|---|---|---|
| 08 | 0.1987 | 0.038 | Planck-saturating amplitude (95% CL). |
| 09 | 0.0316 | 1e-3 | Intermediate amplitude. |
| 10 | 0.00316 | 1e-5 | Precision-floor anchor. |
| 11 | 0.00316 | 1e-5 | As 10, combined with the Scenario-A thermal history of run 06 (f_T=0.39, z_dec_seq=850). |

These runs produce the Supplement's isocurvature figure (Fig. S2). Expected validation outputs (Supplement,
Sec. S3): the adiabatic C_ℓ spectrum is bit-identical across runs 08–10; the BI-mode spectra are parallel curves
separated by the exact f_bi² ratios (0.1987/0.0316)² = 39.5386 and (0.1987/0.00316)² = 3953.86 at every
multipole; the maximum low-ℓ TT residual falls from 0.39% (08) through 9.8e-5 (09) to 9.8e-7 (10); and run 11
reproduces run 10's AD spectra to within 3e-6 and its BI spectra to within 2e-5 fractionally at all ℓ ≤ 2500.

Note that the isocurvature runs use HyRec recombination, halofit, and a massive-neutrino configuration
(N_ur = 2.0328, N_ncdm = 1, m_ncdm = 0.06 eV) as set in the `.ini` files.

## Reproduction quick start

Build CLASS as usual (from the CLASS root directory), then from the `sequestered_baryons` directory (this directory), run:
```bash
bash ./scripts/run_all.sh
python ./python/make_class_figure.py
python ./python/make_class_thermal_figure.py
python ./python/make_class_isocurvature_figure_corrected.py
python ./python/fig_transfer_function_corrected.py
```

The `run_all.sh` script runs all 16 input files; outputs are written to `sequestered_baryons/output/` with filenames keyed
to the `root` parameter in each `.ini`.
The four python scripts then generate, respectively, main-text Fig. 2, Supplement Fig. S1, Supplement Fig. S2, and
Supplement Fig. S3 (with the quasi-static verification of Table S1) from those outputs.

Each CLASS run takes no longer than a couple of minutes on a modern laptop.

## Validation criterion

After running all runs, verify the validation criterion by comparing runs 01 and 02 against each other and against any
reference ΛCDM spectrum (e.g., a stock CLASS run). The relative difference

    max_ℓ |C_ℓ(02) - C_ℓ(01)| / C_ℓ(01)

should be below 10⁻⁴ at all multipoles in the Planck range (2 ≤ ℓ ≤ 2500). If this is not the case, something has gone wrong
with the modification or the build.

The isocurvature and thermal-history runs carry their own expected outputs, listed with their run groups above.

## CLASS version and base commit

This repository is based on CLASS version 3.3.4, pulled from https://github.com/lesgourg/class_public on 2026-04-07.

To check the version of the CLASS source you are using:
```bash
grep _VERSION_ include/common.h
git log -1 --format="%H"
```

## Cosmological parameters

All runs use the Planck 2018 best-fit cosmological parameters (TT,TE,EE+lowE+lensing) from Planck Collaboration VI (2018):

- H₀ = 67.36 km/s/Mpc
- Ω_b h² = 0.02237
- Ω_cdm h² = 0.1200  (= total dark matter density; replaced by IDM when f_idm = 1)
- A_s = 2.100e-9
- n_s = 0.9649
- τ_reio = 0.0544

These values are set explicitly in each `.ini` file.

## Citation

If you use this code or these inputs in published work, please cite both
the original CLASS paper:
```bibtex
@article{Lesgourgues2011,
  author  = {Lesgourgues, Julien},
  title   = {The Cosmic Linear Anisotropy Solving System (CLASS) I: overview},
  journal = {arXiv preprint},
  year    = {2011},
  eprint  = {1104.2932},
  archivePrefix = {arXiv},
}
```

and the paper for which this modification was developed:
```bibtex
@article{Riley2026b,
  author  = {Riley, Jeff},
  title   = {Dark matter as geometrically sequestered baryons: Effective electromagnetic disconnection in throat spacetimes},
  journal = {arXiv preprint},
  year    = {2026},
  eprint  = {XXXX.XXXXX},
  archivePrefix = {arXiv},
  primaryClass  = {astro-ph.CO},
}
```

## Contact

Jeff Riley (jeff.riley@monash.edu)
School of Physics and Astronomy, Monash University
OzGrav, ARC Centre of Excellence for Gravitational Wave Discovery