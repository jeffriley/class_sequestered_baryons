# Sequestered Baryons: CLASS Modification

This directory contains the input files, run scripts, and reproducibility
materials for the Boltzmann-code computations in:

Dark matter as geometrically sequestered baryons: Effective electromagnetic disconnection in throat spacetimes.
Riley, J. (2026), arXiv:XXXX.XXXXX

The repository as a whole is a modified copy of CLASS (Cosmic Linear Anisotropy Solving System; Lesgourgues et al.,
https://github.com/lesgourg/class_public).

The following source and geadet files were modified:

source/input.c
source/perturbations.c

include/background.h
include/precisions.h
include/common.h


This directory (`sequestered_baryons/`) contains everything specific to the paper: parameter files, run scripts,
and a description of the experimental matrix used to produce the associated figure in the paper.


## Overview of the modification

The standard CLASS Interacting Dark Matter (IDM) module is repurposed to represent sequestered baryons — ordinary
baryonic matter dynamically indistinguishable from CDM on large scales but supporting a small-scale Jeans cutoff
from residual thermal pressure. A single new input parameter controls the modification:

| Parameter | Type | Default | Meaning |
|---|---|---|---|
| `cs2_seq` | double | 0 | Sequestered-baryon sound speed squared (dimensionless, c=1 units) |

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
├── README.md                                   ← this file
├── ini/
│   ├── 01_lcdm_baseline.ini                    ← f_idm=0, cs2_seq=0, z_pk = 0
│   ├── 02_lcdm_idm_zero_pressure_z0_3_5.ini    ← f_idm=1, cs2_seq=0, z_pk - 0, 3, 5
│   ├── 03_seq_T10K_z0_3_5.ini                  ← f_idm=1, cs2_seq=9.18e-13, z_pk - 0, 3, 5
│   ├── 04_seq_T100K_z0_3_5.ini                 ← f_idm=1, cs2_seq=9.18e-12, z_pk - 0, 3, 5
│   └── 05_seq_T1000K_z0_3_5.ini                ← f_idm=1, cs2_seq=9.18e-11, z_pk - 0, 3, 5
├── python/
│   ├── make_class_figure.py                    ← produces the figure for the paper from the CLASS output files
├── scripts/
│   ├── run_all.sh                              ← runs all 5 .ini files in sequence
└── output/                                     ← created by run_all.sh; CLASS outputs are created here
```


## Experimental matrix

The 5 runs form three groups, designed to validate the modification and then exercise it across a temperature range
that brackets the observationally interesting regime.

### Validation runs

| # | f_idm | cs2_seq | Purpose |
|---|---|---|---|
| 01 | 0.0 | 0 | Pure ΛCDM. Bypasses the IDM module entirely; tests that the patches do not break the standard CLASS code path. |
| 02 | 1.0 | 0 | ΛCDM via the IDM module with zero pressure. Exercises the modified code path with the modification set to be
physically inert; tests that IDM-with-zero-pressure is mathematically equivalent to standard CDM. |

Both runs should reproduce the standard ΛCDM C_ℓ and P(k) to CLASS precision (~10⁻⁴). Passing both checks gives full
coverage: run 01 catches breakage in unmodified code paths, run 02 catches breakage in the modified code path's degenerate
limit.

### Constant sound speed (no adiabatic cooling)

| # | f_idm | cs2_seq | T_seq | Notes |
|---|---|---|---|---|
| 03 | 1.0 | 9.18e-13 | 10 K | Deep sub-Lyman-α regime: P(k=10)/P_CDM > 0.9999 at z=3. |
| 04 | 1.0 | 9.18e-12 | 100 K | Binding Lyman-α case: P(k=10)/P_CDM ~ 0.996 at z=3. |
| 05 | 1.0 | 9.18e-11 | 1000 K | Stress test: above the Lyman-α limit; CMB residuals still <0.0003%. |

## Reproduction quick start

Build CLASS as usual (from the CLASS root directory), then from the `sequestered_baryons` directory (this directory), run:
```bash
bash ./scripts/run_all.sh
python ./python/make_class_figure.py
```

The `run_all.sh` script runs all 5 input files; outputs are written to `sequestered_baryons/output/` with filenames keyed
to the `root` parameter in each `.ini`. 
The `python` command runs the python script `make_class_figure.py` to generate the associated figure from the paper.

All CLASS runs should take no longer tha a couple of minutes on a modern laptop.

## Validation criterion

After running all runs, verify the validation criterion by comparing runs 01 and 02 against each other and against any
reference ΛCDM spectrum (e.g., a stock CLASS run). The relative difference

    max_ℓ |C_ℓ(02) - C_ℓ(01)| / C_ℓ(01)

should be below 10⁻⁴ at all multipoles in the Planck range (2 ≤ ℓ ≤ 2500). If this is not the case, something has gone wrong
with the modification or the build.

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

