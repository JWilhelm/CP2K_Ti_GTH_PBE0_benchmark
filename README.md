# Benchmark of the new Ti pseudopotential GTH-PBE0-q12 and its basis sets in CP2K

All inputs, outputs, scripts and tables behind the pull request https://github.com/cp2k/cp2k/pull/7467. It replaces the pseudopotential `GTH-PBE0-q12` of Ti (12 valence electrons) in `data/POTENTIAL_UZH_2026.2` and the contraction coefficients of four Ti basis sets: TZVP- and TZV2P-MOLOPT-PBE0-GTH-q12 (`data/BASIS_MOLOPT_UZH_2026.2`) and ccGRB-T-q12, ccGRB-Q-q12 (`data/BASIS_ccGRB_UZH`).

![Errors of PBE0 lattice constants and band gaps](figures/fig_ti_lattice_constants_and_gaps.png)

Errors against all-electron calculations, all with PBE0. (a) Lattice constants: averages over TiO₂ (rutile, anatase), CaTiO₃, MgTiO₃ and TiS₂; points: the single crystals; a at fixed cell shape. (b) Band gaps with aug-TZVP-MOLOPT-GTH tier 2, which is not changed. All values, also for the other basis sets: `crystals.csv`. For DZVP-MOLOPT-PBE0-GTH and ccGRB-D, the old contractions give better lattice constants with the new pseudopotential, so the pull request does not change them.

Names in this repository:

- `GTH-PBE0` is the old Ti pseudopotential,
- `GTH-PBE0-new` is the new one (in the pull request `GTH-PBE0-q12`; in the inputs `GTH-aug_10`, file `data/POTENTIAL_NEW`),
- `GTH-PBE` is the pseudopotential made for PBE, for comparison,
- a basis set with `-new` at the end has the new Ti contraction (in the inputs `NEW-...`, file `data/BASIS_NEW`); in the pull request it has the old name (only the four sets named above),
- a basis set with `-optimised` at the end has Ti exponents and contractions optimised on molecules (in the inputs `OPT-...`, file `data/BASIS_OPTIMISED`); it is not in the pull request.

## The potential and the basis sets belong together

The present Ti contractions of the six basis sets were made for the old pseudopotential and do not fit an accurate one. With the new pseudopotential and the old TZV2P-MOLOPT-PBE0-GTH the PBE lattice constant of rutile would be 1.5 % too small. The basis sets TZV2P-MOLOPT-PBE-GTH, TZV2P-MOLOPT-SR-GTH and aug-TZVP-MOLOPT-GTH, which were made for `GTH-PBE`, work with the new pseudopotential without a change.

Mean absolute error of the PBE lattice constants of the five crystals in % (all values: `lattice_constants_PBE_all_basis_sets.csv`):

| Ti basis set | old pseudopotential, present basis set | new pseudopotential, present basis set | new pseudopotential, new basis set |
|---|---|---|---|
| DZVP-MOLOPT-PBE0-GTH | 0.91 | 0.34 | 0.45 |
| TZVP-MOLOPT-PBE0-GTH | 0.65 | 0.41 | 0.16 |
| TZV2P-MOLOPT-PBE0-GTH | 0.58 | 0.88 | 0.11 |
| ccGRB-D | 0.83 | 0.18 | 0.28 |
| ccGRB-T | 0.68 | 0.22 | 0.17 |
| ccGRB-Q | 0.54 | 1.12 | 0.09 |
| TZV2P-MOLOPT-PBE-GTH | 0.15 | 0.06 | not changed |
| TZV2P-MOLOPT-SR-GTH | 0.59 | 0.06 | not changed |
| aug-TZVP-MOLOPT-GTH-tier-1 | 0.31 | 0.12 | not changed |

The names of the ccGRB basis sets contain no functional, so they are also used with `GTH-PBE`. With `GTH-PBE`, the mean absolute errors with the old and the new contractions are 0.37 and 0.24 % (ccGRB-D), 0.21 and 0.22 % (ccGRB-T), 0.56 and 0.10 % (ccGRB-Q).

## Tests

The tests follow the UZH protocol (H. Mirhosseini, T. M. A. Müller, M. Krack, T. D. Kühne, J. Hutter, J. Chem. Phys. 165, 104103 (2026), arXiv:2606.11064, data: https://github.com/DCM-Uni-Paderborn/UZH-protocol). The list of tests was fixed before the first run; every case is in the tables.

| Folder | Test | All-electron reference |
|---|---|---|
| `atoms` | PBE0 levels and total-energy differences of the Ti atom and its ions, 17 configurations, free and confined | CP2K ATOM code, DKH3 |
| `elements` | Ti in the fcc, bcc, simple cubic and diamond structure, PBE, seven volumes from 94 to 106 % | published average of FLEUR and WIEN2k (github.com/aiidateam/acwf-verification-scripts) |
| `molecules` | all eight Ti molecules of the UZH protocol: metal-ligand bond length, stretching frequency, HOMO-LUMO gap, PBE0, nine distances each | PySCF, scalar-relativistic (spin-free X2C), uncontracted def2-QZVPP |
| `crystals` | TiO₂ (rutile, anatase), CaTiO₃, MgTiO₃, TiS₂: lattice constants (five each) and band gaps, PBE and PBE0, with the converged basis set `large` and with contracted basis sets | CP2K GAPW, X2C |

### Atom (root mean square errors in meV; configurations of the fit / configurations that were not fitted)

| | old | GTH-PBE | new |
|---|---|---|---|
| 3s, 3p | 149 / 162 | 45 / 74 | 14 / 17 |
| occupied valence levels | 153 / 177 | 41 / 45 | 6 / 6 |
| empty levels | 296 / 311 | 107 / 112 | 21 / 20 |
| total-energy differences | 191 / 245 | 87 / 83 | 7 / 8 |

### Elements (ε of the UZH protocol, PBE)

| | fcc | bcc | simple cubic | diamond |
|---|---|---|---|---|
| old | 0.90 | 0.86 | 0.89 | 0.74 |
| GTH-PBE | 0.13 | 0.13 | 0.17 | 0.09 |
| new | 0.04 | 0.08 | 0.16 | 0.30 |

### Molecules (mean absolute errors of the eight molecules, PBE0; every molecule: `molecules.csv`)

| | bond length (mÅ) | stretching frequency (%) | HOMO-LUMO gap (meV) |
|---|---|---|---|
| old | 12.6 | 0.76 | 38 |
| GTH-PBE | 3.0 | 0.12 | 20 |
| new | 1.9 | 0.08 | 21 |

Only Ti has a pseudopotential; the other atoms are treated with all electrons. TiO is calculated with fixed occupations of the irreducible representations; without them the SCF changes between electronic states along the distance scan.

### Crystals

Mean absolute errors of the five crystals with PBE0 (lattice constant in mÅ / band gap in meV):

| Ti basis set | old | new |
|---|---|---|
| `large` (converged) | 23.5 / 24 | 3.5 / 13 |
| TZV2P-MOLOPT-PBE0-GTH | 26.6 / 23 | 5.1 / 17 |
| aug-TZVP-MOLOPT-GTH tier 1 (basis set not changed) | 8.9 / 61 | 3.1 / 7 |
| aug-TZVP-MOLOPT-GTH tier 2 (basis set not changed) | not calculated / 53 | not calculated / 9 |

`crystals.csv` lists every crystal, functional, basis set and pseudopotential. A lattice constant is the minimum of a cubic polynomial through five energies.

### Basis sets optimised on molecules

As a second way, exponents and contractions of the three Ti basis sets DZVP-, TZVP- and TZV2P-MOLOPT-PBE0-GTH were optimised with OPTIMIZE_BASIS on molecules, for the new pseudopotential (`scripts/basis_training.py`, `scripts/optimise_basis.sh`). Mean absolute errors of the PBE0 lattice constants in mÅ, all with the new pseudopotential:

| Ti basis set | old basis set | new contractions | optimised on molecules |
|---|---|---|---|
| DZVP-MOLOPT-PBE0-GTH | 11.4 | 20.9 | 15.8 |
| TZVP-MOLOPT-PBE0-GTH | 13.4 | 7.3 | 7.3 |
| TZV2P-MOLOPT-PBE0-GTH | 33.4 | 5.1 | 6.2 |

The optimised sets are not better than the new contractions, so the pull request contains the new contractions (TZVP, TZV2P), which keep the old exponents, and the old DZVP set.

### Plane-wave cutoff

`crystals/plane_wave_cutoff`: PBE lattice constant of CaTiO₃ with TZV2P-MOLOPT-PBE0-GTH, relative to 3.84 Å, in %. The old and the new pseudopotential need the same cutoff.

| CUTOFF (Ry) | 300 | 400 | 500 | 600 | 800 | 1200 |
|---|---|---|---|---|---|---|
| old | 1.70 | 1.77 | 1.75 | 1.74 | 1.74 | 1.74 |
| new | 1.10 | 1.31 | 1.23 | 1.22 | 1.22 | 1.22 |

## Results that do not favour the new pseudopotential

- PBE0 band gaps with TZV2P-MOLOPT-PBE0-GTH: about as accurate as before (mean absolute error 17 meV, before 23 meV); larger errors for TiS₂ (+30 meV, before -23 meV).
- Ti in the diamond structure: ε = 0.30, with `GTH-PBE` 0.09 (old pseudopotential 0.74).
- TiF₃ molecule: HOMO-LUMO gap 101 meV too large, with `GTH-PBE` 99 meV, with the old pseudopotential 88 meV. TiF₄, TiCl₄, TiH₄ and TiS₂ have larger gap errors than with `GTH-PBE` (by 3 to 10 meV), but the bonds of all eight molecules are more accurate.
- DZVP-MOLOPT-PBE0-GTH and ccGRB-D: with the new pseudopotential, the old contraction gives a smaller mean error of the lattice constants than the new one (0.34 and 0.18 % against 0.45 and 0.28 %). The old contractions make the lattice constants too small and the small basis sets make them too large; the two errors partly cancel. The new contractions of all six sets are made in the same way, so that the errors decrease from DZVP to TZV2P and from ccGRB-D to ccGRB-Q.
- aug-TZVP-MOLOPT-GTH tier 1 for TiS₂: error of the PBE lattice constant -0.30 % (old pseudopotential -0.29 %).

## All-electron energies of CaTiO₃ and the quadrature grid

The first all-electron PBE0 energies of CaTiO₃ did not lie on a smooth curve (`crystals/CaTiO3/all-electron_coarse_grid_...`): up to 18 meV off a cubic polynomial. The cause was the uniform integration grid of the RI-RS fit, whose number of points changes with the lattice constant. With `EPS_FILTER 1.0E-12` in `&HF &RI_RS` (default 1.0E-8) the grid is fine enough: the energies are within 0.3 meV of the polynomial. All all-electron PBE0 values of this repository use this setting.

## How the potential and the basis sets were made

`scripts/fit.py` fits all parameters of the pseudopotential to all-electron PBE0 levels and total-energy differences of the atom and its ions. An additional term keeps the energy that the atom loses with the basis set aug-TZVP-MOLOPT-GTH small, so that this basis set, which stays unchanged in CP2K, works with the new pseudopotential. Several fits with a different strength of this term were compared; `atoms/check_*.log` contains the atomic errors of all of them (names such as `aug_3`, `three_10`), and `aug_10` was chosen.

`scripts/new_contractions.py` makes the contractions: exponents, number of functions and polarisation functions stay; the first functions of s, p and d are natural orbitals of the pseudo atom, the others the remaining part of the old functions. This is done for each basis set separately; the second p contraction of DZVP-MOLOPT-PBE0-GTH therefore differs from those of TZVP- and TZV2P-MOLOPT-PBE0-GTH. The new sets are not more linearly dependent than the old ones except ccGRB-Q in rutile (condition number of the overlap matrix 5.9E6, old 1.9E6; TZV2P-MOLOPT-PBE0-GTH 3.7E4, old 1.8E6).

The all-electron basis sets of the crystals (`QZ-AE-RADII`, for TiS₂ `QZ-DIFFUSE`) belong to a manuscript in preparation and are not included yet; their exponents and coefficients were taken out of the outputs. Everything else in the outputs is unchanged. Paths and names of users in the inputs and outputs were replaced by `/scratch/...`.
