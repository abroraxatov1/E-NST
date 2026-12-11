# E-NST (Extended NST) – version 1.0

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25083451.svg)](https://doi.org/10.5281/zenodo.25083451)

DOI of version 1.0.0: https://doi.org/10.5281/zenodo.25083451 (all versions: https://doi.org/10.5281/zenodo.25083450).

Open reconstruction of the NST 3.0 nutrient-uptake model (Claassen school): transport of a solute to a root by diffusion and mass flow in a buffered soil,
Michaelis-Menten uptake at the root surface and root hairs as a steady-state sink; cylindrical and planar geometry. E-NST 1.0 is the code behind paper 1,
*Effects of Soil Potassium Buffering Representation on Rhizosphere Potassium Depletion and Plant Uptake* (R. Kuchenbuch, A. Akhatov, N. Claassen).

This is the **code and data archive** of E-NST 1.0 (GitHub, with a Zenodo DOI for each release). The program is frozen: the file `src/E-NST_1.0.py` is unchanged since 29 Nov 2026
(sha256 `a66a0d33eae7add36bb2d2e5a24d7acbe6f4d9e7a084cc583a46f629f18f281f`; `python scripts/check_freeze.py` checks it). Licence: MIT for the code, CC BY 4.0 for the digitised profiles in `data/` (see `data/LICENSE.md`). How to cite: see the section 'How to cite' below.

## How to cite
Akhatov, A., Kuchenbuch, R., & Claassen, N. (2026). *E-NST 1.0* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25083451
(DOI of all versions: https://doi.org/10.5281/zenodo.25083450; machine-readable form: `CITATION.cff`.)

## Contents
| folder / file | content |
|---|---|
| `src/E-NST_1.0.py` | the program (screen, command line, solver); Python 3.10+, numpy, scipy, matplotlib, tkinter. A Windows executable is attached to the GitHub release |
| `tests/` | `nst3_test_harness.py` (70 automatic checks), `gui_smoke_test*.py` (screen tests, need a display), `test_data_files.py` |
| `scripts/` | `run_paper1_packages.py` (runs P1, P2, P3, P5, P6 and evaluates them), `run_paper1_P4_revmod.py` (reverse modelling), `run_paper1_round2.py` (P4b, P7), `make_round2_tables.py`, `make_paper1_tables.py` (workbook, figures), `convergence_planar.py`, `check_freeze.py` (sha256 of all files), `enst_freeze_check.py` (freeze check of the program by R. Kuchenbuch, 27 Nov 2026), `export_profiles.py`, `verify_vs_nst3.py` (V1 to V8), `verify_planar_vs_cylinder.py` |
| `inputs_paper1/` | mother input v9 (4 Dec 2026), mother input v10 (8 Dec 2026) and the input files of the run packages P1 to P6, P3b (Hofbauer hairs), P7 (single cylindrical root) and the P4b runs (E-NST input format 1.0); P4 holds the inputs of the reverse-modelling runs |
| `results_paper1/` | run table per package (`P*_summary.csv`), workbook `E-NST_paper1_run_results.xlsx`, per-run time series, profiles and mass-balance lines (`P*/series/`), P4 fits, convergence, figures |
| `data/` | (CC BY 4.0) digitised K depletion profiles of oilseed rape, three K levels (low, untreated, high): day 7 NH4OAc and HCl, day 4 NH4OAc; `nst3/` NST 3.0 printouts of Norbert Claassen (Sets 1 to 3) used for the verification |
| `examples/` | five example input files |
| `docs/` | `METHODS_numerics.md`, `INPUT_FORMAT.md`, `HELP.md`, verification report V1 to V8, input table, decision note on the root-hair input |
| `results/verification/` | V1 to V8 against NST 3.0, planar against the 73 cm cylinder, test report |
| `MANIFEST.sha256`, `VERSION`, `CHANGELOG.md` | sha256 of all files, version, change list |

## Quick start
```
python src/E-NST_1.0.py                                  # screen
python src/E-NST_1.0.py --run examples/planar_untreated_NH4OAc_measured_points_a3.1_start3.json   # one run, writes CSV files and a mass-balance line
python tests/nst3_test_harness.py src/E-NST_1.0.py       # 70 automatic checks
python scripts/check_freeze.py                           # sha256 of all files are identical to the frozen state
python scripts/enst_freeze_check.py src/E-NST_1.0.py    # freeze items of the program: mass balance, saved output days, condition at r1, no C0, no potato (about 30 s)
```

## Repeat the runs of paper 1 (command line, about 15 minutes)
```
python scripts/run_paper1_packages.py                    # P1, P2, P3, P5, P6 (219 runs; resumable, run it again after a stop)
python scripts/run_paper1_P4_revmod.py                   # P4 reverse modelling (fits and runs)
python scripts/make_paper1_tables.py                     # workbook, differences to P1, figures
python scripts/convergence_planar.py                     # convergence of the planar runs
# second round (mother input v10): P3b (Hofbauer hairs), P4b (single-pair reverse modelling at 60 h and profile runs at 48 and 60 h), P7 (single cylindrical root)
python scripts/run_paper1_packages.py P3b_hofbauer
python scripts/run_paper1_round2.py
python scripts/make_round2_tables.py
python scripts/export_profiles.py                        # simulated profiles at 4 and 7 DAP as CSV (results_paper1/profiles_csv/)
```
Single input file: `python src/E-NST_1.0.py --run inputs_paper1/P1_main/main_untreated_NH4OAc_freundlich_a3.1_start3.json`.
Plant uptake of the model is compared with the measured increment from 4 to 7 DAP (low -1.3, untreated 13.4, high 65.2 umol per vessel). Uptake is given per cm2 of plane in the program
output and per vessel (13.85 cm2) in the tables. The `--run` text 'per cm2 root surface' means per cm2 of plane in planar runs.

## Rules of the input
Inputs are measured values or values taken unchanged from a stated source; intermediate quantities (f, b, De, r1, root radius, hair half distances, Imax per surface) are calculated by the program.
Units are fixed: umol, cm, s; durations in days; c per cm3 of soil, cl per cm3 of soil solution. See `docs/INPUT_FORMAT.md`.

## Sources of the data
Measured profiles and plant uptake: Kuchenbuch (1983), thesis, Fig. 19, and Kuchenbuch and Jungk (1984), digitised by R. Kuchenbuch (CC BY 4.0, please cite these sources). Uptake kinetics: Meyer (1993). Root hairs: Foehse et al. (1991). Scans of the thesis are not part of this archive.

## Authors
Abror Akhatov (maintainer), Rolf Kuchenbuch, Norbert Claassen.

## Known text issue
The `--run` output of the frozen program labels the uptake of planar runs 'per cm2 root surface'. It is per cm2 of plane. The label is not changed in 1.0.0 (frozen file) and will be corrected in a later version.
