# Change log

## 1.0.0 code and data archive (Dec 2026)
- Program unchanged: `src/E-NST_1.0.py` is the file formerly called `NST-3_v4.0_mb-candidate.py`, only renamed (sha256 a66a0d33eae7add36bb2d2e5a24d7acbe6f4d9e7a084cc583a46f629f18f281f; all 70 checks pass again on the renamed file).
- Added: MIT licence, CITATION.cff, `inputs_paper1/` (mother input v9 and the run packages P1 to P6 of 4 Dec 2026), `results_paper1/` (run table, workbook, figures, per-run series and mass-balance lines), scripts `run_paper1_packages.py`, `run_paper1_P4_revmod.py`, `make_paper1_tables.py`, `convergence_planar.py`, `check_freeze.py`, `docs/INPUT_FORMAT.md`, `docs/Decision_2026-12-03_root-hair-input-midpoint.md`.
- Added (10 Dec): `scripts/enst_freeze_check.py` (freeze check by R. Kuchenbuch; passes on `src/E-NST_1.0.py`), `scripts/export_profiles.py`, `results_paper1/profiles_csv/` (simulated profiles at 4 and 7 DAP: P1, P2 start 2 and 2.5, P4 extended range), data licence CC BY 4.0 (`data/LICENSE.md`).
- Added (10 Dec, second round, mother input v10): inputs and results of P3b (6 runs), P4b (2 fits at 60 h, 4 profile runs), P7 (18 runs, single cylindrical root), `scripts/run_paper1_round2.py`, `scripts/make_round2_tables.py`, `results_paper1/E-NST_round2_run_results.xlsx`, `results_paper1/massflow_check_planar.csv`. Observation recorded: in planar runs the reported `cum_massflow` is v0 C0 A_r/A_p, so the reported mass-flow share is A_r/A_p times too high (uptake and mass balance not affected; program unchanged).
- DOI of release v1.0.0 (Zenodo): 10.5281/zenodo.25083451; all versions: 10.5281/zenodo.25083450. CITATION.cff and README.md carry the DOI from 11 Dec 2026 (files on GitHub only; the Zenodo snapshot is the state at the release).
- Removed: the provisional paper runs of the 1.0 package (hair input of mother input v8) and their scripts; the main hair input is now the midpoint classes.
- Documentation corrected (README status, METHODS title and V7 value).
- Known text issue of the frozen program: the `--run` output labels planar uptake 'per cm2 root surface'; it is per cm2 of plane. To be changed in a later version, not in 1.0.0.

## 1.0, data update (3 Dec 2026)
- Day-4 NH4OAc depletion profiles (corrected files of Prof. Kuchenbuch, 3 Dec) added to `data/`; the day-4 sheets of the time-course workbook must not be used. The measured profiles are read by column name. The program file is unchanged (same sha256 as in the manifest of 29 Nov); only data, scripts and documentation changed.

## 1.0 (29 Nov 2026) – tagged version (frozen code; the inputs for the paper follow with the mother input v9)
Changes since 1.0-rc3 (requests of Prof. Kuchenbuch of 27 Nov):
- The Freundlich offset C0 is removed from the input (screen, input files, tests, documentation); the Freundlich relation is c = alpha * cl^N. A file with buf_C0 different from zero is refused with a message.
- The potato samples (presets of the NST 3.0 install file, untraceable origin, hair data from wheat) are removed from the examples. The two automatic checks that used them now use Norbert's NST 3.0 runs V3 to V5 (mass balance with a Freundlich buffer; grid convergence of the hair uptake).
- Output column "centroid" renamed "mean depletion distance".
- Evaluation of the plant uptake: the simulated uptake from day 4 to day 7 is compared with the measured increment (about 0, 13.4 and 65.2 umol per vessel); the total since sowing is no longer compared. No new runs were needed (the runs start at 72 h and give uptake at day 4 and day 7).
- README: source of the depletion profiles (thesis Kuchenbuch 1983; day 7 also Kuchenbuch and Jungk 1984).
- Verification against NST 3.0 (protocol of 25 Nov): runs V1 to V8, each with the resolution n of the NST 3.0 run (`scripts/verify_vs_nst3.py`, `docs/E-NST_verification_report_V1_V8.docx`, `results/verification/`); influx and inflow at 0, 1, 4, 7 d; `--version`.

## 1.0-rc3 (27 Nov 2026) – bookkeeping of the --run output (Prof. Kuchenbuch) and exact conservation for nonlinear buffers
- Output days and the last step: the nominal number of steps is distributed over the intervals between the output days, so that every output day and the end of the run are step boundaries; all values are saved there and at the last step (the time series ends exactly at day 7.000 and includes the last steps; uptake at an output day is a saved value, not an interpolation). The actual number of steps is in `n_steps_used`.
- `--run` prints one line on the mass balance (soil loss, cumulative uptake, error in %) and writes it to `<name>_massbalance.txt`. Error: 0.0000 % for a constant buffer power with both boundaries; below 0.002 % for the nonlinear buffers.
- Nonlinear buffers (Freundlich, measured points): the buffer slope is now the secant (c(Cl_new) - c(Cl_old)) / (Cl_new - Cl_old), iterated within each step (up to 8 passes). Before, the slope was taken from the old concentration, which made the mass balance and the time error first order (0.26 % at 1600 steps). Now the time error is below 0.002 % at 800 steps; the default is 800 nodes and 2000 time steps again.
- A planar input file must state the condition at r1 (`run.boundary_r1` / `outer_r1`); there is no default for planar geometry (sealed and closed differ by about 1.3 % in uptake).
- `scripts/verify_vs_nst3.py`: runs V1 to V8 of the verification protocol against the NST 3.0 printouts (`data/nst3/`), with tolerance 5 %, profiles and a workbook.
## 1.0-rc2 (26 Nov 2026) – conditions of the freeze (workplan of 25 Nov)
- Planar solver: surface ratio A_r/A_p (`root_surface_per_plane_a`, input file `run.surface_ratio_Ar_Ap`, default 1): uptake capacity per cm2 of plane = Imax x A_r/A_p, hairs per cm2 of plane multiplied by A_r/A_p; the hair/root surface ratio and Imax_eff do not change. Tests: A_r/A_p = 1 reproduces the earlier planar results to 1e-10; with Cli = 100 the uptake approaches Imax x A_r/A_p x t.
- De in the result, the Summary line and the depletion fraction use the buffer power at Cli (`buffer_power_at`), not buf_b (which is 10 by default and wrong for Freundlich and measured points).
- The screen no longer limits the radial nodes to 500 (limit now 2000).
- Time axis with decimals (start 3, 2.5, 2 DAP; outputs at 4 and 7 DAP); treatment names low / untreated / high.
- `scripts/enst_paper_runs.py` uses the frozen inputs (v0 4.4e-7, A_r/A_p 3.1, start 72 h, measured plant uptake per vessel) and the measures of the proposal (dC ratio, amount ratio, centroid difference, ME, nRMSE = RMSE / largest measured dC); `scripts/verify_planar_vs_cylinder.py`.
## 1.0-rc1 (24 Nov 2026) – release candidate
**Numerics**
- Conservative finite-volume scheme in cylindrical and planar geometry (the first v4.0 draft did not conserve mass: for a thin root the soil lost about 18 times more than it reported). Checked against exact solutions and mass balance.
- Total uptake independent of the time step (end-of-step linearised bookkeeping); automatic sub-stepping instead of clipping negative concentrations.
- Default 800 radial nodes and 6400 time steps in this candidate (later replaced by the secant slope scheme and the defaults 800 nodes / 2000 steps of 1.0, see below).
**Physics and conventions**
- Uptake at the root surface = Michaelis-Menten influx; diffusion and mass flow only deliver it (no extra mass-flow sink).
- Boundary at r1: `sealed` (no water and no nutrient crosses r1, default), `closed` (nutrient-free water enters, planar root mats), `reservoir` (constant concentration).
- Root hairs: sink spread over the hair zone; density from measured hairs per cm root in distance segments; steady-state surface concentration (NSH / Syring and Claassen 2000, Eq. 13).
  Corrected on 17 Nov: the diffusion resistance around a hair was divided by beta instead of multiplied; A_h/A_r was shown with a spurious factor 1/2 (display only).
- Imax is per root cylinder; with hairs it is shared over cylinder + hair surface, Imax_eff = Imax / (1 + A_h/A_r) (Claassen 1989; Foehse et al. 1991; Meyer 1993). Corrected on 17 Nov (hairs used to add capacity).
- Hair lifetime and separate hair kinetics removed; the buffer is derived from measured (cl, c) pairs (one value, straight line, Freundlich, measured points).
**New**
- Planar geometry (soil slab on a flat root surface); command-line runner `--run`; E-NST JSON input file (sections as in the input table); time axis in DAP; ion defaults; guard against f <= 0.
- Screen: buffer data window with graphs, hair density table window, three-name boundary selector, reading of E-NST input files.
