# E-NST 1.0, paper 1: run packages for the Results section

Version: mother input v9, 4 Dec 2026 (Rolf Kuchenbuch). Code: E-NST 1.0 (frozen 29 Nov 2026). Replaces mother input v8 and the provisional runs in `results/` of the 1.0 package.

All input files are complete E-NST input files (format 1.0). Nothing has to be typed or changed by hand. Each file was checked: it is read by E-NST 1.0 without error, and the 18 runs of P1 and a sample of the other packages were run (mass balance 0.000 to 0.002 %).

Change against your provisional runs: the main root-hair input is now the midpoint classes (hair surface 1.23 instead of 1.6). The simulated uptake is therefore 1 to 5 % lower than in your rc2 runs; the earlier hair input is kept as the sensitivity case `endpoint` in P3.

Run from the command line, for example:
`python NST-3_v4.0_mb-candidate.py --run P1_main/*.json`

## Common inputs (all packages unless stated)

| quantity | value | source |
|---|---|---|
| Imax, Km, Cmin | 1.73E-5 µmol cm⁻² s⁻¹ (per root cylinder; the program divides by 1 + A_h/A_r in hair runs), 0.0263 µmol cm⁻³, 0.0011 µmol cm⁻³ | Meyer (1993) |
| D_L | 1.98E-5 cm² s⁻¹ | Parsons (1959) |
| θ, f | 0.25; f from θ (Barraclough and Tinker 1981) | |
| v0 | 4.4E-7 cm s⁻¹ | Kaselowsky (1990) |
| bulk density | 1.35 g cm⁻³ | |
| root radius | 0.0073 cm | Föhse et al. (1991) |
| root hairs | midpoint classes per 0.25 mm compartment (hairs ending in a compartment counted half): 354.2, 204.6, 105.6, 44.0, 8.8 per cm root; hair surface / root surface 1.23, so the program uses Imax 7.76E-6 for cylinder and hairs; hair radius 0.0005 cm; steady-state hair sink (program default) | Föhse et al. (1991), Fig. 1; midpoint rule decided by Rolf, 3 Dec 2026 |
| geometry | planar, slab 1.8 cm, A_r/A_p = 3.1, condition at r1 "closed" | decision record |
| time | start 3 DAP (72 h), end 7 DAP, outputs at 4 and 7 DAP | |
| numerics | 800 nodes, 2000 time steps | E-NST 1.0 default |
| c_li | low 0.112, untreated 0.62, high 5.44 µmol cm⁻³ | |
| buffer pairs (c_l, C) NH4OAc | (0.112, 3.9825), (0.62, 6.9795), (5.44, 18.4275) µmol cm⁻³ | Kuchenbuch (1983) |
| buffer pairs (c_l, C) HCl | (0.112, 21.06), (0.62, 25.11), (5.44, 38.745) µmol cm⁻³ | Kuchenbuch (1983) |
| measured uptake | low 40.5 / 39.2, untreated 53.3 / 66.7, high 141.5 / 206.7 µmol per vessel at 4 / 7 DAP; increment 4 to 7 DAP: −1.3, 13.4, 65.2 | Kuchenbuch (1983), seed-K corrected |
| plane area | 13.85 cm² per vessel | |

Buffer forms (names in the files / in the paper): `one_value` = single pair (own pair, through the origin); `measured_points` = segmented (straight segments through the origin and the three pairs); `freundlich` = Freundlich fit through the three pairs.

Measured profiles: `data/` of the 1.0 package (day 7, NH4OAc and HCl) and the three day-4 NH4OAc files sent on 3 Dec (`low_NH4OAc_d4.csv`, `untreated_NH4OAc_d4.csv`, `high_NH4OAc_d4.csv`).

Note: the `--run` output labels the uptake "per cm2 root surface"; in planar runs it is per cm² of plane (your summary converts it correctly with 13.85 cm²). Please correct the label when convenient (text only).

## Order

P1 first. Then P4 (reverse modelling), because it is the core of the paper. P2, P3, P5 and P6 can follow in any order, as time allows.

For every package please send: the summary table (CSV or xlsx, one row per run, inputs and results), the input files as run, the mass-balance line of each run, and a few lines on what you see. Please do not adjust any input; if something looks wrong, tell me.

---

## P1 Main forward set (18 runs) — folder `P1_main`

3 soils × 2 pools (NH4OAc, HCl) × 3 forms; hairs; a = 3.1; start 3 DAP.

Results per run:
1. Uptake at 4 and 7 DAP and the increment 4 to 7 DAP, per vessel, against the measured increment (−1.3, 13.4, 65.2 µmol per vessel). The total since sowing is not compared.
2. Day 7: the fit measures of your script against the measured profile of the same pool (dC ratio, depleted amount ratio, mean depletion distance difference, ME, nRMSE; cutoffs 0.31 and 0.9 mm; 0.31 to 10 mm).
3. Day 4 (NH4OAc runs only, new): the same measures against the day-4 NH4OAc profiles.
4. Release from the simulated profile, per vessel, for 0 to 10.75 mm and 10.75 to 18 mm, at 4 and 7 DAP (the sum must equal the simulated uptake).
5. One figure per soil: measured day-7 points and the simulated profiles of the three forms (NH4OAc and HCl in separate panels).

Checks: low, `one_value` and `measured_points` must give identical results (lowest segment = single pair). Mass balance of every run.

## P2 Start time and root hairs (54 runs) — folder `P2_start_hairs`

All 18 combinations of P1 with (a) start 2 DAP, (b) start 2.5 DAP, (c) no root hairs (start 3 DAP). Results 1, 2 and 4 of P1, each also as the difference to the P1 run.

## P3 Absorbing surface and hair input (72 runs) — folder `P3_surface_hairs`

Freundlich form only, 3 soils × 2 pools.
- a = 3.1, 1.6 and 1, each with four hair inputs: `midpoint` (main input; at a = 3.1 this is the P1 run, not repeated), `endpoint` (every hair reaching into a compartment counted as crossing it: 440, 268.4, 140.8, 70.4, 17.6 per cm root; hair surface 1.6; an upper estimate), `nohairs`, `upperbound700` (700 hairs per mm² of plane in the first compartment, the local maximum of the SEM image of the thesis; the whole midpoint profile scaled by the same factor, 2.92 at a = 3.1).
- Root radius 0.014 cm (Gao et al. 2017) instead of 0.0073 cm, a = 3.1 (6 runs).

Results 1, 2 and 4 of P1 and the difference to the P1 run.

## P4 Reverse modelling, C-RevMod (fits, no input files)

Question: which C at the untreated and the high level makes the simulated uptake increment 4 to 7 DAP equal to the measured one (13.4 and 65.2 µmol per vessel)?
- Low: not fitted; C fixed at the HCl pair (0.112, 21.06), because the measured increment is about zero.
- Single pair: for untreated and high separately, search the C of the own pair (bisection), other inputs as P1 (`one_value`).
- Segmented and Freundlich: the untreated and the high C are fitted together (low pair fixed); the curve must rise with c_l.
- Search range for C: from C at the next lower level to 5 × C-HCl of the same level. Tolerance 1 % of the measured increment. Start the search once from each bound, to see whether the solution is unique. If no C in the range reproduces the increment, report that, with the increment at the upper bound.
- Then run the three soils with the fitted pairs (9 runs, names `revmod_{soil}_{form}`), and give results 1, 2 and 4 of P1 and the simulated HCl-equivalent profile (it is not compared with a measured profile).
- Refits, single pair only, untreated and high (8 fits): a = 1.6; a = 1; no hairs; start 2 DAP. At high and a = 1 there may be no solution.

## P5 Soil-side sensitivity (48 runs) — folder `P5_soil_sensitivity`

Freundlich form, 3 soils × 2 pools:
- `freundlich2pt`: Freundlich curve through the low and the untreated pair only;
- v0 = 2.7E-7 (Föhse et al. II), v0 × 0.7, v0 × 1.3, v0 = 0;
- θ × 0.7 (0.175) and × 1.3 (0.325), f from θ;
- `reservoir`: constant concentration c_li at 18 mm instead of "closed".

Results 1, 2 and 4 of P1 and the difference to the P1 run. For v0 = 0 and for the main v0, please also give the simulated profile between 10 and 18 mm at 7 DAP (the dip near the plate from the K-free water).

## P6 Closure test and uptake kinetics (27 runs) — folder `P6_closure_kinetics`

- Closure test (appendix; 9 runs): NH4OAc pool, 3 soils × 3 forms. Exchangeable K below a common floor of 140 µmol per 100 g (mean of the lowest measured values beyond 0.31 mm in the low and untreated soil, 135 and 144) is treated as not available: 1.89 µmol cm⁻³ is subtracted from each NH4OAc pair, giving (0.112, 2.0925), (0.62, 5.0895), (5.44, 16.5375). The floor is the minimum exchangeable K (EK_min) of quantity-intensity studies (Cheng et al. 2025).
- Uptake kinetics of the higher-K pretreatments (18 runs), Meyer (1993) Table 3.6, rape, Freundlich form, 3 soils × 2 pools: pretreatment 5 µM K (Imax 8.9E-6 µmol cm⁻² s⁻¹, Km 0.0191, Cmin 0.0012 µmol cm⁻³), 25 µM K (6.5E-6, 0.0120, 0.0046) and 125 µM K (4.3E-6, 0.0142, 0.0050). Imax per root cylinder, as for the main runs (the program divides it in hair runs).

Results 1, 2 and 4 of P1 and the difference to the matching P1 run.

Not run: transport resistance of the screen (frozen code has no screen layer; estimated analytically in the Methods); v0 reduced after the cotyledons unfold (covered by P5: v0 × 0.7, 2.7E-7 and 0); simulation of the ion-exchange paper experiment (postponed, needs new code). Comparison with Norbert's NST 3.0 reruns with n = 400 follows when they arrive.
