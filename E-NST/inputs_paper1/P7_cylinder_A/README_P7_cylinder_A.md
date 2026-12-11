# P7 Single cylindrical root, question A (18 runs) — folder `P7_cylinder_A`

Addition to the run packages, mother input v10, 8 Dec 2026 (Rolf Kuchenbuch). Same code (E-NST 1.0).

Question (paper 1): do the findings on the buffer representations carry over from the planar root mat to a cylindrical root? Only the geometry changes; the soil is practically unlimited in both cases, as in the experiment, where depletion reached 4.6 to 6.3 mm of the 18 mm layer after 7 days.

Files: `cylA_{soil}_{pool}_{form}_start3.json`, one for each P1 run (`main_{soil}_{pool}_{form}_a3.1_start3`).

Differences from P1, nothing else changed:

| | P1 (planar) | P7 (cylindrical) |
|---|---|---|
| geometry | planar, slab 1.8 cm, A_r/A_p = 3.1 | single root, r0 = 0.0073 cm, r1 = r0 + 1.8 cm = 1.8073 cm, length 1 cm, no growth |
| condition at r1 | closed | closed (the same: K-free water enters at r1) |
| water flux at the root surface | 4.4E-7 cm3 per cm2 of plane per s | 1.4194E-7 per cm2 of root surface (= 4.4E-7 / 3.1, same water uptake per cm2 root surface) |

Root hairs: midpoint input as in P1; the segments count from the root surface and end at 1.25 mm, well inside r1.

Each file was run with E-NST 1.0 (8 Dec 2026): mass balance 0.0000 %; after 7 days C at r1 differs from the bulk value by at most 0.03 % (the K-free water entering at r1), so the depletion does not reach the outer boundary. With the sealed condition the uptake increment was the same within 0.001 %.

Results per run (as for P1, per cm root; per vessel = per cm root × 936 cm root, i.e. 3.1 × 13.85 cm2 / (2π · 0.0073 cm)):
1. Uptake at 4 and 7 DAP and the increment 4 to 7 DAP, per vessel, against the matching P1 run and the measured increment (−1.3, 13.4, 65.2 µmol per vessel).
2. Day-7 profiles of C (both pools) against distance from the root surface, with the matching P1 profile in the same figure; mean depletion distance, dC and depleted amount per cm2 of root surface.
3. Share of uptake by the root hairs, in P7 and in the matching P1 run.
4. Check: C at r1 at day 7 equals the bulk value (report the largest difference).

There are no measured data for the cylinder; the runs are compared with the P1 runs, not tested against the measurements.

Observation from the code check (not a change of inputs): in planar runs the reported cumulative mass flow (`cum_massflow`) is v0 · C0 · A_r/A_p, while the water flux per cm2 of plane is v0. With A_r/A_p = 3.1 the reported mass-flow share is therefore 3.1 times too high. Uptake and mass balance are not affected. Please check, and if confirmed, take the mass-flow share of the planar runs as reported / A_r/A_p.
