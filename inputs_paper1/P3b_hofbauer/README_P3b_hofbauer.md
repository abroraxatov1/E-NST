# P3b Root hairs of rape from Hofbauer (1990) (6 runs) — folder `P3b_hofbauer`

Addition to the run packages of mother input v9, 4 Dec 2026 (Rolf Kuchenbuch). Same code (E-NST 1.0), same inputs as P1, except the root-hair density.

Freundlich form, 3 soils × 2 pools, A_r/A_p = 3.1, start 3 DAP. Files: `a3.1_hofbauer_{soil}_{pool}_freundlich.json`.

Root hairs: Hofbauer T (1990), Diplomarbeit, Institut für Agrikulturchemie, Göttingen, Tab. 6: rape grown in soil, K(−1) and K(3). Hairs ending in each 0.2 mm class, midpoint rule as for the main input (hairs ending in a class counted half), mean of the two K levels. Segments of 0.02 cm:

| to (cm) | 0.02 | 0.04 | 0.06 | 0.08 | 0.10 | 0.12 |
|---|---|---|---|---|---|---|
| hairs per cm root | 206.5 | 56.75 | 15.5 | 4.75 | 1.5 | 0.25 |

Hair surface / root surface 0.39; the program divides Imax accordingly (as in all hair runs).

Each file was run with E-NST 1.0: mass balance 0.000 %.

Results per run: results 1, 2 and 4 of P1 and the difference to the matching P1 run (`main_{soil}_{pool}_freundlich_a3.1_start3`).

Why: Hofbauer measured rape hairs in soil at different K levels; our main input (Föhse et al. 1991) comes from a P experiment. Hofbauer's rape has less than half the hair length per cm root.
