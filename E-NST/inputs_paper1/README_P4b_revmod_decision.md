# P4b Reverse modelling (C-RevMod): decision and remaining fits — 10 Dec 2026

Decision on P4 (Rolf Kuchenbuch, 10 Dec 2026). Same code (E-NST 1.0), same inputs as P1 and P2 unless stated.

## Decision
1. **Single pair:** your fits with the extended search range (lower bound θ·c_l, i.e. no buffering, upper bound 5 × C-HCl) are the C-RevMod result of the paper. A single pair belongs to one K level only and need not rise from level to level, so θ·c_l is the natural lower bound. Results so far: untreated 8.75, high 21.6 µmol cm⁻³ (start 72 h); start 48 h 13.08 and 32.42.
2. **Segmented and Freundlich:** no reverse modelling. With the low pair fixed at C-HCl, no rising curve can pass through the untreated value, and the single pair already shows how large a pool the plants needed and where they took it from. Please do not run these fits.
3. **Low level:** not fitted (measured increment about zero), as before.
4. No other P4 run is repeated.

## Remaining runs (single pair only)
a) **Fits at start 60 h (2.5 DAP)**, untreated and high (2 fits): same procedure as your extended-range fits (bisection on C of the own pair, tolerance 1 % of the measured increment 13.4 and 65.2 µmol per vessel, started once from each bound). Base inputs: the P2 runs `start2.5_{soil}_NH4OAc_one_value_a3.1` with the C of the pair replaced.

b) **Profile runs with the fitted C** (4 runs): untreated and high, start 48 h (C 13.08 and 32.42) and start 60 h (C from a). Names `revmod_{soil}_one_value_start2` and `revmod_{soil}_one_value_start2.5`.

Why: the start of uptake is limited to the observed range 48–72 h (screen completely covered with roots within 2–3 days, Kuchenbuch 1983, p. 11). C-RevMod is reported over this range; the profiles show whether the extra K stays within about 2.5 mm of the root plane at the earlier starts, as it does at 72 h.

## Results to send
- a): C fitted, C from each bound, increment at C, C / C-NH4OAc and C / C-HCl (as in your sheet "P4 fits").
- b): results 1 and 4 of P1, mass-balance line, and the profiles at 4 and 7 DAP as CSV in the format of your profile files of 10 Dec (DAP, distance in mm, dC in µmol per 100 g, c_l).
