# Decision: main root-hair input = midpoint classes (3 Dec 2026, Rolf)

Supersedes the hair input of the decision record of 14 Nov 2026 (items 7 and 8) and of mother input v8 (compartment counts 440 / 268.4 / 140.8 / 70.4 / 17.6 per cm root, every hair reaching into a 0.25 mm compartment counted as crossing it).

- Main input (mother input v9, all packages): midpoint classes from Föhse et al. (1991) Fig. 1, hairs ending in a compartment counted half: 354.2 / 204.6 / 105.6 / 44.0 / 8.8 per cm root. Hair length 17.9 cm per cm root; A_h/A_r = 1.23; Imax_eff = 1.73E-5 / 2.23 = 7.76E-6 µmol cm⁻² s⁻¹ (the program divides).
- Reason: counting every hair to the end of the compartment it reaches ("endpoint") overstates the hair length by a factor of about 1.31. The midpoint is the central estimate if hair tips are spread evenly within a compartment; it does not inflate the importance of root hairs, which is a common trait in publications.
- Endpoint counts stay as a sensitivity case (P3, `endpoint`, A_h/A_r 1.6, upper estimate).
- Upper bound: 700 hairs per mm² of plane in the first compartment (thesis SEM, local maximum), whole midpoint profile scaled by the same factor (2.92 at a = 3.1).
- D_L and extrapolation above the high pair dropped from the sensitivity list (no values given); listed under P6.
- Effect on the main runs (E-NST 1.0, P1): simulated uptake 1 to 5 % lower than with endpoint counts.
- Not affected: the verification against NST 3.0 (V1 to V8), which uses Norbert's own r_h1 tables.
