# E-NST: model equations, numerical scheme, verification and limits (version 1.0)

## 1. Equations
Soil solution concentration Cl(r,t) [umol cm-3 of solution], total concentration c(Cl) [umol cm-3 of soil], buffer power b = dc/dCl, effective diffusion
coefficient De*b = Dl*theta*f (f = 1.58*theta - 0.17, Barraclough and Tinker 1981, unless a value is given), water flux towards the root v(r).
Cylindrical (per radian, r from the root surface r0 to r1):

    b(Cl) dCl/dt = (1/r) d/dr [ r (Dl*theta*f) dCl/dr ] + (1/r) d/dr [ r v(r) Cl ] - S_hair(r, Cl)

Planar (distance x from the root surface, per cm2 of plane): the same with the weights r and r0 replaced by 1. The absorbing root surface per cm2 of plane is A_r/A_p = a (default 1; a root mat of several touching layers has a > 1): the uptake flux at the surface is multiplied by a (capacity per cm2 of plane = Imax a) and the hairs per cm2 of plane are N_a a, with N_a = hairs per cm root / (2 pi r0); the hair/root surface ratio and Imax_eff are not changed by a.
Root surface ("supply"): the uptake is the Michaelis-Menten influx I(C0) = Imax (C0 - Cmin) / (Km + C0 - Cmin); diffusion and mass flow only deliver it,
  (Dl*theta*f) dCl/dr + v0 Cl = I(C0) at r0.
Root hairs: sink per unit volume S_hair = N(r) * (2 pi r_h) * F_h(C) / (2 pi r) (cylindrical; planar: N_a * 2 pi r_h * F_h), N = hairs per cm root crossing r, from the
measured counts per distance segment (planar: per cm2 of root surface = counts / (2 pi r0)). F_h is the Michaelis-Menten influx at the hair-surface concentration Ca, which follows
from steady-state diffusion around one hair (NSH; Syring and Claassen 2000, Eq. 13): Ca^2 + (Km + g - u) Ca - Km u = 0, u = C - Cmin, g = r_h Imax beta / (Dl*theta*f),
beta = x^2/(x^2 - r_h^2) ln(x/r_h) - 1/2, x = half distance between hairs (r_h1). Options: Dirichlet at x (beta = ln(x/r_h)) or the local concentration (no hair resistance).
Imax per root cylinder is shared with the hairs: Imax_eff = Imax / (1 + A_h/A_r) for cylinder and hairs, A_h/A_r = r_h * (total hair length per cm root) / r0 from the hair table.
Water flux and outer boundary at r1:
- `closed`: v = v0 r0 / r (cylindrical) or v0 (planar); nutrient-free water enters at r1; no solute crosses r1 by diffusion.
- `sealed` (default): B(r) = r v(r) falls linearly in r^2 (planar: in x) to zero at the outer face: the water the root takes up is supplied evenly inside the cylinder as nutrient-free water; nothing crosses r1.
- `reservoir`: Cl(r1) = Cli (Dirichlet). `open` (legacy): zero concentration gradient, solute enters with the water.

## 2. Discretisation
- Grid: n nodes from r0; distances from the root surface increase geometrically from 1e-5 cm to r1 - r0 (d_i = 1e-5 (D/1e-5)^(i/(n-2))). Cell faces at the midpoints between nodes.
- Finite volumes: cell volume (r_R^2 - r_L^2)/2 (planar: x_R - x_L); diffusive face coefficients De*b*r_face/dr (planar: De*b/dx); upwind advection with the water flux B(face).
  The scheme is conservative: the amount of solute in the soil changes only by uptake (and, for `open` and `reservoir`, by the inflow at r1, which is booked).
- First cell: root-surface flux I(C0) enters implicitly after linearisation at the old concentration (one Newton step). Hair sink per cell: the same linearisation; the hair zone is
  weighted by the fraction of each cell covered by each hair segment (so hair uptake does not jump when the grid changes).
- Time: backward Euler, n_steps equal steps, banded solver (LAPACK dgbsv). The buffer power b is a constant, or for a nonlinear buffer (Freundlich, measured points) the secant slope (c(Cl_new) - c(Cl_old)) / (Cl_new - Cl_old), iterated within the step (Picard, at most 8 passes, stop at a relative change of 1e-10). The change of the total concentration c, not of b Cl, then balances the uptake, so the mass balance does not depend on the buffer form.
  If a step would give negative concentrations it is repeated with 2, 4, ... 64 sub-steps (no clipping). Cumulative uptake is booked with the same linearised terms as the solution, so it does not depend on the step size.
- Output days: the nominal number of steps is distributed over the intervals between the output days (equal steps inside each interval), so that every output day and the end of the run are step boundaries; values are saved at every output day and at the last step.
- Defaults 800 nodes, 2000 steps.

## 3. Verification (70 automatic checks, `tests/nst3_test_harness.py`)
| test | result |
|---|---|
| Perfect sink, cylindrical, exact Carslaw-Jaeger solution (7 d, r0 = 0.0072 and 0.72 cm) | within 0.1 % (0.23225 against exact 0.23232 umol per cm) |
| Perfect sink, planar, exact 2 b Ci sqrt(kappa t/pi) | ratio 0.99995 |
| Mass balance (soil loss / uptake) cylindrical, all v0, with hairs, Freundlich, measured curve | 0.9984 to 1.0008 |
| Mass balance planar, with hairs, both boundaries, one pair and 3-step buffer, v0 2.7e-7 and 1e-4 | within 0.2 % |
| Planar slab (a = 1) against a 73 cm cylinder (same surface, same hairs per cm2), per cm2, three K levels | 1.0012, 1.0017, 1.0017 (`results/verification/planar_vs_73cm.csv`) |
| Planar surface ratio: a = 1 reproduces the earlier results; uptake approaches Imax a t when the soil does not limit | 1e-10; 0.9997 of Imax a t for a = 1 and 3.1 |
| De and depletion fraction for a Freundlich buffer use b(Cli) | De = De_b / b(Cli) |
| Total uptake independent of the time step; grid refinement | constant buffer: 400 steps within 0.02 %; nonlinear buffer: 800 and 2000 steps within 0.002 % (vs 12800 steps) |
| Hair sink against Syring and Claassen (2000) Eq. 13 (200 random parameter sets); Table 1 of the paper | identical; Table 1 reproduced |
| Imax sharing, Imax per cm root, no-hair run unchanged | exact |
| Input file round trip; DAP time axis; guard f > 0 | pass |
Comparison with NST 3.0 (protocol of 25 Nov 2026, runs V1 to V8, `results/verification/V1_V8_vs_NST3.xlsx`): total uptake at 7 d within 5 % in V1 to V6 and +8.8 % in V7; the root-cylinder and hair parts differ from NST 3.0 in the runs with root hairs; the mass balance is exact in all runs. NST 3.0 is a reference, not the truth; the cause of the difference in the split is documented in the workbook.

## 4. Known limits
1. A stiff sink (Km much smaller than Cli) can still produce clipped mass; `clip_mass` in the result reports it.
2. The time integration is first order (backward Euler); with the defaults the change against 12800 steps is below 0.002 %. A second-order scheme is not implemented.
3. Root growth: r1 shrinks with root length (cylindrical only; not in planar geometry); the hair/root surface ratio used for Imax_eff is taken at the start.
4. One root, 1-D; no root architecture, no root age classes, no water transport model (v0 is an input).
5. The over-depletion at the root surface in the comparison with the measured profiles is a result of the model with the inputs given, not tuned; plant uptake was not part of the data received.
