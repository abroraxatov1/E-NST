# E-NST user manual (first version)
## 1. Start
`python src/E-NST_1.0.py` opens the screen. Choose an example in the preset list at the top of the input panel, change the inputs, press Run. `File > Load parameters (JSON)…` loads a saved run or an E-NST input file; `File > Save parameters (JSON)…` saves the older flat format (saving in the E-NST format is not yet on the screen). Exports (PDF, Excel/CSV, PNG) are in the File menu.
Command line: `python src/E-NST_1.0.py --run file.json [more files]` writes `<name>_timeseries.csv` and `<name>_profiles.csv` next to the input file.
## 2. Inputs (units are fixed: umol, cm, s, days)
**1 Nutrient uptake:** Imax [umol cm-2 s-1] per surface of the root cylinder (Williams), Km and Cmin [umol cm-3]. With root hairs the program spreads Imax over cylinder + hair surface; you never type a separate hair Imax.
**2 Soil transport:** Dl (from the ion list or typed), water content theta, impedance factor f (default 1.58*theta - 0.17; theta must be above 0.108), water flux v0 [cm3 cm-2 s-1], bulk density,
initial solution concentration Cli [umol per cm3 of solution], buffer data.
*Planar runs (input file only)*: `run.geometry = planar`, `run.slab_thickness_cm`, `run.surface_ratio_Ar_Ap` (absorbing root surface per cm2 of plane, default 1; uptake capacity per cm2 of plane = Imax x A_r/A_p).
*Buffer data*: one or several measured pairs (cl, c); c in umol per cm3 of SOIL (a value per mass x bulk density). One pair: one value, b = c/cl. Several pairs: straight line through the origin, Freundlich curve c = alpha cl^N, or measured points joined by straight lines (optionally from the origin).
The window "Buffer data (cl, c)" shows the points, the line or curve, b as a function of cl, and De at Cli. For a curved relation b changes with the concentration, so the equation is nonlinear (the default of 2000 steps is sufficient).
**3 Root morphology:** root radius (calculated from fresh weight and length if not typed), root length, growth, half distance r1 (calculated from root length density, or root length and soil volume), root hairs on/off, hair radius, hair density table (hairs per cm root in each distance segment, first segment = total).
**4 Run:** start and end (days after planting, DAP, or duration), output days, condition at r1: `sealed` (default), `closed`, `reservoir`; radial nodes (up to 2000 on the screen) and time steps (Advanced).
## 3. Results
Uptake of root, hairs and total (per cm root, or per cm2 root surface in planar runs), concentration at the root surface, concentration profiles at the output days, total concentration c and its change.
## 4. Planar geometry (first paper)
Only in the input file (`"geometry": "planar"`, `"slab_thickness_cm"`); hairs per cm root are converted with the root radius. Start from `examples/main_planar_*.json`.
## 5. Checks you can do
Mass balance and convergence are reported in `docs/METHODS_numerics.md`; run the test set after every change. If a result looks odd, double the nodes and the time steps.
## 6. Limits
See `docs/METHODS_numerics.md`, section 4.
