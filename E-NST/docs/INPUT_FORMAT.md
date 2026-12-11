# E-NST input file format 1.0 (short description)

An E-NST run is described by one JSON file. The sections follow the input navigation of the program: uptake, soil transport, root morphology, run settings. Measured or literature values are typed; intermediate quantities (f, b, De, r1, A_h/A_r, Imax per surface) are calculated by the program. Units: umol, cm, s; durations in days (DAP = days after planting); c per cm3 of soil, cl per cm3 of soil solution. The full user documentation belongs to paper 2.

```
{ "enst_input_version": "1.0", "run_name": "...", "ion": "K", "treatment": "untreated (K2)",
  "uptake": { "max_influx": 1.73e-5, "michaelis_constant": 0.0263, "minimum_concentration": 0.0011 },
  "soil_transport": {
      "diffusion_coefficient_in_water": 1.98e-5, "water_content": 0.25,
      "impedance_factor": {"mode": "auto"}  |  {"mode": "manual", "value": ...},      # auto = 1.58 theta - 0.17 (Barraclough and Tinker 1981)
      "water_flux_at_root_surface": 4.4e-7, "bulk_density": 1.35, "initial_solution_concentration": 0.62,
      "buffer": { "model": "one_value" | "measured_points" | "freundlich",
                  "through_origin": true | false,
                  "pairs": [ {"cl": 0.62, "c": 6.98}, ... ] } },                    # pairs (cl, c); 'freundlich' fits c = alpha cl^N through the pairs
  "root_morphology": {
      "root_cylinder": { "radius": 0.0073, "half_distance_to_neighbour": {"value": 1.8073}, "length": 1, "growth": {"type": "none"} },
      "root_hairs": { "include": true, "radius": 5e-4,
                      "density": { "segments": [ {"to_cm": 0.025, "hairs_per_cm": 354.2}, ... ] } } },   # hairs per cm root in length segments
  "run": { "start_DAP": 3.0, "end_DAP": 7.0, "output_DAP": [4.0, 7.0],
           "boundary_r1": "sealed" | "closed" | "reservoir",                                # REQUIRED for planar files
           "geometry": "planar", "slab_thickness_cm": 1.8, "surface_ratio_Ar_Ap": 3.1,      # planar keys (cylindrical is the default geometry)
           "numerics": { "radial_nodes": 800, "time_steps": 2000 } },
  "advanced": { "hair_mode": "baldwin" } }                                                  # optional
```

Condition at r1: `closed` = nutrient-free water enters at r1 (planar experiment of paper 1); `sealed` = no water and no nutrient cross r1 (pots and fields; default for cylindrical runs); `reservoir` = constant concentration at r1.
Buffer: `one_value` = one pair, b = c/cl through the origin; `measured_points` = straight segments through the origin and all pairs; `freundlich` = Freundlich curve fitted to the pairs (no offset).
Hairs: Imax is given per root cylinder surface; with hairs the program divides it by 1 + A_h/A_r (cylinder and hairs share the capacity). Hairs use the root Km and Cmin.
Run: `python src/E-NST_1.0.py --run file.json` writes `<name>_timeseries.csv`, `<name>_profiles.csv`, `<name>_massbalance.txt` next to the input file and prints one mass-balance line. Uptake is per cm root (cylindrical) or per cm2 of plane (planar; the program text says 'per cm2 root surface').
The older flat JSON of the screen is still read.
