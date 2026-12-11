#!/usr/bin/env python3
"""
E-NST freeze check (planar runs, no screen needed).
Usage:  python enst_freeze_check.py <path to Abror's *.py>

Checks
 1. Mass balance: K lost from the soil (integrated over the solver's own cells) = cumulative uptake.
 2. Last saved time = end of the run; a value is saved at every output day.
 3. Effect of the condition at r1 (sealed vs. planar_root_mat).
 4. Freundlich C0 and potato examples removed.
Written 27 Nov 2026 for the mb-candidate (NST-3_v4.0_mb-candidate.py).
"""
import sys, types, importlib.util, matplotlib
import numpy as np

# --- run the program without a screen: replace tkinter by a dummy -------------
class _Any:
    def __getattr__(s, k): return _Any()
    def __call__(s, *a, **k): return _Any()
tk = types.ModuleType("tkinter"); tk.Tk = type("Tk", (), {}); tk.__getattr__ = lambda k: _Any()
sys.modules["tkinter"] = tk
for m in ("ttk", "messagebox", "filedialog"): sys.modules["tkinter." + m] = _Any()
bk = types.ModuleType("matplotlib.backends.backend_tkagg")
bk.FigureCanvasTkAgg = bk.NavigationToolbar2Tk = None
sys.modules["matplotlib.backends.backend_tkagg"] = bk
_use = matplotlib.use; matplotlib.use = lambda *a, **k: _use("Agg")

spec = importlib.util.spec_from_file_location("enst", sys.argv[1]); enst = importlib.util.module_from_spec(spec)
spec.loader.exec_module(enst)

PAIRS = {"one_value": [{"cl": 0.3, "c": 6.0}],
         "freundlich": [{"cl": 0.05, "c": 2.0}, {"cl": 0.3, "c": 6.0}, {"cl": 1.0, "c": 11.0}],
         "measured_points": [{"cl": 0.05, "c": 2.0}, {"cl": 0.3, "c": 6.0}, {"cl": 1.0, "c": 11.0}]}

def case(model, bnd, hairs, v0=5e-7, t_end=7., out=(4., 7.), steps=6400, nodes=800):
    d = {"enst_input_version": "1.0", "ion": "K",
         "uptake": {"max_influx": 3.33e-6, "michaelis_constant": 0.0143, "minimum_concentration": 0.0015},
         "soil_transport": {"water_content": 0.25, "impedance_factor": {"mode": "auto"},
                            "water_flux_at_root_surface": v0, "initial_solution_concentration": 0.3,
                            "buffer": {"model": model, "through_origin": True, "pairs": PAIRS[model]}},
         "root_morphology": {"root_cylinder": {"radius": 0.0113, "half_distance_to_neighbour": {"value": 0.5}},
                             "root_hairs": {"include": hairs, "density": {"segments": [
                                 {"to_cm": 0.025, "hairs_per_cm": 440}, {"to_cm": 0.05, "hairs_per_cm": 268}]}}},
         "run": {"geometry": "planar", "slab_thickness_cm": 0.5, "boundary_r1": bnd,
                 "duration_days": t_end, "output_days": list(out)}}
    p = enst._apply_buffer_pairs(enst.enst_to_flat(d))
    r = enst.solve_nst3(dict(p), n_nodes=nodes, n_steps=steps, out_days=[0.] + list(out))
    x = np.asarray(r["profile_r"][-1]); c0 = np.asarray(r["profile_Cl"][0]); c1 = np.asarray(r["profile_Cl"][-1])
    f = 0.5 * (x[:-1] + x[1:]); V = np.concatenate(([f[0] - x[0]], np.diff(f)))   # cells 0..n-2 (node n-1 = ghost)
    ct = lambda C: np.asarray(enst.buffer_total_at(p, C))
    loss = float(np.sum((ct(c0[:-1]) - ct(c1[:-1])) * V)); up = float(r["cum_uptake"][-1])
    t = np.asarray(r["t"])
    miss = [o for o in out if np.min(np.abs(t - o)) > 1e-9]
    return dict(up=up, loss=loss, err=100 * (loss - up) / up, t_last=float(t[-1]), missing=miss,
                clip=r.get("clip_mass", 0.), sub=r.get("substep_steps", 0))

print("1+2. Mass balance and saved times (planar, 0.5 cm slab, 7 d, 6400 steps, 800 nodes)")
res = {}
for bnd in ("planar_root_mat", "sealed"):
    for model in PAIRS:
        for hairs in (False, True):
            k = case(model, bnd, hairs); res[(bnd, model, hairs)] = k
            print(f"  {bnd:15s} {model:15s} hairs={str(hairs):5s} uptake={k['up']:.6g} loss={k['loss']:.6g} "
                  f"err={k['err']:+.4f}%  last t={k['t_last']:.5f}  output days not saved={k['missing']}  "
                  f"clip={k['clip']:.2g} substeps={k['sub']}")
print("\n3. sealed vs. planar_root_mat (difference in uptake):")
for model in PAIRS:
    a = res[("planar_root_mat", model, False)]["up"]; b = res[("sealed", model, False)]["up"]
    print(f"  {model:15s} {100 * (b - a) / a:+.2f}%")
print("\n4. Removed items:")
src = open(sys.argv[1], encoding="utf-8").read()
print("  potato examples left in PRESETS:", [k for k in enst.PRESETS if "potato" in k.lower()] or "none")
print("  'buf_C0' occurrences in code:", src.count("buf_C0"), " | 'C₀' in screen labels:", src.count('("C₀'))
print("\nExpected after the fixes: err about 0.0000 %, last t = 7.00000, no missing output days, no potato examples.")
