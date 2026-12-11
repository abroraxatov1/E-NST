#!/usr/bin/env python3
"""
NST-3 v4.0 solver-level verification harness (no GUI window needed).

v2.1 (2026-10-15): adds PHYSICS tests that can fail -- exact Carslaw-Jaeger solution, mass balance with
root hairs, mass balance with a measured (nonlinear) buffer curve, and a clamp-to-zero diagnostic.

Usage:
  python3 nst3_test_harness.py PATH_TO_NST3.py [--quick] [--mass-only]
  --quick      skip the slow 5-treatment grid-convergence sweep
  --mass-only  run ONLY the mass-balance tests (fast)
  --physics    run ONLY the physics tests (analytic, mass balance, hairs, curve, clamp)

Requires numpy, scipy, matplotlib and tkinter (the NST-3 module imports tkinter
at top level; on Debian/Ubuntu:  apt-get install -y python3-tk).
Self-contained: all parameter sets are embedded (no external JSON needed).
"""
import importlib.util, sys, math, argparse
import numpy as np

TRAP = getattr(np, "trapezoid", None) or np.trapz

def load(path, name="nst3_under_test"):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); sys.modules[name] = m
    spec.loader.exec_module(m); return m

# Treatment-1 parameter set of the r0 sensitivity study (Kuchenbuch, K uptake)
BASE_T1 = dict(Dl=1.98e-5, theta=0.3, f=0.27, v0=1.68e-6, Cli=0.112,
    buf_type="linear", buf_b=50.5, buf_alpha=1.0, buf_N=0.5,
    Imax=1.81e-5, Km=0.04, Cmin=0.002, r0=0.0072, r1=1.8, t_end=7.0,
    L0=10000.0, k_growth=0.0, grow_type="exp",
    r_hair=5e-4, L_hair=0.025, L_hair_pct=45., n_hair=440., hair_lifetime=7.,
    Imax_hair=1.81e-5, Km_hair=0.04, Cmin_hair=0.002,
    L_hair2=0.05, L_hair2_pct=30., L_hair3=0.075, L_hair3_pct=15.,
    L_hair4=0.1, L_hair4_pct=8., L_hair5=0.125, L_hair5_pct=2., has_hairs=False)

RESULTS = []
def report(name, ok, detail=""):
    RESULTS.append((name, ok)); print(f"[{'PASS' if ok else 'FAIL'}] {name}  {detail}")

def t_presets(m):
    bad = []
    for name, p in m.PRESETS.items():
        if "Blank" in name: continue
        r = m.solve_nst3(dict(p), n_nodes=100, n_steps=1500)
        cu = r["cum_uptake"][-1]
        print(f"      preset {name[:46]:<46} cum_uptake={cu:.5e}")
        if not (np.isfinite(cu) and cu >= 0): bad.append(name)
    report("all built-in presets finite and >= 0", not bad, str(bad))

def L_at(r, day):  # root length recorded by the solver at a given day
    return float(np.interp(day, r["t"], r["L_t"]))

def t_growth(m):
    for gty, k, exp7 in [("exp", 0.4, 100*math.exp(2.8)), ("exp_disc", 0.4, 100*1.4**7), ("lin", 10., 170.)]:
        p = dict(BASE_T1, L0=100., k_growth=k, grow_type=gty, t_end=7.)
        r = m.solve_nst3(p, n_nodes=60, n_steps=700, out_days=[7])
        got = L_at(r, 7.0)
        report(f"growth type {gty}: L(7d)", abs(got-exp7)/exp7 < 2e-3, f"got {got:.2f} expected {exp7:.2f}")

def t_stability(m):
    """professor's extreme case (v0=6.39e-5, hairs). Numerical blow-up was ~1e46.  Legacy formulation (extra sink, open r1)
    must stay below 1.5*Cli; the default may accumulate solute at the root surface (mass flow > uptake is real physics),
    so there we only require: finite, < 100*Cli, no clamp, and 200 vs 800 nodes within 10%."""
    p = dict(Dl=1.98e-5, theta=0.18, f=0.14, v0=6.39e-5, Cli=0.14, buf_type="linear", buf_b=19.11,
             Imax=3.33e-6, Km=0.0143, Cmin=0.0015, r0=0.0113, r1=0.268, t_end=8., L0=1370., k_growth=0.,
             grow_type="exp", has_hairs=True, n_hair=150., r_hair=5e-4, L_hair=0.094, L_hair_pct=100.,
             hair_lifetime=7., Imax_hair=3.33e-6, Km_hair=0.0143, Cmin_hair=0.0015)
    has_opt = "bc_root_surface" in m.solve_nst3(dict(p, t_end=0.01), n_nodes=40, n_steps=20)
    if not has_opt:
        r = m.solve_nst3(p, n_nodes=100, n_steps=2000); mx = float(np.max(np.abs(r["C_r0"])))
        report("extreme v0 (6.39e-5) blow-up case bounded", mx < 1.5*p["Cli"], f"max|Cl(r0)|={mx:.4g}"); return
    r = m.solve_nst3(dict(p, root_surface="extra", outer_r1="open"), n_nodes=100, n_steps=2000); mx = float(np.max(np.abs(r["C_r0"])))
    report("extreme v0 (6.39e-5), legacy options: bounded by 1.5*Cli", mx < 1.5*p["Cli"], f"max|Cl(r0)|={mx:.4g}")
    a_ = m.solve_nst3(dict(p), n_nodes=200, n_steps=2000); b2 = m.solve_nst3(dict(p), n_nodes=800, n_steps=4000)
    ma, mb = float(np.max(a_["C_r0"])), float(np.max(b2["C_r0"]))
    report("extreme v0 (6.39e-5), default options: finite, bounded, converged", np.isfinite(mb) and mb < 100*p["Cli"] and a_["clamp_steps"] == 0 and abs(ma/mb-1) < 0.10,
           f"max Cl(r0)/Cli = {ma/p['Cli']:.2f} (200 nodes) / {mb/p['Cli']:.2f} (800 nodes)  [physical accumulation: water enters solute-free at closed r1]")

def t_outdays(m):
    p = dict(BASE_T1, t_end=20.)
    r = m.solve_nst3(p, n_nodes=80, n_steps=2000, out_days=[0.0, 0.01, 0.02, 0.3])
    ok = np.allclose(r["profile_t"], [0, .01, .02, .3], atol=1e-9)
    ok0 = abs(r["profile_Cl"][0][0]/p["Cli"]-1) < 1e-12
    report("output days land exactly + t=0 profile is undepleted", ok and ok0, str(r["profile_t"]))

def t_hair_life(m):
    p = dict(BASE_T1, has_hairs=True)
    r = m.solve_nst3(dict(p, t_end=20.), n_nodes=80, n_steps=2000)
    af = np.asarray(r["hair_age_frac"]); t = np.asarray(r["t"])
    report("static root: hair age fraction 1 before day 7, 0 after", np.all(af[t < 6.9] == 1) and np.all(af[t > 7.1] == 0))
    r = m.solve_nst3(dict(p, k_growth=0.15, grow_type="exp", t_end=30.), n_nodes=80, n_steps=3000)
    exp = 1-math.exp(-0.15*7)
    report("exp growth: steady hair age fraction = 1-exp(-k*7)", abs(r["hair_age_frac"][-1]-exp) < 3e-3,
           f"got {r['hair_age_frac'][-1]:.4f} expected {exp:.4f}")

def t_density(m):
    p = dict(BASE_T1, r1_from_density=True, plants_per_m2=3., soil_depth_cm=10., L0=50000.)
    r = m.solve_nst3(p, n_nodes=80, n_steps=200, out_days=[0.0, 7.0])
    Lv = 50000.*3./(10000.*10.); exp = 1/math.sqrt(math.pi*Lv)
    report("r1 from root-length density", abs(r["profile_r"][0][-1]-exp) < 1e-6, f"got {r['profile_r'][0][-1]:.5f} expected {exp:.5f}")

def t_bufcurve(m):
    p = dict(BASE_T1, buf_b=19.11)
    cl = [0.0, 0.02, 0.05, 0.1, 0.14, 0.2, 0.3]
    a = m.solve_nst3(dict(p), n_nodes=100, n_steps=2000)["cum_uptake"][-1]
    b = m.solve_nst3(dict(p, buf_curve_cl=cl, buf_curve_ct=[19.11*c for c in cl]), n_nodes=100, n_steps=2000)["cum_uptake"][-1]
    report("measured buffer curve on a straight line == linear b", abs(a-b)/a < 5e-3, f"dev={abs(a-b)/a*100:.4f}%")

def t_sweep(m):
    print("   r0 sweep (r0 x10, n_hair x10, L0 /10, r1 x sqrt10) — total umol, 100 vs 1000 nodes")
    worst = 0.
    for i in range(5):
        s = 10.**i
        base = dict(BASE_T1, r0=0.0072*s, L0=10000./s, r1=1.8*math.sqrt(s), n_hair=440.*s)
        row = []
        for hairs in (False, True):
            v = []
            for nn in (100, 1000):
                r = m.solve_nst3(dict(base, has_hairs=hairs), n_nodes=nn, n_steps=2000, out_days=[7])
                v.append(r["cum_uptake"][-1]*base["L0"])
            worst = max(worst, abs(v[0]-v[1])/v[1]); row.append(v)
        print(f"   treatment {i+1}: r0={base['r0']:<8.4g} noRH 100/1000 = {row[0][0]:9.2f}/{row[0][1]:9.2f}   RH 100/1000 = {row[1][0]:9.2f}/{row[1][1]:9.2f}")
    report("r0 sweep: 100-node vs 1000-node agree within 5%", worst < 0.05, f"worst rel diff {worst*100:.2f}%")

def mass_balance(m, p, n_nodes=600, n_steps=4001):
    """Soil mass lost (b*Cl integrated over cylinder, per cm root) vs reported uptake."""
    q = dict(p, has_hairs=False, k_growth=0.)
    r = m.solve_nst3(q, n_nodes=n_nodes, n_steps=n_steps, out_days=[0.0, q["t_end"]])
    f = lambda i: TRAP(q["buf_b"]*r["profile_Cl"][i]*2*np.pi*r["profile_r"][i], r["profile_r"][i])
    dM = f(0)-f(-1); cu = r["cum_uptake"][-1]; cm = r["cum_massflow"][-1]
    return dM, cu, cm

def t_mass(m):
    print("   MASS BALANCE diagnostic (informational): dM = soil mass lost [umol/cm root];")
    print("   cu = reported MM uptake; cm = reported mass-flow term v0*C0 integral")
    print("   closure ratios: dM/cu  and  dM/(cu+cm)   (1.000 = closed)")
    for r0 in (0.0072, 0.72):
        for v0 in (0.0, 1.68e-6, 1e-4):
            p = dict(BASE_T1, r0=r0, r1=(1.8 if r0 < 0.1 else 3.0), v0=v0)
            dM, cu, cm = mass_balance(m, p)
            print(f"   r0={r0:<7} v0={v0:<8.3g} dM={dM:.5e} cu={cu:.5e} cm={cm:.5e}  dM/cu={dM/cu:.4f}  dM/(cu+cm)={dM/(cu+cm):.4f}")


# ======================= v2: PHYSICS TESTS (pass/fail on conservation + exact solution) =======================
from scipy import integrate, special
SODERHOF = [(1553,524),(705,57),(465,35),(365,34),(355,31),(290,24),(265,18),(235,11),(225,7.5),(195,6.8),
            (150,6.5),(115,6),(70,5.5),(45,5),(15,4.5),(0,4)]            # (CT, Cl) as in the professor's Excel
EULER = 0.5772156649015329

def cj_exact(a, kappa, t, b, Ci, xmin=1e-14):
    """Carslaw & Jaeger, perfect-sink cylinder in an infinite medium (C=0 at r=a, C=Ci elsewhere at t=0).
    Cumulative mass removed per cm root:  M = (8 b Ci/pi) * Int_0^inf (1-exp(-kappa u^2 t)) / (u^3 (J0^2(ua)+Y0^2(ua))) du.
    The integrand falls only like 1/(u ln^2 u) for u->0, so the tail below u_min is added analytically
    (J0^2+Y0^2 -> (4/pi^2) L^2, L = ln(x/2)+gamma).  Verified: planar limit for large a; independent log-r BDF reference."""
    def f(s):
        u = math.exp(s); x = u*a
        return (-math.expm1(-kappa*u*u*t))/(u**3*(special.j0(x)**2+special.y0(x)**2))*u
    lo = math.log(xmin/a); hi = math.log(400./math.sqrt(kappa*t)); pts = np.linspace(lo, hi, 12)
    val = sum(integrate.quad(f, pts[i], pts[i+1], limit=400, epsabs=0, epsrel=1e-10)[0] for i in range(11))
    val += math.pi*a/2./math.exp(hi)
    val += (math.pi**2/4.)*kappa*t/abs(math.log(xmin/2.)+EULER)
    return 8.*b*Ci/math.pi*val

def soil_loss(m, q, nn, ns, CT=None):
    """soil mass lost per cm root from the stored profiles; CT=None -> linear b*Cl"""
    r = m.solve_nst3(q, n_nodes=nn, n_steps=ns, out_days=[0.0, q["t_end"]])
    rr = r["profile_r"][-1]; C = r["profile_Cl"][-1]
    if CT is None: dM = TRAP(q["buf_b"]*(q["Cli"]-C)*2*np.pi*rr, rr)
    else:
        # nonlinear buffer: the conserved quantity is CT(Cl) summed over the solver's OWN cells
        # (node 0: [r0, r_face]; interior: face to face; last node carries no cell).  A trapezoid rule on CT(C(r))
        # is NOT used here: for very nonlinear CT (Freundlich N=0.001) it is O(h) wrong and looked like a mass error.
        n = len(rr); rf = 0.5*(rr[:-1]+rr[1:]); V = np.empty(n-1)
        V[0] = (rf[0]**2-q["r0"]**2)/2.; V[1:] = (rf[1:]**2-rf[:-1]**2)/2.
        dM = float(np.sum((CT(q["Cli"])-CT(C[:n-1]))*V)*2*np.pi)
    return dM, r

def t_analytic(m):
    """diffusion operator vs the EXACT solution (not against itself). Linear sink with h = Imax/Km = 1 cm/s (~perfect sink)."""
    b, Ci = BASE_T1["buf_b"], BASE_T1["Cli"]; kappa = BASE_T1["Dl"]*BASE_T1["theta"]*BASE_T1["f"]/b; T = 7*86400.
    for a, r1 in ((0.0072, 3.0), (0.72, 3.5)):
        p = dict(BASE_T1, v0=0., r0=a, r1=r1, Imax=1e6, Km=1e6, Cmin=0., has_hairs=False, k_growth=0.)
        dM, _ = soil_loss(m, p, 400, 2001); ex = cj_exact(a, kappa, T, b, Ci)
        report(f"exact Carslaw-Jaeger, r0={a}", abs(dM/ex-1) < 0.005, f"solver={dM:.5f} exact={ex:.5f} ratio={dM/ex:.4f}")

def t_mass_pure_diffusion(m):
    for r0 in (0.0072, 0.72):
        p = dict(BASE_T1, r0=r0, r1=(1.8 if r0 < 0.1 else 3.0), v0=0.)
        dM, cu, cm = mass_balance(m, p)
        report(f"mass balance v0=0, r0={r0}", abs(dM/cu-1) < 0.005, f"dM/cu={dM/cu:.4f}")

def t_mass_hairs(m):
    """root + root-hair uptake must equal the soil mass lost (v0=0, hairs on)"""
    p = dict(BASE_T1, has_hairs=True, v0=0., k_growth=0.)
    r = m.solve_nst3(p, n_nodes=400, n_steps=4001, out_days=[0.0, p["t_end"]])
    rr = r["profile_r"][-1]; C = r["profile_Cl"][-1]
    dM = TRAP(p["buf_b"]*(p["Cli"]-C)*2*np.pi*rr, rr); cu = r["cum_uptake_root"][-1]+r["cum_uptake_hair"][-1]
    report("mass balance with root hairs (v0=0)", abs(dM/cu-1) < 0.005,
           f"dM/(root+hair)={dM/cu:.4f}  hair share={r['cum_uptake_hair'][-1]/cu*100:.0f}%")

def t_mass_curve(m):
    """measured nonlinear buffer curve: conserved quantity is CT(Cl); slope held constant outside the measured range"""
    ct = np.array([c for c, _ in SODERHOF], float); cl = np.array([l for _, l in SODERHOF], float)
    o = np.argsort(cl); cl, ct = cl[o], ct[o]; seg = np.diff(ct)/np.diff(cl)
    def CT(C):
        C = np.asarray(C, float); out = np.interp(C, cl, ct)
        out = np.where(C < cl[0], ct[0]+seg[0]*(C-cl[0]), out)
        return np.where(C > cl[-1], ct[-1]+seg[-1]*(C-cl[-1]), out)
    for Cli in (0.112, 5.44):
        p = dict(BASE_T1, v0=0., r1=2.8, Cli=Cli, has_hairs=False, k_growth=0., buf_curve_cl=list(cl), buf_curve_ct=list(ct))
        dM, r = soil_loss(m, p, 600, 4001, CT)
        dM2, r2 = soil_loss(m, p, 600, 1001, CT)
        inside = cl[0] <= Cli <= cl[-1]
        report(f"mass balance, measured curve, Cli={Cli} ({'inside' if inside else 'OUTSIDE'} range)",
               abs(dM/r['cum_uptake'][-1]-1) < 0.005 and abs(dM2/r2['cum_uptake'][-1]-1) < 0.005,
               f"dM/cu={dM/r['cum_uptake'][-1]:.4f} (4001 steps) / {dM2/r2['cum_uptake'][-1]:.4f} (1001 steps)")

V_HT = [[0.025, 5.70e-3], [0.05, 7.00e-3], [0.075, 9.90e-3], [0.1, 1.40e-2], [0.125, 2.70e-2]]
def v_case(name):
    """inputs of Norbert's NST 3.0 runs V1 to V7 (protocol of 25 Nov 2026): cylinder r0 = 73 cm, theta 0.3, f 0.3, Imax on root and hairs 1.73e-5, Freundlich c = b * Cl^a"""
    cli, hairs, b, a = {"V1": (0.112, False, 188., None), "V2": (0.112, True, 188., None), "V3": (0.620, True, 40.5, None), "V4": (0.112, True, 62.2, 0.5),
                        "V5": (0.112, True, 40.7, 0.3), "V6": (0.620, True, 31.89, 0.5), "V7": (0.620, True, 28.98, 0.3)}[name]
    p = dict(Dl=1.98e-5, theta=0.3, f=0.3, v0=2.7e-7, Cli=cli, Imax=1.73e-5, Km=2.63e-2, Cmin=1.1e-3, r0=73., r1=74.8, t_end=7., L0=1., k_growth=0., grow_type="exp",
             r_hair=5e-4, hair_lifetime=0., has_hairs=hairs, imax_basis="total_surface", outer_r1="closed")
    if hairs: p["hair_table"] = V_HT
    p.update(buf_type="linear", buf_b=b) if a is None else p.update(buf_type="freundlich", buf_alpha=b, buf_N=a)
    return p

def t_mass_freundlich(m):
    """Freundlich buffer CT = alpha*Cl^N (Norbert's runs V4 and V5, no hairs): soil loss in CT must equal reported uptake (also vs time step)"""
    sets = [("V4 (b 62.2, N 0.5)", dict(v_case("V4"), has_hairs=False)), ("V5 (b 40.7, N 0.3)", dict(v_case("V5"), has_hairs=False))]
    for label, q0 in sets:
        a, N = q0["buf_alpha"], q0["buf_N"]; CT = lambda C, a=a, N=N: a*np.maximum(C, 1e-30)**N
        out = []
        for nn, ns in ((300, 1001), (300, 4001), (600, 4001)):
            dM, r = soil_loss(m, dict(q0, k_growth=0., t_end=7.), nn, ns, CT)
            out.append(dM/r["cum_uptake"][-1])
        report(f"mass balance, Freundlich {label}", all(abs(x-1) < 0.005 for x in out),
               "dM/cu = " + " / ".join(f"{x:.4f}" for x in out) + "  (300n/1001, 300n/4001, 600n/4001)")

CLAASSEN_DEPLETED = {'Dl': 1.98e-05, 'theta': 0.3, 'f': 0.27, 'v0': 1.68e-06, 'Cli': 0.112, 'buf_b': 14.6, 'buf_alpha': 1.0, 'buf_N': 0.5, 'Imax': 0.0001, 'Km': 0.04, 'Cmin': 0.002, 'r0': 0.0072, 'r1': 2.8, 't_end': 7.0, 'L0': 100.0, 'k_growth': 0.0, 'r_hair': 0.0005, 'L_hair': 0.025, 'L_hair_pct': 45.0, 'n_hair': 440.0, 'hair_lifetime': 7.0, 'Imax_hair': 0.0001, 'Km_hair': 0.04, 'Cmin_hair': 0.002, 'L_hair2': 0.05, 'L_hair2_pct': 30.0, 'L_hair3': 0.075, 'L_hair3_pct': 15.0, 'L_hair4': 0.1, 'L_hair4_pct': 8.0, 'L_hair5': 0.125, 'L_hair5_pct': 2.0, 'plants_per_m2': 0.0, 'soil_depth_cm': 0.0, 'buf_type': 'linear', 'grow_type': 'exp', 'has_hairs': True, 'r1_from_density': False, 'f_mode': 'manual', 'L_curve_days': None, 'L_curve_vals': None, 'theta_curve_days': None, 'theta_curve_vals': None, 'buf_curve_cl': None, 'buf_curve_ct': None}   # professor's Claassen "depleted" case (Imax=1e-4 + hairs: stiff early steps)

def t_substep_and_clip(m):
    """(a) the case where the zero-clamp used to fire is now handled by sub-stepping (no clamp, converged at 2000 steps);
       (b) clip_mass = mass created by clipping negative values: must be ~0 in all built-in presets."""
    p = dict(CLAASSEN_DEPLETED)
    r2 = m.solve_nst3(dict(p), n_nodes=200, n_steps=2000)
    if "clamp_steps" not in r2:
        print("   [info] this version has no sub-stepping / clip diagnostics"); return
    r8 = m.solve_nst3(dict(p), n_nodes=200, n_steps=8000)
    c2, c8 = r2["cum_uptake"][-1], r8["cum_uptake"][-1]
    report("stiff early steps: no clamp, 2000 vs 8000 steps agree within 0.5%",
           r2["clamp_steps"] == 0 and abs(c2/c8-1) < 0.005, f"diff={(c2/c8-1)*100:+.3f}%  substep steps={r2['substep_steps']} max={r2['max_substeps']}")
    worst = 0.
    for name, q in m.PRESETS.items():
        if "Blank" in name: continue
        r = m.solve_nst3(dict(q), n_nodes=100, n_steps=1500); worst = max(worst, r["clip_mass"]/max(r["cum_uptake"][-1], 1e-30))
    report("built-in presets: mass created by clipping < 0.01% of uptake", worst < 1e-4, f"worst clip_mass/cu = {worst:.2e}")

def t_dt_independence(m):
    """total uptake must not depend on the time step (the old explicit-flux bookkeeping was first order in dt)"""
    for pat in ("anion", "spinach – linear b – no root hairs"):
        nm = [k for k in m.PRESETS if pat in k][0]; p = m.PRESETS[nm]
        a = m.solve_nst3(dict(p), n_nodes=100, n_steps=750)["cum_uptake"][-1]; b = m.solve_nst3(dict(p), n_nodes=100, n_steps=6000)["cum_uptake"][-1]
        report(f"time-step independence 750 vs 6000 steps: {nm[:34]}", abs(a/b-1) < 0.005, f"diff={(a/b-1)*100:+.2f}%")

def t_mass_convective(m):
    """v0 > 0: with uptake = MM influx only and a closed r1 the soil loss must equal the reported uptake for EVERY v0"""
    b = BASE_T1["buf_b"]; lin = lambda C: b*np.asarray(C, float)
    probe = m.solve_nst3(dict(BASE_T1, t_end=0.01), n_nodes=40, n_steps=20)
    if "bc_root_surface" not in probe:
        print("   [info] this version has no boundary options (v0>0 balance is not expected to close)"); return
    for r0, r1 in ((0.0072, 1.8), (0.72, 3.0)):
        res = []
        for v0 in (1.68e-6, 1e-4):
            dM, r = soil_loss(m, dict(BASE_T1, r0=r0, r1=r1, v0=v0, has_hairs=False, k_growth=0.), 600, 4001, lin)
            res.append(dM/r["cum_uptake"][-1])
        report(f"mass balance v0>0 ({probe['bc_root_surface']}+{probe['bc_outer_r1']}), no hairs, r0={r0}",
               all(abs(x-1) < 0.005 for x in res), "dM/cu = " + " / ".join(f"{x:.4f}" for x in res) + "  (v0 = 1.68e-6 / 1e-4)")
    res = []
    for v0 in (1.68e-6, 1e-4):
        p = dict(BASE_T1, has_hairs=True, v0=v0, k_growth=0.)
        r = m.solve_nst3(p, n_nodes=400, n_steps=4001, out_days=[0.0, p["t_end"]])
        rr = r["profile_r"][-1]; C = r["profile_Cl"][-1]; n = len(rr); rf = 0.5*(rr[:-1]+rr[1:]); V = np.empty(n-1)
        V[0] = (rf[0]**2-p["r0"]**2)/2.; V[1:] = (rf[1:]**2-rf[:-1]**2)/2.
        dM = float(np.sum(b*(p["Cli"]-C[:n-1])*V)*2*np.pi); res.append(dM/(r["cum_uptake_root"][-1]+r["cum_uptake_hair"][-1]))
    report("mass balance v0>0 with root hairs", all(abs(x-1) < 0.005 for x in res), "dM/(root+hair) = " + " / ".join(f"{x:.4f}" for x in res))

def t_mass_open_inflow(m):
    """open / constant-concentration r1: soil loss = uptake - solute that entered through r1 (result['inflow_r1'])"""
    probe = m.solve_nst3(dict(BASE_T1, t_end=0.01), n_nodes=40, n_steps=20)
    if "inflow_r1" not in probe: print("   [info] no inflow_r1 bookkeeping in this version"); return
    b = BASE_T1["buf_b"]; lin = lambda C: b*np.asarray(C, float)
    for ro in ("open", "const"):
        res = []; share = []
        for r0, r1 in ((0.0072, 1.8), (0.72, 3.0)):
            for v0 in (1.68e-6, 1e-4):
                dM, r = soil_loss(m, dict(BASE_T1, r0=r0, r1=r1, v0=v0, has_hairs=False, k_growth=0., outer_r1=ro), 600, 4001, lin)
                cu = r["cum_uptake"][-1]; res.append(dM/(cu-r["inflow_r1"])); share.append(r["inflow_r1"]/cu)
        report(f"mass balance incl. inflow at r1 (supply+{ro}): soil loss = uptake - inflow", all(abs(x-1) < 0.005 for x in res),
               "ratio = " + " / ".join(f"{x:.4f}" for x in res) + "   inflow/uptake = " + " / ".join(f"{x:.2f}" for x in share))

def t_legacy_options(m):
    """the old formulations stay selectable and unchanged (extra v0*C0 sink + open r1 = v4.0/ChatGPT: closure 0.271 at v0=1e-4)"""
    probe = m.solve_nst3(dict(BASE_T1, t_end=0.01), n_nodes=40, n_steps=20)
    if "bc_root_surface" not in probe: return
    p = dict(BASE_T1, v0=1e-4, r0=0.0072, r1=1.8, has_hairs=False, k_growth=0., root_surface="extra", outer_r1="open")
    dM, r = soil_loss(m, p, 600, 4001, lambda C: BASE_T1["buf_b"]*np.asarray(C, float)); x = dM/r["cum_uptake"][-1]
    ok_c = True
    for ro in ("const",):
        rc = m.solve_nst3(dict(BASE_T1, root_surface="supply", outer_r1=ro), n_nodes=100, n_steps=1000)
        ok_c = ok_c and np.isfinite(rc["cum_uptake"][-1]) and rc["cum_uptake"][-1] > 0
    report("legacy options selectable (extra+open reproduces 0.271; const runs)", abs(x-0.2712) < 0.01 and ok_c, f"dM/cu={x:.4f}")

def t_hair_grid(m):
    """root-hair uptake must converge smoothly with the grid (cell-coverage of the hair zone, no node-position jumps):
       100 nodes within 1.0% and 400 nodes within 0.5% of the 1600-node value, for two of Norbert's NST 3.0 runs and the spinach example"""
    cases = (("NST3 run V3 (linear b)", None, 7., "V3"), ("NST3 run V4 (Freundlich 0.5)", None, 7., "V4"), ("P spinach", ("spinach", "with root hairs"), 10., None))
    for label, pat, t, vn in cases:
        p = dict(v_case(vn), t_end=t) if vn else dict([v for k, v in m.PRESETS.items() if all(x in k for x in pat)][0], t_end=t)
        h1600 = m.solve_nst3(dict(p), n_nodes=1600, n_steps=4000)["cum_uptake_hair"][-1]
        e100 = m.solve_nst3(dict(p), n_nodes=100, n_steps=4000)["cum_uptake_hair"][-1]/h1600-1
        e400 = m.solve_nst3(dict(p), n_nodes=400, n_steps=4000)["cum_uptake_hair"][-1]/h1600-1
        report(f"hair uptake grid convergence: {label}", abs(e100) < 0.01 and abs(e400) < 0.005, f"100 nodes {e100*100:+.2f}%, 400 nodes {e400*100:+.2f}% vs 1600 nodes")

def t_syring_paper(m):
    """Syring & Claassen (2000), Table 1 and Fig. 1: the quasi-stationary routine must reproduce the published Ca0 and J_r,
       and agree with the numerical solver where the paper says it does (curve 1: roots work at Imax until depletion)"""
    J, K, a, Ci, b, x = 1.49e-6, 1.00e-3, 1.5e-2, 8.57, 0.25, 0.178
    paper = {1: (4.328e-6, 8.53, 99.9), 2: (2.0e-8, 2.40e-2, 96.0), 3: (1.0e-8, 9.28e-4, 48.1)}
    ok = True; det = []
    for c, (D, ca0_p, jr_p) in paper.items():
        p = dict(Dl=D*b, theta=1., f=1., v0=0., Cli=Ci, buf_type="linear", buf_b=b, Imax=J, Km=K, Cmin=0., r0=a, r1=x, t_end=35.,
                 L0=1., k_growth=0., grow_type="exp", has_hairs=False)
        sy = m.syring_quasi_stat(p, n_t=351)
        jr = sy["Ca0"]/(K+sy["Ca0"])*100
        ok = ok and abs(sy["Ca0"]/ca0_p-1) < 0.005 and abs(jr-jr_p) < 0.15; det.append(f"curve {c}: Ca0 {sy['Ca0']:.3g} (paper {ca0_p:.3g}), Jr {jr:.1f}% (paper {jr_p}%)")
        if c == 1:
            r = m.solve_nst3(dict(p), n_nodes=400, n_steps=3000); amount = b*Ci*np.pi*(x*x-a*a)
            for d in (5, 10, 15):
                fn = r["cum_uptake"][int(np.argmin(abs(r["t"]-d)))]/amount; fs = sy["cum_uptake"][int(np.argmin(abs(sy["t"]-d)))]/amount
                ok = ok and abs(fs/fn-1) < 0.03
    report("Syring-Claassen quasi-stationary routine reproduces the paper (Table 1) and curve 1", ok, "; ".join(det))

def t_hair_modes(m):
    """hair sink with the concentration AT the hair surface (hair_mode syring / baldwin):
       (a) conserves mass, (b) never takes up more than the 'local' sink, (c) equals it when hair uptake is weak"""
    probe = m.solve_nst3(dict(BASE_T1, t_end=0.01), n_nodes=40, n_steps=20)
    if "bc_hair_mode" not in probe: print("   [info] no hair_mode option in this version"); return
    sp = dict([v for k, v in m.PRESETS.items() if "spinach" in k and "with root hairs" in k][0], t_end=10., v0=0.)
    b = sp["buf_b"]; ok_mb = True; ok_le = True; det = []
    loc = m.solve_nst3(dict(sp, hair_mode="local"), n_nodes=300, n_steps=3000)["cum_uptake_hair"][-1]
    for mode in ("syring", "baldwin"):
        r = m.solve_nst3(dict(sp, hair_mode=mode), n_nodes=300, n_steps=4001, out_days=[0.0, 10.])
        rr = r["profile_r"][-1]; C = r["profile_Cl"][-1]; n = len(rr); rf = 0.5*(rr[:-1]+rr[1:]); V = np.empty(n-1)
        V[0] = (rf[0]**2-sp["r0"]**2)/2.; V[1:] = (rf[1:]**2-rf[:-1]**2)/2.
        dM = float(np.sum(b*(sp["Cli"]-C[:n-1])*V)*2*np.pi); cu = r["cum_uptake_root"][-1]+r["cum_uptake_hair"][-1]
        ok_mb = ok_mb and abs(dM/cu-1) < 0.005; ok_le = ok_le and r["cum_uptake_hair"][-1] <= loc*1.000001; det.append(f"{mode}: balance {dM/cu:.4f}, hairs {(r['cum_uptake_hair'][-1]/loc-1)*100:+.1f}% vs local")
    report("hair modes syring/baldwin: mass balance closes and hair uptake <= local sink", ok_mb and ok_le, "; ".join(det))
    weak = dict(sp, Imax_hair=1e-12, Imax=1e-12)
    a = m.solve_nst3(dict(weak, hair_mode="local"), n_nodes=200, n_steps=1000)["cum_uptake_hair"][-1]
    c = m.solve_nst3(dict(weak, hair_mode="syring"), n_nodes=200, n_steps=1000)["cum_uptake_hair"][-1]
    report("hair mode syring equals local sink for weak uptake", abs(c/a-1) < 1e-3, f"ratio {c/a:.6f}")

def t_hair_table(m):
    """root-hair density as a table of half distances r_h1 (old NST input): a table that describes the same hairs as one length
       class gives the identical result; displayed hair/root surface ratio is n*r_h*L/r0 (no factor 1/2)"""
    probe = m.solve_nst3(dict(BASE_T1, t_end=0.01), n_nodes=40, n_steps=20)
    if "hair_table_n" not in probe: print("   [info] no hair_table option in this version"); return
    sp = dict([v for k, v in m.PRESETS.items() if "spinach" in k and "with root hairs" in k][0], t_end=10., v0=0., hair_lifetime=0., hair_mode="local")
    N, L = 210., 0.062; r0 = sp["r0"]; r1h = math.sqrt(((r0+L)**2-r0**2)/(N*L))
    cls = dict(sp, n_hair=N, L_hair=L, L_hair_pct=100., L_hair2_pct=0., L_hair3_pct=0., L_hair4_pct=0., L_hair5_pct=0.)
    a = m.solve_nst3(dict(cls), n_nodes=300, n_steps=2000); b = m.solve_nst3(dict(cls, hair_table=[[L, r1h]]), n_nodes=300, n_steps=2000)
    same = abs(b["cum_uptake"][-1]/a["cum_uptake"][-1]-1) < 1e-6 and abs(b["cum_uptake_hair"][-1]/a["cum_uptake_hair"][-1]-1) < 1e-6
    ratio = N*sp["r_hair"]*L/r0
    report("hair table equals the same hairs given as one length class; A_h/A_r = n*r_h*L/r0", same and abs(a["hair_ratio"]/ratio-1) < 1e-9 and abs(b["hair_ratio"]/ratio-1) < 1e-9,
           f"total {b['cum_uptake'][-1]:.5e} vs {a['cum_uptake'][-1]:.5e}; ratio {a['hair_ratio']:.4f} (expected {ratio:.4f})")

def t_buffer_pairs(m):
    """E-NST input scheme: the buffer is derived from measured (cl, c) pairs instead of being typed in as b"""
    if not hasattr(m, "derived_inputs"): print("   [info] no buffer_pairs input in this version"); return
    base = {k: v for k, v in BASE_T1.items() if k not in ("buf_type", "buf_b", "Cli")}
    ref = m.solve_nst3(dict(BASE_T1, v0=0.), n_nodes=150, n_steps=1500)["cum_uptake"][-1]
    one = m.solve_nst3(dict(base, v0=0., buffer_pairs=[[0.112, 0.112*50.5]]), n_nodes=150, n_steps=1500)["cum_uptake"][-1]
    report("one (cl, c) pair = linear buffer b = c/cl, Cli = cl", abs(one/ref-1) < 1e-10, f"{one:.6e} vs {ref:.6e}")
    cl = np.array([0.02, 0.05, 0.1, 0.2, 0.4, 0.8]); c = 475.*cl**0.3
    d = m._apply_buffer_pairs(dict(base, Cli=0.112, buffer_pairs=[[a, b] for a, b in zip(cl, c)], buffer_model="freundlich"))
    pa = dict(base, v0=0., Cli=0.112, buf_type="freundlich", buf_alpha=475., buf_N=0.3)
    pb = dict(base, v0=0., Cli=0.112, buffer_pairs=[[a, b] for a, b in zip(cl, c)], buffer_model="freundlich")
    ua = m.solve_nst3(pa, n_nodes=150, n_steps=1500)["cum_uptake"][-1]; ub = m.solve_nst3(pb, n_nodes=150, n_steps=1500)["cum_uptake"][-1]
    report("Freundlich fit of pairs recovers alpha, N and gives the same uptake", abs(d["buf_alpha"]/475-1) < 1e-9 and abs(d["buf_N"]-0.3) < 1e-9 and abs(ub/ua-1) < 1e-9,
           f"alpha={d['buf_alpha']:.4f}, N={d['buf_N']:.5f}")
    line = [[x, 50.5*x] for x in (0.02, 0.1, 0.3)]
    ui = m.solve_nst3(dict(base, v0=0., Cli=0.112, buffer_pairs=line, buffer_model="interp"), n_nodes=150, n_steps=1500)["cum_uptake"][-1]
    report("interpolation of pairs on a straight line = linear buffer", abs(ui/ref-1) < 1e-9, f"dev {abs(ui/ref-1):.1e}")
    di = m.derived_inputs(dict(base, buffer_pairs=[[0.112, 0.112*50.5]], theta=0.3, f=0.27))
    De_exp = 1.98e-5*0.3*0.27/50.5
    report("derived inputs: De = Dl*theta*f/b, f from theta when requested", abs(di["De"]/De_exp-1) < 1e-9 and abs(m.derived_inputs(dict(base, buffer_pairs=[[0.112, 5.656]], f=None))["f"]-(1.58*0.3-0.17)) < 1e-12,
           f"De={di['De']:.4e} cm2/s, b(Cli)={di['b_at_Cli']:.2f}")

def t_enst_input(m):
    """E-NST input file v1: hair counts per segment, origin point for measured buffer points, nested JSON <-> flat parameters"""
    if not hasattr(m, "enst_to_flat"): print("   [info] no E-NST input file support in this version"); return
    segs = [[0.025, 440.], [0.05, 268.4], [0.075, 140.8], [0.1, 70.4], [0.125, 17.6]]
    base = dict(Dl=1.98e-5, theta=0.3, f=0.304, v0=2.7e-7, Cli=0.62, buf_type="linear", buf_b=11.3, Imax=1.73e-5, Km=2.63e-2, Cmin=1.1e-3,
                r0=0.0073, r1=1.8073, t_end=7., L0=1., k_growth=0., grow_type="exp", has_hairs=True, r_hair=5e-4, hair_lifetime=0., outer_r1="sealed")
    r0 = base["r0"]; dp = 0.; tab = []
    for d, n in segs:
        tab.append([d, math.sqrt(((r0+d)**2-(r0+dp)**2)/(n*(d-dp)))]); dp = d
    a = m.solve_nst3(dict(base, hair_table=tab), n_nodes=200, n_steps=800); b = m.solve_nst3(dict(base, hair_segments=segs), n_nodes=200, n_steps=800)
    report("hair counts per segment = the same hairs as a table of half distances", abs(a["cum_uptake"][-1]/b["cum_uptake"][-1]-1) < 1e-12 and abs(a["hair_ratio"]/b["hair_ratio"]-1) < 1e-12,
           f"total {b['cum_uptake'][-1]:.6e}, A_h/A_r {b['hair_ratio']:.3f}")
    pairs = [[0.112, 3.983], [0.62, 6.98], [5.44, 18.428]]
    q = dict(base, buffer_pairs=pairs, buffer_model="interp", buffer_through_origin=True)
    sl0 = float(m.buffer_power_at(q, 0.05)); sl1 = float(m.buffer_power_at(q, 0.3)); c_orig = float(m.buffer_total_at(q, 1e-9))
    report("three-step buffer through the origin: slope below the first pair = c/cl, c(0) = 0", abs(sl0-3.983/0.112) < 1e-3 and abs(sl1-(6.98-3.983)/(0.62-0.112)) < 1e-3 and c_orig < 1e-6,
           f"b(0.05)={sl0:.2f}, b(0.3)={sl1:.2f}")
    d = {"enst_input_version": "1.0", "run_name": "t", "uptake": {"max_influx": 1.73e-5, "michaelis_constant": 2.63e-2, "minimum_concentration": 1.1e-3},
         "soil_transport": {"diffusion_coefficient_in_water": 1.98e-5, "water_content": 0.3, "impedance_factor": {"mode": "auto"}, "water_flux_at_root_surface": 2.7e-7,
                            "initial_solution_concentration": 0.62, "buffer": {"model": "linear", "through_origin": True, "pairs": [{"cl": 0.62, "c": 6.98}]}},
         "root_morphology": {"root_cylinder": {"radius": 0.0073, "half_distance_to_neighbour": {"root_length": 100., "soil_volume": 100.*math.pi*1.8073**2}, "length": 1, "growth": {"type": "none"}},
                             "root_hairs": {"include": True, "radius": 5e-4, "density": {"segments": [{"to_cm": x, "hairs_per_cm": y} for x, y in segs]}}},
         "run": {"duration_days": 7, "output_days": [1, 4, 7], "boundary_r1": "pot_field", "numerics": {"radial_nodes": 200, "time_steps": 800}}}
    p1 = m.enst_to_flat(d); d2 = m.flat_to_enst(p1); p2 = m.enst_to_flat(d2)
    keys = ("Imax", "Km", "Cmin", "Dl", "theta", "f", "v0", "Cli", "r0", "r1", "t_end", "outer_r1", "has_hairs", "hair_segments", "buffer_pairs", "_sim_out_days")
    same = all(p1[k] == p2[k] or (isinstance(p1[k], float) and abs(p1[k]/p2[k]-1) < 1e-12) for k in keys)
    u1 = m.solve_nst3(dict(p1), n_nodes=200, n_steps=800)["cum_uptake"][-1]; u2 = m.solve_nst3(dict(p2), n_nodes=200, n_steps=800)["cum_uptake"][-1]
    report("E-NST input file: nested -> flat -> nested -> flat is lossless; r1 from root length and soil volume; f by Barraclough-Tinker",
           same and abs(u1/u2-1) < 1e-12 and abs(p1["f"]-(1.58*0.3-0.17)) < 1e-12 and abs(p1["r1"]-1.8073) < 1e-9, f"uptake {u1:.6e}")

def t_planar(m):
    """planar geometry (paper): exact planar solution, mass balance (also nonlinear buffer), 73 cm cylinder stand-in, hair ratio, refinement"""
    probe = m.solve_nst3(dict(BASE_T1, t_end=0.01, geometry="planar", planar_thickness=1.0), n_nodes=40, n_steps=20)
    if probe.get("geometry") != "planar": print("   [info] no planar geometry in this version"); return
    TH = 0.25; F = 1.58*TH-0.17; Dl = 1.98e-5; b = 11.258; Ci = 0.62; kappa = Dl*TH*F/b; T = 7*86400.
    def fv_loss(p, r):
        x = np.asarray(r["profile_r"][-1]); C = np.asarray(r["profile_Cl"][-1]); rf = 0.5*(x[:-1]+x[1:]); V = np.empty(len(x)-1); V[0] = rf[0]-x[0]; V[1:] = rf[1:]-rf[:-1]
        return float(np.sum((m.buffer_total_at(p, p["Cli"])-m.buffer_total_at(p, C[:-1]))*V))
    p = dict(Dl=Dl, theta=TH, f=F, v0=0., Cli=Ci, buf_type="linear", buf_b=b, Imax=1e6, Km=1e6, Cmin=0., r0=0.0073, t_end=7., L0=1., k_growth=0., grow_type="exp",
             has_hairs=False, geometry="planar", planar_thickness=3.0, r1=3.0073, outer_r1="closed")
    r = m.solve_nst3(dict(p), n_nodes=800, n_steps=2000, out_days=[0., 7.]); exact = 2*b*Ci*math.sqrt(kappa*T/math.pi); ratio = fv_loss(p, r)/exact
    report("planar geometry: perfect-sink uptake equals the exact planar solution 2*b*Ci*sqrt(kappa*t/pi)", abs(ratio-1) < 1e-3, f"ratio {ratio:.5f}")
    SEG = [[0.025, 440.], [0.05, 268.4], [0.075, 140.8], [0.1, 70.4], [0.125, 17.6]]; LV = [[0.112, 3.983], [0.62, 6.98], [5.44, 18.428]]
    def paper(kind, model, **kw):
        q = dict(Dl=Dl, theta=TH, f=F, v0=2.7e-7, Cli=0.62, Imax=1.73e-5, Km=2.63e-2, Cmin=1.1e-3, t_end=7., L0=1., k_growth=0., grow_type="exp", r_hair=5e-4, hair_lifetime=0., has_hairs=True)
        q.update(buffer_pairs=[[0.62, 6.98]], buffer_model="linear") if model == "one" else q.update(buffer_pairs=LV, buffer_model="interp", buffer_through_origin=True)
        if kind == "planar": q.update(geometry="planar", r0=0.0073, planar_thickness=1.8, r1=1.8073, outer_r1="closed", hair_segments=SEG)
        else: q.update(r0=73., r1=74.8, outer_r1="closed", hair_segments=[[d, n*1e4] for d, n in SEG])
        q.update(kw); return q
    worst = 0.; det = []
    for model in ("one", "3step"):
        for bc in ("closed", "sealed"):
            for v0 in (2.7e-7, 1e-4):
                q = paper("planar", model, outer_r1=bc, v0=v0); rr = m.solve_nst3(dict(q), n_nodes=800, n_steps=4000, out_days=[0., 7.])
                cl = fv_loss(q, rr)/(rr["cum_uptake_root"][-1]+rr["cum_uptake_hair"][-1]); worst = max(worst, abs(cl-1))
    report("planar mass balance with hairs: closed and sealed boundary, one pair and 3-step buffer, v0 = 2.7e-7 and 1e-4", worst < 0.005, f"worst deviation {worst*100:.3f}%")
    qp = paper("planar", "3step"); qc = paper("cyl", "3step")
    rp = m.solve_nst3(dict(qp), n_nodes=800, n_steps=4000); rc = m.solve_nst3(dict(qc), n_nodes=800, n_steps=4000)
    rat = rc["cum_uptake"][-1]/(2*math.pi*73.)/rp["cum_uptake"][-1]
    report("planar model agrees with the 73 cm cylinder stand-in (per cm2 of root surface)", abs(rat-1) < 0.01, f"cylinder/planar = {rat:.4f}")
    rcy = m.solve_nst3(dict(paper("cyl", "one"), r0=0.0073, r1=1.8073, hair_segments=SEG), n_nodes=100, n_steps=200)
    dpl = m.flat_to_enst(dict(m.enst_to_flat(dict(m.flat_to_enst(qp), run=dict(m.flat_to_enst(qp)["run"])))))
    p_back = m.enst_to_flat(m.flat_to_enst(qp)); ok_geo = p_back.get("geometry") == "planar" and abs(p_back["planar_thickness"]-1.8) < 1e-12
    report("E-NST input file carries the planar geometry and slab thickness (round trip)", ok_geo, f"thickness {p_back.get('planar_thickness')}")
    report("hair/root surface ratio is the same in planar and cylindrical geometry (hairs per cm root / root radius)", abs(rcy["hair_ratio"]/rp["hair_ratio"]-1) < 1e-9, f"{rp['hair_ratio']:.4f}")
    ref = m.solve_nst3(dict(qp), n_nodes=1600, n_steps=12800)["cum_uptake"][-1]
    a = m.solve_nst3(dict(qp), n_nodes=800, n_steps=6400)["cum_uptake"][-1]; c = m.solve_nst3(dict(qp), n_nodes=800, n_steps=400)["cum_uptake"][-1]
    report("planar nonlinear (3-step) buffer: refinement; 800 nodes / 6400 steps within 0.1 %", abs(a/ref-1) < 1e-3, f"6400 steps {(a/ref-1)*100:+.3f}%, 400 steps {(c/ref-1)*100:+.2f}% (vs 1600 nodes / 12800 steps)")

def t_hair_beta_imax(m):
    """beta of the hair diffusion resistance multiplies (Syring & Claassen 2000, Eq. 13); Imax per root cylinder is spread over cylinder + hair surface"""
    if not hasattr(m, "_hair_beta"): print("   [info] no _hair_beta in this version"); return
    a = 5e-4; worst = 0.; wb = 0.
    rng = np.random.default_rng(3)
    for _ in range(200):
        x = rng.uniform(0.005, 0.15); Ci = 10**rng.uniform(-3, 0.5); K = 10**rng.uniform(-3, -1); J = 10**rng.uniform(-6, -4.5); Deb = 10**rng.uniform(-7, -5.5)
        q = x**2/2*math.log(x/a)-0.25*(x**2-a**2); s_ = 0.5*(x**2-a**2); wb = max(wb, abs(float(m._hair_beta(x, a, "baldwin"))/(q/s_)-1))
        g = a*J*q/(Deb*s_); Ca0 = (Ci-K-g)/2+math.sqrt((Ci-K-g)**2/4+K*Ci)
        F, _ = m._hair_surface_flux(np.array([Ci]), J, K, 0., g); worst = max(worst, abs(float(F[0])/(J*Ca0/(K+Ca0))-1))
    report("hair sink: beta = q/s and the hair flux equals Eq. 13 of Syring & Claassen (2000) (200 random parameter sets)", worst < 1e-9 and wb < 1e-12, f"beta dev {wb:.1e}, flux dev {worst:.1e}")
    SEG = [[0.025, 440.], [0.05, 268.4], [0.075, 140.8], [0.1, 70.4], [0.125, 17.6]]
    base = dict(Dl=1.98e-5, theta=0.3, f=0.304, v0=2.7e-7, Cli=0.62, buf_type="linear", buf_b=11.3, Imax=1.73e-5, Km=2.63e-2, Cmin=1.1e-3, r0=0.0073, r1=1.8073, t_end=7., L0=1.,
                k_growth=0., grow_type="exp", r_hair=5e-4, hair_lifetime=0., outer_r1="sealed")
    nh = m.solve_nst3(dict(base, has_hairs=False), n_nodes=400, n_steps=400)["cum_uptake"][-1]
    rh = m.solve_nst3(dict(base, has_hairs=True, hair_segments=SEG, hair_mode="baldwin"), n_nodes=200, n_steps=800, out_days=[0., 1., 7.])
    eff = 1.73e-5/(1.+rh["hair_ratio"]); i0 = float(np.asarray(rh["uptake_rate_root"])[0]); exp0 = eff*(0.62-1.1e-3)/(2.63e-2+0.62-1.1e-3)
    report("Imax per root cylinder: Imax_eff = Imax/(1 + A_h/A_r) for cylinder and hairs; no-hair run keeps Imax (0.4488 umol/cm at 7 d)",
           abs(rh["imax_effective"]/eff-1) < 1e-12 and abs(nh-0.44879) < 1e-4 and abs(i0/exp0-1) < 0.02, f"Imax_eff {rh['imax_effective']:.3e} (A_h/A_r {rh['hair_ratio']:.3f}), no hairs {nh:.5f}, influx at t=0 {i0:.3e} vs {exp0:.3e}")
    tot_b = m.solve_nst3(dict(base, has_hairs=True, hair_segments=SEG, imax_basis="total_surface"), n_nodes=200, n_steps=800)
    report("imax_basis = total_surface keeps Imax unchanged (for comparisons with NST 3.0 inputs)", abs(tot_b["imax_effective"]-1.73e-5) < 1e-18, f"{tot_b['imax_effective']:.3e}")

def t_enst_v12(m):
    """input file v1.2: DAP time axis, ion default, f guard, Imax per cm root, buffer model words, root length density"""
    if not hasattr(m, "ION_DATA"): print("   [info] no v1.2 input features in this version"); return
    SEG = [{"to_cm": 0.025, "hairs_per_cm": 440.}, {"to_cm": 0.05, "hairs_per_cm": 268.4}, {"to_cm": 0.075, "hairs_per_cm": 140.8}, {"to_cm": 0.1, "hairs_per_cm": 70.4}, {"to_cm": 0.125, "hairs_per_cm": 17.6}]
    d = {"enst_input_version": "1.0", "ion": "K", "treatment": "native (K2)", "uptake": {"max_influx": 1.73e-5, "michaelis_constant": 2.63e-2, "minimum_concentration": 1.1e-3},
         "soil_transport": {"water_content": 0.25, "impedance_factor": {"mode": "auto"}, "water_flux_at_root_surface": 2.7e-7, "bulk_density": 1.35, "initial_solution_concentration": 0.62,
                            "buffer": {"model": "one_value", "pairs": [{"cl": 0.62, "c": 6.98}]}},
         "root_morphology": {"root_cylinder": {"radius": 0.0073, "half_distance_to_neighbour": {"root_length_density": 1./(math.pi*1.8073**2)}, "length": 1, "growth": {"type": "none"}},
                             "root_hairs": {"include": True, "radius": 5e-4, "density": {"segments": SEG}}},
         "run": {"start_DAP": 2, "end_DAP": 7, "output_DAP": [4, 7], "boundary_r1": "sealed", "numerics": {"radial_nodes": 200, "time_steps": 800}}}
    p = m.enst_to_flat(d)
    ok_dap = abs(p["t_end"]-5) < 1e-12 and p["_sim_out_days"] == "2, 5" and abs(p["Dl"]-1.98e-5) < 1e-18 and abs(p["r1"]-1.8073) < 1e-9 and p["treatment"] == "native (K2)"
    r1 = m.solve_nst3(dict(p), n_nodes=200, n_steps=800); r2 = m.solve_nst3(dict(p, t_end=5.), n_nodes=200, n_steps=800)
    report("input file: DAP time axis (start 2, end 7 -> 5 days; outputs 4 and 7 DAP -> 2 and 5 days), ion default Dl, r1 from root length density", ok_dap and abs(r1["cum_uptake"][-1]/r2["cum_uptake"][-1]-1) < 1e-12, f"t_end {p['t_end']}, outputs {p['_sim_out_days']}")
    bad = dict(d); bad["soil_transport"] = dict(d["soil_transport"], water_content=0.10)
    try: m.enst_to_flat(bad); raised = False
    except ValueError: raised = True
    report("guard: f below zero (theta 0.10 with Barraclough-Tinker) is refused with a clear message", raised, "ValueError")
    q = dict(p, hair_segments=[[x["to_cm"], x["hairs_per_cm"]] for x in SEG], t_end=7.)
    a = m.solve_nst3(dict(q, imax_basis="cylinder"), n_nodes=150, n_steps=400); b = m.solve_nst3(dict(q, Imax=1.73e-5*2*math.pi*0.0073, imax_basis="per_cm_root"), n_nodes=150, n_steps=400)
    report("Imax given per cm root equals the same capacity given per cylinder surface", abs(a["cum_uptake"][-1]/b["cum_uptake"][-1]-1) < 1e-12 and abs(a["imax_effective"]/b["imax_effective"]-1) < 1e-12, f"Imax_eff {b['imax_effective']:.3e}")
    n1 = m.flat_to_enst(p)["soil_transport"]["buffer"]["model"]
    d3 = dict(d); d3["soil_transport"] = dict(d["soil_transport"], buffer={"model": "measured_points", "through_origin": True, "pairs": [{"cl": 0.112, "c": 3.983}, {"cl": 0.62, "c": 6.98}, {"cl": 5.44, "c": 18.428}]})
    n3 = m.flat_to_enst(m.enst_to_flat(d3))["soil_transport"]["buffer"]["model"]
    report("buffer model words: one pair -> one_value, several measured pairs -> measured_points", n1 == "one_value" and n3 == "measured_points", f"{n1}, {n3}")

def t_surface_ratio(m):
    """planar surface ratio A_r/A_p: a = 1 reproduces the earlier planar results; saturated uptake approaches Imax*a*t; buffer power at Cli in De"""
    if not hasattr(m, "enst_to_flat"): print("   [info] no E-NST input in this version"); return
    SEG = [{"to_cm": 0.025, "hairs_per_cm": 440.}, {"to_cm": 0.05, "hairs_per_cm": 268.4}, {"to_cm": 0.075, "hairs_per_cm": 140.8}, {"to_cm": 0.1, "hairs_per_cm": 70.4}, {"to_cm": 0.125, "hairs_per_cm": 17.6}]
    d = {"enst_input_version": "1.0", "ion": "K", "treatment": "untreated", "uptake": {"max_influx": 1.73e-5, "michaelis_constant": 2.63e-2, "minimum_concentration": 1.1e-3},
         "soil_transport": {"water_content": 0.25, "impedance_factor": {"mode": "auto"}, "water_flux_at_root_surface": 2.7e-7, "bulk_density": 1.35, "initial_solution_concentration": 0.62,
                            "buffer": {"model": "measured_points", "through_origin": True, "pairs": [{"cl": 0.112, "c": 3.983}, {"cl": 0.62, "c": 6.98}, {"cl": 5.44, "c": 18.428}]}},
         "root_morphology": {"root_cylinder": {"radius": 0.0073, "half_distance_to_neighbour": {"value": 1.8073}, "length": 1, "growth": {"type": "none"}}, "root_hairs": {"include": True, "radius": 5e-4, "density": {"segments": SEG}}},
         "run": {"start_DAP": 0, "end_DAP": 7, "output_DAP": [1, 4, 7], "boundary_r1": "closed", "geometry": "planar", "slab_thickness_cm": 1.8, "numerics": {"radial_nodes": 200, "time_steps": 800}}}
    p = m.enst_to_flat(d); REF = (1.972174774578223, 0.23639396786008554, 1.7357808067181375)    # regenerated 27 Nov 2026 after the change to exact output days and the secant buffer slope (the earlier value 1.96784 differed by 0.2 % for this nonlinear buffer)
    r0_ = m.solve_nst3(dict(p), n_nodes=200, n_steps=800, out_days=[0., 1., 4., 7.]); r1_ = m.solve_nst3(dict(p, root_surface_per_plane_a=1.0), n_nodes=200, n_steps=800, out_days=[0., 1., 4., 7.])
    got = (float(r1_["cum_uptake"][-1]), float(r1_["cum_uptake_root"][-1]), float(r1_["cum_uptake_hair"][-1]))
    report("test 1: A_r/A_p = 1 (explicit or default) gives the same planar result as without the key (reference regenerated)", all(abs(a/b-1) < 1e-10 for a, b in zip(got, REF)) and abs(r0_["cum_uptake"][-1]/r1_["cum_uptake"][-1]-1) < 1e-14, f"total {got[0]:.9f}")
    sat = dict(p, Cli=100., buffer_pairs=[[100., 100.]], buffer_model="linear", v0=0., t_end=1., geometry="planar", planar_thickness=1.8)
    sat.pop("buffer_through_origin", None)
    out = []
    for a in (1., 3.1):
        rr = m.solve_nst3(dict(sat, root_surface_per_plane_a=a), n_nodes=300, n_steps=800, out_days=[0., 1.]); out.append(float(rr["cum_uptake"][-1])/(1.73e-5*a*86400.))
    report("test 2: soil not limiting (Cli = 100): uptake in 1 day approaches Imax * A_r/A_p * t for A_r/A_p = 1 and 3.1", all(0.95 < x < 1.001 for x in out), f"fractions of Imax*a*t: {out[0]:.4f}, {out[1]:.4f}")
    q = dict(p, hair_segments=[[x["to_cm"], x["hairs_per_cm"]] for x in SEG])
    ra = m.solve_nst3(dict(q, root_surface_per_plane_a=3.1), n_nodes=200, n_steps=800, out_days=[0., 1., 4., 7.])
    report("A_r/A_p = 3.1: hair/root surface ratio stays 1.605 and Imax_eff stays 6.64e-6; uptake rises (soil supply still limits it)", abs(ra["hair_ratio"]-1.6048) < 2e-3 and abs(ra["imax_effective"]-1.73e-5/(1+ra["hair_ratio"])) < 1e-15 and ra["cum_uptake"][-1] > 1.02*got[0],
           f"A_h/A_r {ra['hair_ratio']:.4f}, Imax_eff {ra['imax_effective']:.3e}, uptake {ra['cum_uptake'][-1]:.4f} vs {got[0]:.4f}")
    fr = dict(p, buffer_model="freundlich", buffer_through_origin=False, geometry="cylindrical", r0=0.0073, r1=1.8073, outer_r1="sealed")
    rf = m.solve_nst3(dict(fr), n_nodes=100, n_steps=200); bcl = float(m.buffer_power_at(fr, 0.62))
    report("result De uses the buffer power at Cli for a Freundlich buffer (not buf_b)", abs(rf["De"]/(rf["De_b"]/bcl)-1) < 1e-9, f"De {rf['De']:.4e}, b(Cli) {bcl:.3f}")
    s1 = m.enst_to_flat(dict(d, run=dict(d["run"], start_DAP=3, end_DAP=7, output_DAP=[4, 7]))); s2 = m.enst_to_flat(dict(d, run=dict(d["run"], start_DAP=2.5, end_DAP=7, output_DAP=[4, 7])))
    rs = m.solve_nst3(dict(s1), n_nodes=100, n_steps=200, out_days=[0., 1., 4.])
    report("start time with decimals: start 3 DAP -> outputs at DAP 4 and 7; start 2.5 -> 1.5 and 4.5 days after the start", s1["_sim_out_days"] == "1, 4" and abs(s1["t_end"]-4) < 1e-12 and s2["_sim_out_days"] == "1.5, 4.5" and abs(s2["t_end"]-4.5) < 1e-12 and abs(rs["profile_t"][-1]+3-7) < 1e-9, f"{s1['_sim_out_days']} / {s2['_sim_out_days']}")

def t_bookkeeping(m):
    """bookkeeping of the --run output (Prof. Kuchenbuch, 27 Nov): values saved at every output day and at the last step; mass balance line; planar needs a stated boundary; secant buffer slope"""
    import io, contextlib, os, tempfile, json
    if not hasattr(m, "mass_balance"): print("   [info] no mass_balance in this version"); return
    SEG = [{"to_cm": 0.025, "hairs_per_cm": 440.}, {"to_cm": 0.05, "hairs_per_cm": 268.4}, {"to_cm": 0.075, "hairs_per_cm": 140.8}, {"to_cm": 0.1, "hairs_per_cm": 70.4}, {"to_cm": 0.125, "hairs_per_cm": 17.6}]
    def spec(model, pairs, geometry, bc, a=1.0, start=0.0):
        run = {"start_DAP": start, "end_DAP": 7, "output_DAP": [d for d in (1., 4., 7.) if d > start], "numerics": {"radial_nodes": 400, "time_steps": 2000}}
        if bc: run["boundary_r1"] = bc
        if geometry == "planar": run.update(geometry="planar", slab_thickness_cm=1.8, surface_ratio_Ar_Ap=a)
        return {"enst_input_version": "1.0", "ion": "K", "treatment": "untreated", "uptake": {"max_influx": 1.73e-5, "michaelis_constant": 2.63e-2, "minimum_concentration": 1.1e-3},
                "soil_transport": {"water_content": 0.25, "impedance_factor": {"mode": "auto"}, "water_flux_at_root_surface": 4.4e-7, "bulk_density": 1.35, "initial_solution_concentration": 0.62,
                                   "buffer": {"model": model, "through_origin": True, "pairs": pairs}},
                "root_morphology": {"root_cylinder": {"radius": 0.0073, "half_distance_to_neighbour": {"value": 1.8073}, "length": 1, "growth": {"type": "none"}}, "root_hairs": {"include": True, "radius": 5e-4, "density": {"segments": SEG}}},
                "run": run}
    ONE = [{"cl": 0.62, "c": 6.98}]; THREE = [{"cl": 0.112, "c": 3.983}, {"cl": 0.62, "c": 6.98}, {"cl": 5.44, "c": 18.428}]
    p = m.enst_to_flat(spec("one_value", ONE, "planar", "closed")); r = m.solve_nst3(dict(p), n_nodes=300, n_steps=6400, out_days=[0., 1., 4., 7.]); t = np.asarray(r["t"])
    exact = all(np.min(np.abs(t-dd)) < 1e-12 for dd in (1., 4., 7.)) and abs(t[-1]-7.) < 1e-12 and np.allclose(r["profile_t"], [0., 1., 4., 7.], atol=1e-12)
    report("values are saved at every output day and at the last step (last row exactly at day 7.000; profile times exactly 0, 1, 4, 7)", exact, f"last t {t[-1]:.12f}, steps used {r['n_steps_used']} (nominal 6400)")
    worst = 0.
    for model, pairs in (("one_value", ONE), ("measured_points", THREE), ("freundlich", THREE)):
        for geo in ("planar", "cylindrical"):
            for bc in ("sealed", "closed"):
                q = m.enst_to_flat(spec(model, pairs, geo, bc, a=3.1 if geo == "planar" else 1.0)); rr = m.solve_nst3(dict(q), n_nodes=400, n_steps=2000, out_days=[0., 1., 4., 7.])
                e = abs(m.mass_balance(rr, q)["error_pct"]); worst = max(worst, e if model != "one_value" else 0.)
                if model == "one_value": assert e < 1e-6, (geo, bc, e)
    report("mass balance (soil loss against cumulative uptake): linear buffer exact (< 1e-6 %), nonlinear buffers (3-step, Freundlich) below 0.002 %; planar and cylindrical, sealed and closed", worst < 2e-3, f"worst nonlinear error {worst:.5f} %")
    qn = m.enst_to_flat(spec("measured_points", THREE, "planar", "closed", a=3.1)); ref = m.solve_nst3(dict(qn), n_nodes=400, n_steps=12800)["cum_uptake"][-1]
    dev = [abs(m.solve_nst3(dict(qn), n_nodes=400, n_steps=ns)["cum_uptake"][-1]/ref-1) for ns in (800, 2000)]
    ql = m.enst_to_flat(spec("one_value", ONE, "planar", "closed", a=3.1)); refl = m.solve_nst3(dict(ql), n_nodes=400, n_steps=12800)["cum_uptake"][-1]; devl = abs(m.solve_nst3(dict(ql), n_nodes=400, n_steps=400)["cum_uptake"][-1]/refl-1)
    report("time step: nonlinear buffer within 0.005 % at 800 and 2000 steps against 12800; constant buffer within 0.02 % at 400 steps", max(dev) < 5e-5 and devl < 2e-4, f"nonlinear {dev[0]*100:.4f}% / {dev[1]*100:.4f}%, linear 400 steps {devl*100:.4f}%")
    d_nb = spec("one_value", ONE, "planar", None)
    try: m.enst_to_flat(d_nb); r1 = False
    except ValueError: r1 = True
    tmp = tempfile.mkdtemp(); fl = os.path.join(tmp, "flat_planar.json"); json.dump(dict(Dl=1.98e-5, theta=0.25, f=0.225, v0=2.7e-7, Cli=0.62, buf_type="linear", buf_b=11.3, Imax=1.73e-5, Km=2.63e-2, Cmin=1.1e-3, r0=0.0073, r1=1.8073, t_end=7., L0=1., geometry="planar", planar_thickness=1.8), open(fl, "w"))
    try: m.run_enst_file(fl, tmp, quiet=True); r2 = False
    except ValueError: r2 = True
    report("a planar input file without the condition at r1 stops with a message (nested and flat format)", r1 and r2, "ValueError")
    fn = os.path.join(tmp, "c.json"); json.dump(spec("one_value", ONE, "cylindrical", "sealed"), open(fn, "w")); buf = io.StringIO()
    with contextlib.redirect_stdout(buf): m.run_enst_file(fn, tmp)
    out = buf.getvalue(); ok_line = ("mass balance: soil loss" in out) and ("error 0.0000 %" in out) and os.path.exists(os.path.join(tmp, "c_massbalance.txt"))
    report("the --run output has the mass balance line (soil loss, cumulative uptake, error in %)", ok_line, [l.strip() for l in out.splitlines() if "mass balance" in l][0][:110])

def t_release_1_0(m):
    """release 1.0: no Freundlich offset, no potato samples, version"""
    if not hasattr(m, "__version__"): print("   [info] no version in this version"); return
    base = v_case("V4")
    try: m.solve_nst3(dict(base, buf_C0=0.15), n_nodes=50, n_steps=100); refused = False
    except ValueError: refused = True
    c = float(m.buffer_total_at(base, 0.112)); ok_rel = abs(c-62.2*0.112**0.5) < 1e-9
    no_potato = not any("potato" in k.lower() for k in m.PRESETS)
    report("release 1.0: Freundlich c = alpha * cl^N without offset (a file with buf_C0 different from zero is refused); no potato preset; version 1.0",
           refused and ok_rel and no_potato and m.__version__ == "1.0", f"c(0.112) = {c:.4f}, presets {len(m.PRESETS)}, version {m.__version__}")
    p = v_case("V2"); r = m.solve_nst3(dict(p), n_nodes=80, n_steps=500, out_days=[0., 1., 4., 7.]); mb = m.mass_balance(r, p)
    report("protocol case V2 (Norbert's run, n = 80): mass balance exact", abs(mb["error_pct"]) < 1e-6, f"error {mb['error_pct']:.2e} %")

def t_stiff_info(m):
    """INFORMATION ONLY (known limitation): extremely stiff sink Km/Cli=1e-5 vs the exact perfect-sink solution"""
    b, Ci = BASE_T1["buf_b"], BASE_T1["Cli"]; kappa = BASE_T1["Dl"]*BASE_T1["theta"]*BASE_T1["f"]/b; T = 7*86400.
    for a, r1 in ((0.0072, 3.0), (0.72, 3.5)):
        p = dict(BASE_T1, v0=0., r0=a, r1=r1, Imax=1.0, Km=1e-6, Cmin=0., has_hairs=False, k_growth=0.)
        dM, r = soil_loss(m, p, 1000, 4001); ex = cj_exact(a, kappa, T, b, Ci); cu = r["cum_uptake"][-1]
        extra = f"  clip_mass={r['clip_mass']:.3g} (cu-dM={cu-dM:.3g})" if "clip_mass" in r else ""
        print(f"   [info] stiff sink r0={a}: dM/exact={dM/ex:.3f}  cu/dM={cu/dM:.2f}{extra}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("path")
    ap.add_argument("--quick", action="store_true"); ap.add_argument("--mass-only", action="store_true")
    ap.add_argument("--physics", action="store_true")
    a = ap.parse_args(); mod = load(a.path)
    print("FILE:", a.path)
    if not (a.mass_only or a.physics):
        for t in (t_presets, t_growth, t_stability, t_outdays, t_hair_life, t_density, t_bufcurve):
            t(mod)
        if not a.quick: t_sweep(mod)
    if not a.mass_only:
        for t in (t_analytic, t_mass_pure_diffusion, t_mass_hairs, t_mass_convective, t_mass_open_inflow, t_legacy_options, t_mass_curve, t_dt_independence, t_hair_grid, t_syring_paper, t_hair_modes, t_hair_table, t_buffer_pairs, t_enst_input, t_planar, t_hair_beta_imax, t_enst_v12, t_surface_ratio, t_bookkeeping, t_release_1_0, t_substep_and_clip, t_mass_freundlich, t_stiff_info): t(mod)
    else:
        t_mass_pure_diffusion(mod)
    t_mass(mod)   # informational table; the pass/fail v0>0 checks are t_mass_convective / t_legacy_options
    n_ok = sum(1 for _, ok in RESULTS if ok)
    print(f"\nSUMMARY: {n_ok}/{len(RESULTS)} checks passed")
    sys.exit(0 if n_ok == len(RESULTS) else 1)
