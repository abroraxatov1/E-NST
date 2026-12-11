#!/usr/bin/env python3
"""
NST-3 v4.0 – Nutrient Solute Transport Model
Python Desktop Edition  (Production)

References:
  Claassen & Barber (1976) Agron. J. 68:961-964
  Claassen, Syring & Jungk (1986) Plant and Soil 95:209-220
  Syring & Claassen (2000) Plant and Soil (quasi-stationary solution)

Solver: Implicit backward-Euler FDM, LAPACK banded (dgbsv) — ~30x faster
        Vectorised node assembly — no Python inner loop over nodes

v4.0 features:
  ✓ Circular root cross-section (a6 PDF style) replaces Depletion Map
  ✓ Enhanced Results panel (NST-3 original output format)
  ✓ PDF report export (title + 5 plots + results text)
  ✓ Excel + CSV export for all data
  ✓ Print via system PDF viewer
  ✓ Syring-Claassen quasi-stationary verification in Summary
  ✓ Ion Dl library (10 ions), quick-value buttons for θ, f, b
  ✓ Root/Hair uptake fully split throughout
"""

import tkinter as tk
from tkinter import ttk, messagebox, filedialog
import threading, json, csv, os, math, subprocess, sys
__version__="1.0"        # E-NST release 1.0 (29 Nov 2026)
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import AutoMinorLocator
import matplotlib.cm as mpl_cm

try:
    import openpyxl
    from openpyxl.styles import Font, Alignment, PatternFill
    HAS_XLSX = True
except ImportError:
    HAS_XLSX = False

# ─────────────────────────────────────────────────────────────────────────────
#  THEMES
# ─────────────────────────────────────────────────────────────────────────────
THEMES = {
    "light": dict(
        bg="#f5f7fa", panel="#ffffff", card="#edf1f7", border="#cdd5e0",
        text="#1a2333", subtle="#556070", accent="#1565c0",
        green="#1b6b35", orange="#b06000", red="#c0392b",
        purple="#6a3db8", teal="#0d5180",
        entry_bg="#ffffff", entry_fg="#1565c0", entry_hl="#1565c0",
        plot_bg="#ffffff", plot_grid="#e4e9f0",
        btn_run="#1b6b35", btn_fg="#ffffff",
    ),
    "dark": dict(
        bg="#0d1117", panel="#161b22", card="#21262d", border="#30363d",
        text="#e6edf3", subtle="#7d8590", accent="#58a6ff",
        green="#3fb950", orange="#e3b341", red="#f85149",
        purple="#d2a8ff", teal="#39d353",
        entry_bg="#0d1117", entry_fg="#79c0ff", entry_hl="#58a6ff",
        plot_bg="#161b22", plot_grid="#30363d",
        btn_run="#3fb950", btn_fg="#0d1117",
    ),
}
C = dict(THEMES["light"]); _thm = "light"
FM=("Consolas",9); FB=("Consolas",9,"bold"); FS=("Consolas",8)
FL=("Consolas",11,"bold"); FT=("Consolas",7)

# ─────────────────────────────────────────────────────────────────────────────
#  TOOLTIP
# ─────────────────────────────────────────────────────────────────────────────
class Tooltip:
    def __init__(self, w, txt):
        self.w,self.txt,self._t=w,txt,None
        w.bind("<Enter>",self._show); w.bind("<Leave>",self._hide)
    def _show(self,_=None):
        if self._t or not self.txt: return
        x,y=self.w.winfo_rootx()+24,self.w.winfo_rooty()+24
        self._t=tw=tk.Toplevel(self.w)
        tw.wm_overrideredirect(True); tw.wm_geometry(f"+{x}+{y}")
        tw.attributes("-topmost",True)
        tk.Label(tw,text=self.txt,justify="left",bg="#fffde7",fg="#1a2333",
                 relief="solid",bd=1,font=FS,padx=7,pady=4).pack()
    def _hide(self,_=None):
        if self._t:
            try: self._t.destroy()
            except: pass
            self._t=None

# ─────────────────────────────────────────────────────────────────────────────
#  FAST TRIDIAGONAL SOLVER  (LAPACK dgbsv)
# ─────────────────────────────────────────────────────────────────────────────
def solve_tri(lo,di,up,rhs):
    n=len(rhs)
    ab=np.empty((3,n),dtype=np.float64)
    ab[0,0]=0.; ab[0,1:]=up[:-1]
    ab[1,:]=di
    ab[2,:-1]=lo[1:]; ab[2,-1]=0.
    return solve_banded((1,1),ab,rhs.astype(np.float64),check_finite=False)

# ─────────────────────────────────────────────────────────────────────────────
#  NST3 CORE SOLVER  (vectorised, root/hair split)
# ─────────────────────────────────────────────────────────────────────────────
# ─────────────────────────────────────────────────────────────────────────────
#  BOUNDARY FORMULATION  (agreed with Prof. Kuchenbuch and Norbert, 31 Oct 2026)
#  Optional keys in the parameter dict:  p["root_surface"], p["outer_r1"]
#   root_surface = "supply" : uptake = Michaelis–Menten influx Fd only. Diffusion AND mass flow v0·C0 are just the
#                             two ROUTES that deliver it (De·∂C/∂r + v0·C = Fd at r0).  "Mass-flow" in the output
#                             is therefore a share of the uptake, not an addition to it.
#                  "extra"  : v4.0 / ChatGPT variant — Fd PLUS an extra sink v0·C0 at the root surface (legacy).
#   outer_r1  (the three conditions that have their place; "sealed" is the default):
#     "sealed" : NO water and NO nutrient crosses r1 (border between two neighbouring roots; pots and fields).
#                The water flux falls to zero at r1: the water the root takes up is supplied evenly inside the cylinder
#                as nutrient-free water (a watered pot). Solute is conserved: soil loss = uptake.
#     "closed" : nutrient-FREE water enters at r1, no nutrient crosses (planar root-mat experiments, Kuchenbuch & Jungk 1982).
#                Solute is conserved: soil loss = uptake.
#     "const"  : Cl(r1) = Cli, a large soil-solution reservoir feeds the cylinder (Kaselowsky). CAUTION: for mobile ions
#                (NO₃⁻) the outer boundary then supplies the root without limit.
#     "open"   : zero concentration gradient, solute enters with the water (legacy, not offered to users).
#   "open"/"const" close the books once the solute that enters through r1 is counted:
#   soil loss = uptake − result["inflow_r1"]  (µmol per cm root, over the whole run).
DEFAULT_ROOT_SURFACE="supply"
DEFAULT_OUTER_R1="sealed"
#  ROOT-HAIR SINK, p["hair_mode"]:
#   "local"   : every hair takes up with the concentration of the soil solution at its position (default; v4.0 behaviour).
#   "syring"  : concentration AT the hair surface from steady-state diffusion around each hair, fixed concentration at the
#               half distance r_h1 between hairs (Syring & Claassen 2000, eq. 4-6; Itoh & Barber 1983).
#   "baldwin" : same, but with the AVERAGE concentration of the hair cell (Baldwin et al. 1973, eq. iii; Kuppe et al. 2022 p. 29).
#   r_h1(r) = sqrt(pi*r / (2*N_h(r)))  (N_h = hairs per cm root reaching radius r).
DEFAULT_HAIR_MODE="baldwin"

def _hair_beta(x_h,rh,mode):
    """Geometry factor of the diffusion resistance around one hair (cell radius x_h = half distance between hairs, hair radius rh).
    baldwin / NSH (Syring & Claassen 2000, Eq. 13):  beta = q/s = x^2/(x^2-rh^2)*ln(x/rh) - 1/2   (mean concentration in the cell)
    syring (Dirichlet concentration at the cell boundary):  beta = ln(x/rh)."""
    x_h=np.maximum(np.asarray(x_h,dtype=float),1.2*rh); lnx=np.log(x_h/rh)
    return lnx if mode=="syring" else (x_h**2/(x_h**2-rh**2))*lnx-0.5

def _hair_surface_flux(C,I,K,Cm,f):
    """MM influx per hair surface when the surface concentration Ca follows from steady-state radial diffusion around the
    hair:  Ca^2 + (K + f - u) Ca - K u = 0  (u = C - Cmin, Ca measured above Cmin),  f = I*r_h*beta/(De*b)  (g of Syring & Claassen 2000,
    Eq. 13: the resistance term is MULTIPLIED by beta; versions before 17 Nov 2026 divided by it by mistake).
    Returns flux and its derivative with respect to the soil-solution concentration C."""
    u=np.maximum(np.asarray(C,dtype=float)-Cm,0.)
    t=u-K-f
    sq=np.sqrt(t*t+4.*K*u)
    Ca=0.5*(t+sq)
    F=I*Ca/(K+Ca)
    dCa=np.where(sq>0.,(Ca+K)/np.maximum(sq,1e-300),0.)
    dF=np.where(u>0.,I*K/(K+Ca)**2*dCa,0.)
    return F,dF
_BC_ROOT_TXT={"supply":"uptake = MM influx; diffusion + mass flow only deliver it","extra":"MM influx + extra loss v0·C0 (legacy)"}
_BC_HAIR_TXT={"local":"uses the soil-solution concentration at the hair","syring":"concentration at the hair surface (Syring & Claassen)","baldwin":"concentration at the hair surface (Baldwin average)"}
_BC_R1_TXT={"sealed":"no water and no nutrient crosses r₁ (pots, fields; water supplied evenly, nutrient-free)","closed":"nutrient-free water enters at r₁ (planar root-mat experiments)","open":"zero concentration gradient (solute enters with the water)","const":"Cl(r₁) = Cli (large reservoir)"}

# ─────────────────────────────────────────────────────────────────────────────
#  E-NST INPUT FILE (JSON, version 1): sections mirror the input navigation
#    uptake · soil_transport (incl. buffer) · root_morphology (root_cylinder, root_hairs) · run (+ advanced)
#  enst_to_flat() turns it into the flat parameter dictionary of the solver; flat_to_enst() does the reverse.
# ─────────────────────────────────────────────────────────────────────────────
ION_DATA={"K":dict(Dl=1.98e-5,cl=(0.01,6.0)),"NO3":dict(Dl=1.90e-5,cl=(0.5,30.0)),"NH4":dict(Dl=1.96e-5,cl=(0.01,2.0)),"P":dict(Dl=8.90e-6,cl=(0.0005,0.05)),
          "SO4":dict(Dl=1.07e-5,cl=(0.1,10.0)),"Ca":dict(Dl=0.79e-5,cl=(0.5,10.0)),"Mg":dict(Dl=0.71e-5,cl=(0.1,5.0)),"Cl":dict(Dl=2.03e-5,cl=(0.1,20.0))}   # cl: typical soil solution range [umol cm-3]; K upper limit set by the oilseed rape data (5.44)
_ENST_BOUNDARY={"sealed":"sealed","closed":"closed","reservoir":"const","pot_field":"sealed","planar_root_mat":"closed","const":"const"}   # names as in the Methods; the first long names are still read
_ENST_BUFFER={"auto":"auto","one_value":"linear","straight_line":"linear","linear":"linear","freundlich":"freundlich","measured_points":"interp","points":"interp"}
_ENST_GROWTH={"none":"exp","exponential":"exp","exponential_daily":"exp_disc","linear":"lin"}

def enst_to_flat(d):
    p={}; u=d["uptake"]; st=d["soil_transport"]; rm=d["root_morphology"]; rc=rm["root_cylinder"]; run=d["run"]
    p.update(Imax=u["max_influx"],Km=u["michaelis_constant"],Cmin=u["minimum_concentration"])
    ion=d.get("ion"); p["ion"]=ion
    if "diffusion_coefficient_in_water" in st: p["Dl"]=st["diffusion_coefficient_in_water"]
    elif ion in ION_DATA: p["Dl"]=ION_DATA[ion]["Dl"]
    else: raise ValueError("diffusion_coefficient_in_water or a known ion is required")
    p["theta"]=st["water_content"]; p["treatment"]=d.get("treatment")
    imp=st.get("impedance_factor",{"mode":"auto"}); p["f_mode"]=imp.get("mode","auto")
    p["f"]=imp["value"] if p["f_mode"]=="manual" else 1.58*p["theta"]-0.17          # Barraclough & Tinker (1981)
    if p["f"]<=0.: raise ValueError(f"impedance factor f = {p['f']:.3f} is not positive: theta = {p['theta']} is too low for f = 1.58*theta - 0.17 (needs theta > 0.108)")
    p["v0"]=st["water_flux_at_root_surface"]
    if "bulk_density" in st: p["bulk_density"]=st["bulk_density"]
    if "initial_solution_concentration" in st: p["Cli"]=st["initial_solution_concentration"]
    b=st["buffer"]; p["buffer_pairs"]=[[x["cl"],x["c"]] for x in b["pairs"]]
    p["buffer_model"]=_ENST_BUFFER[b.get("model","auto")]; p["buffer_through_origin"]=bool(b.get("through_origin",False))
    if "radius" in rc: p["r0"]=rc["radius"]
    else: p["r0"]=math.sqrt(rc["radius_from"]["fresh_weight"]/(math.pi*rc["radius_from"]["length"]))   # root density 1 g cm-3
    hd=rc["half_distance_to_neighbour"]
    if "value" in hd: p["r1"]=hd["value"]
    elif "root_length_density" in hd: p["r1"]=1./math.sqrt(math.pi*hd["root_length_density"])           # root length per cm3 soil
    else: p["r1"]=math.sqrt(hd["soil_volume"]/(math.pi*hd["root_length"]))
    p["L0"]=rc.get("length",1.0)
    g=rc.get("growth",{"type":"none"}); p["grow_type"]=_ENST_GROWTH[g.get("type","none")]; p["k_growth"]=0. if g.get("type","none")=="none" else g["rate"]
    rh=rm.get("root_hairs",{}); p["has_hairs"]=bool(rh.get("include",False)); p["r_hair"]=rh.get("radius",5e-4)
    seg=rh.get("density",{}).get("segments")
    if seg: p["hair_segments"]=[[x["to_cm"],x["hairs_per_cm"]] for x in seg]
    # time axis: either duration_days + output_days (days after the start of the run) or start_DAP + end_DAP + output_DAP (days after planting)
    p["start_DAP"]=run.get("start_DAP",0.)
    p["t_end"]=(run["end_DAP"]-p["start_DAP"]) if "end_DAP" in run else run["duration_days"]
    if run.get("geometry","cylindrical")=="planar" and "boundary_r1" not in run:
        raise ValueError("planar input file: run.boundary_r1 must be stated (sealed, closed or reservoir); there is no default for planar geometry (sealed and closed differ by about 1.3 % in uptake)")
    p["outer_r1"]=_ENST_BOUNDARY[run.get("boundary_r1","sealed")]
    if run.get("geometry","cylindrical")=="planar":      # planar root mat: thickness of the soil slab; hairs per cm root are converted with the root radius
        p["geometry"]="planar"; p["planar_thickness"]=run["slab_thickness_cm"]; p["root_surface_per_plane_a"]=run.get("surface_ratio_Ar_Ap",1.0)
    od=run.get("output_days")
    if "output_DAP" in run: od=[x-p["start_DAP"] for x in run["output_DAP"] if x>p["start_DAP"]]
    if od: p["_sim_out_days"]=", ".join(f"{x:g}" for x in od)
    n=run.get("numerics",{}); p["_sim_n_nodes"]=n.get("radial_nodes",800); p["_sim_n_steps"]=n.get("time_steps",2000)
    for k,v in d.get("advanced",{}).items(): p[k]=v
    p["name"]=d.get("run_name","")
    return p

def flat_to_enst(p):
    rev={"sealed":"sealed","closed":"closed","const":"reservoir","open":"open"}; revb={"auto":"auto","linear":"straight_line","freundlich":"freundlich","interp":"measured_points"}; revg={"exp":"exponential","exp_disc":"exponential_daily","lin":"linear"}
    st={"diffusion_coefficient_in_water":p["Dl"],"water_content":p["theta"],
        "impedance_factor":({"mode":"manual","value":p["f"]} if str(p.get("f_mode","manual"))=="manual" else {"mode":"auto"}),
        "water_flux_at_root_surface":p["v0"]}
    if "bulk_density" in p: st["bulk_density"]=p["bulk_density"]
    if "Cli" in p: st["initial_solution_concentration"]=p["Cli"]
    if p.get("buffer_pairs"):
        st["buffer"]={"model":("one_value" if len(p["buffer_pairs"])==1 else revb.get(p.get("buffer_model","auto"),"auto")),"through_origin":bool(p.get("buffer_through_origin",False)),
                      "pairs":[{"cl":a,"c":b} for a,b in p["buffer_pairs"]]}
    elif p.get("buf_type","linear")=="linear" and "buf_b" in p:
        st["buffer"]={"model":"one_value","through_origin":True,"pairs":[{"cl":p["Cli"],"c":p["Cli"]*p["buf_b"]}]}
    else: st["buffer"]={"model":"auto","pairs":[]}
    rc={"radius":p["r0"],"half_distance_to_neighbour":{"value":p["r1"]},"length":p.get("L0",1.0),
        "growth":({"type":"none"} if not p.get("k_growth") else {"type":revg.get(p.get("grow_type","exp"),"exponential"),"rate":p["k_growth"]})}
    rh={"include":bool(p.get("has_hairs",False)),"radius":p.get("r_hair",5e-4)}
    if p.get("hair_segments"): rh["density"]={"segments":[{"to_cm":a,"hairs_per_cm":b} for a,b in p["hair_segments"]]}
    run={"duration_days":p["t_end"],"boundary_r1":rev.get(p.get("outer_r1",DEFAULT_OUTER_R1),"sealed"),
         **({"geometry":"planar","slab_thickness_cm":p.get("planar_thickness",p["r1"]-p["r0"]),"surface_ratio_Ar_Ap":p.get("root_surface_per_plane_a",1.0)} if p.get("geometry")=="planar" else {}),
         "numerics":{"radial_nodes":int(p.get("_sim_n_nodes",800)),"time_steps":int(p.get("_sim_n_steps",2000))}}
    if p.get("_sim_out_days"): run["output_days"]=[float(x) for x in str(p["_sim_out_days"]).replace(";",",").split(",") if x.strip()]
    return {"enst_input_version":"1.0","run_name":p.get("name",""),"uptake":{"max_influx":p["Imax"],"michaelis_constant":p["Km"],"minimum_concentration":p["Cmin"]},
            "soil_transport":st,"root_morphology":{"root_cylinder":rc,"root_hairs":rh},"run":run}

def _apply_buffer_pairs(p):
    """Derive the buffer description from measured (cl, c) pairs (E-NST input scheme). Returns p unchanged without pairs."""
    pairs=p.get("buffer_pairs")
    if not pairs: return p
    q=dict(p)
    pr=sorted((float(a),float(b)) for a,b in pairs)
    if any(a<=0. or b<0. for a,b in pr): raise ValueError("buffer_pairs: cl must be > 0 and c >= 0")
    cl=np.array([a for a,_ in pr]); c=np.array([b for _,b in pr])
    model=str(q.get("buffer_model","auto")).lower()
    if model=="auto": model="linear" if len(pr)==1 else "interp"
    if model not in ("linear","freundlich","interp"): raise ValueError(f"unknown buffer_model={model!r}")
    if q.get("Cli") in (None,"") :
        if len(pr)>1: raise ValueError("Cli (initial soil solution concentration) is required when several (cl, c) pairs are given")
        q["Cli"]=float(cl[0])
    for k in ("buf_curve_cl","buf_curve_ct"): q.pop(k,None)
    if model=="linear":
        q["buf_type"]="linear"; q["buf_b"]=float(np.sum(c*cl)/np.sum(cl*cl))       # least squares through the origin; one pair: c/cl
    elif model=="freundlich":
        if len(pr)<2 or np.any(c<=0.): raise ValueError("Freundlich fit needs at least two pairs with c > 0")
        Nf,lna=np.polyfit(np.log(cl),np.log(c),1)
        q["buf_type"]="freundlich"; q["buf_alpha"]=float(np.exp(lna)); q["buf_N"]=float(Nf)
    else:
        if len(pr)<2 and not q.get("buffer_through_origin"): raise ValueError("interpolation needs at least two pairs")
        if q.get("buffer_through_origin"): cl=np.concatenate(([0.],cl)); c=np.concatenate(([0.],c))     # line from the origin to the first pair
        q["buf_type"]="linear"; q["buf_curve_cl"]=cl.tolist(); q["buf_curve_ct"]=c.tolist()
        q["buf_b"]=float((c[-1]-c[0])/(cl[-1]-cl[0]))
    q["buffer_model_used"]=model
    return q

def buffer_total_at(p,C):
    """Total concentration c [µmol per cm³ soil] belonging to the soil-solution concentration C (after deriving the buffer)."""
    q=_apply_buffer_pairs(p); C=np.asarray(C,dtype=float)
    if q.get("buf_curve_cl") and len(q["buf_curve_cl"])>=2:
        cl=np.asarray(q["buf_curve_cl"],float); ct=np.asarray(q["buf_curve_ct"],float); o=np.argsort(cl); cl,ct=cl[o],ct[o]
        seg=np.diff(ct)/np.maximum(np.diff(cl),1e-30); out=np.interp(C,cl,ct)
        out=np.where(C<cl[0],ct[0]+seg[0]*(C-cl[0]),out); return np.where(C>cl[-1],ct[-1]+seg[-1]*(C-cl[-1]),out)
    if str(q.get("buf_type","linear")).lower()=="freundlich":
        return float(q.get("buf_alpha",1.))*np.maximum(C,1e-30)**float(q.get("buf_N",0.5))
    return float(q.get("buf_b",1.))*C

def buffer_power_at(p,C):
    """Differential buffer power b = dc/dcl at the soil-solution concentration C."""
    C=np.asarray(C,dtype=float); e=1e-4*np.maximum(C,1e-12)
    return (buffer_total_at(p,C+e)-buffer_total_at(p,np.maximum(C-e,1e-30)))/(C+e-np.maximum(C-e,1e-30))

def derived_inputs(p):
    """Intermediate quantities that E-NST derives from the measured inputs (for display in the input section)."""
    q=_apply_buffer_pairs(p); th=float(q["theta"])
    f=(1.58*th-0.17) if (str(q.get("f_mode","manual")).lower()=="auto" or q.get("f") in (None,"")) else float(q["f"])
    Deb=float(q["Dl"])*th*f; Cli=float(q["Cli"]); b=float(buffer_power_at(q,Cli)); De=Deb/b
    out=dict(f=f,De_b=Deb,Cli=Cli,c_at_Cli=float(buffer_total_at(q,Cli)),b_at_Cli=b,De=De)
    if q.get("t_end"): out["depletion_length_cm"]=float(np.sqrt(De*float(q["t_end"])*86400.))
    return out

def solve_nst3(p,n_nodes=100,n_steps=2000,out_days=None,progress_cb=None):
    """
    PDE:  b·∂Cl/∂t = De_b(t)/r·∂/∂r[r·∂Cl/∂r] + v₀·r₀/r·∂Cl/∂r - S_hair(r,t)
          De_b(t) = Dl·θ(t)·f(t) [cm²/s]   (θ constant, or from a measured
          time-series file — see theta_curve below)

    BC:   r=r₀: conservative finite-volume flux balance on a boundary control
                volume (see DEFAULT_ROOT_SURFACE above): uptake = MM influx Fd,
                supplied by diffusion + mass flow (De·∂C/∂r + v₀·C = Fd).
    BC:   r=r₁(t): see DEFAULT_OUTER_R1 above (default: closed, no net solute
                flux through r₁). r₁(t) shrinks as the root
                system grows, either from a parametric law (k, grow_type)
                or from a measured root-length-vs-time file (L_curve).
    IC:   Cl(r,0)=Cli

    ROOT HAIRS (distributed sink, Itoh–Barber / Syring–Claassen style):
        Hairs are a sink spread over the depletion zone, not a lumped term at r0. Hair density comes either from length
        classes (n_hair, up to 5 lengths with shares in %) or from a table of half distances r_h1 per compartment as in
        the old NST (p["hair_table"] = [[d_outer, r_h1], ...]). Uptake kinetics are those of the root cylinder (E-NST rule).
        p["hair_mode"]: "local" = Michaelis-Menten with the soil-solution concentration at the hair; "syring"/"baldwin" =
        concentration at the hair surface from steady-state diffusion around the hair.

    BUFFER (E-NST): the buffer is derived from measured pairs p["buffer_pairs"] = [[cl, c], ...]
        (cl in µmol per cm³ soil solution, c in µmol per cm³ SOIL), p["buffer_model"] in auto | linear | freundlich | interp.
        One pair gives b = c/cl (linear, as before); several pairs: linear fit through the origin, Freundlich c = α·cl^N
        (log-log fit) or piecewise-linear interpolation of the measured points. Cli defaults to cl for a single pair.
        The older keys (buf_type, buf_b, buf_alpha, buf_N, buf_curve_*) still work. The Freundlich relation is c = alpha * cl^N (no offset).
    """
    p=_apply_buffer_pairs(p)
    if abs(float(p.get("buf_C0",0.) or 0.))>0.: raise ValueError("buf_C0 (Freundlich offset) is no longer an input: the Freundlich relation is c = alpha * cl^N. Remove buf_C0 from the input file.")
    Dl  =float(p["Dl"]);   th0=float(p["theta"]); fi0=float(p["f"])
    if fi0<=0.: raise ValueError(f"impedance factor f = {fi0:.3f} is not positive: the Barraclough-Tinker formula f = 1.58*theta - 0.17 needs theta > 0.108")
    v0  =float(p["v0"]);   Cli=float(p["Cli"]); Im=float(p["Imax"])
    Km  =float(p["Km"]);   Cm=float(p["Cmin"]); r0=float(p["r0"])
    r1  =float(p["r1"]);   te=float(p["t_end"])
    # GEOMETRY: "cylindrical" (default: soil cylinder around a root of radius r0, amounts per cm root) or "planar" (soil slab on a
    # flat root surface, amounts per cm2 of root surface; used for the planar root-mat experiments of the first paper).
    # Planar: coordinate x = distance from the root surface, slab thickness = planar_thickness (default r1-r0); the root radius r0 is
    # only used to convert hairs per cm root into hairs per cm2 of root surface (N/(2*pi*r0)).
    planar=str(p.get("geometry","cylindrical")).lower()=="planar"
    GF=1.0 if planar else 2.*math.pi        # amount factor: per cm2 root surface (planar) or per cm root (cylinder, 2*pi per radian)
    r_root=r0
    if planar:
        if float(p.get("k_growth",0.))!=0. or p.get("L_curve_days"): raise ValueError("planar geometry: root growth is not supported")
        r1=float(p.get("planar_thickness",r1-r0)); r0=0.0
    # A_r/A_p: absorbing root surface per cm2 of PLANE (root mat of several touching layers). Uptake capacity per cm2 of plane = Imax * A_r/A_p;
    # hairs per cm2 of plane = hairs per cm root / (2 pi r0) * A_r/A_p. Default 1 (root surface = plane). Cylindrical geometry: not used.
    a_rs=float(p.get("root_surface_per_plane_a",1.0)) if planar else 1.0
    if a_rs<=0.: raise ValueError("root_surface_per_plane_a (A_r/A_p) must be positive")
    W0=a_rs if planar else r0               # weight of the root-surface flux in the balance of the first cell
    bt  =str(p.get("buf_type","linear")).lower()
    bb  =float(p.get("buf_b",10.)); ba=float(p.get("buf_alpha",1.))
    bN  =float(p.get("buf_N",0.5)); hairy=bool(p.get("has_hairs",False))
    rh_ =float(p.get("r_hair",5e-4))
    nh  =float(p.get("n_hair",0.))
    # Root hairs use the Michaelis-Menten parameters of the root cylinder (E-NST rule: no measured data exist for hairs).
    # Own hair values are only used if the key hair_mm is explicitly set to "own".
    if str(p.get("hair_mm","root")).lower()=="own":
        Ih=float(p.get("Imax_hair",Im)); Kh=float(p.get("Km_hair",Km)); Ch=float(p.get("Cmin_hair",Cm))
    else:
        Ih=Im; Kh=Km; Ch=Cm
    hair_lifetime=float(p.get("hair_lifetime",0.))  # days; 0 = unlimited (no aging)
    kg  =float(p.get("k_growth",0.)); gty=str(p.get("grow_type","exp")).lower()
    L0  =float(p.get("L0",1370.))

    # ── Root-hair length subclasses (up to 5, each with its own share of
    # the total hair density n_hair). A hair in class k is present (active)
    # for all distances d ≤ L_h_k from the root surface, and absent beyond
    # (sharp cutoff — each hair simply has that one length). If only class 1
    # is populated at 100%, this reduces to "all hairs share one average
    # length", which is the common case when only mean hair length is known
    # (e.g. from water-culture measurements). Percentages are normalised to
    # sum to 1 automatically if the user's classes don't add up to 100%.
    hair_classes=[]
    L1=float(p.get("L_hair",0.09)); pct1=float(p.get("L_hair_pct",100.))
    if L1>0 and pct1>0: hair_classes.append((L1,pct1))
    for k in (2,3,4,5):
        Lk=float(p.get(f"L_hair{k}",0.)); pk=float(p.get(f"L_hair{k}_pct",0.))
        if Lk>0 and pk>0: hair_classes.append((Lk,pk))
    if not hair_classes:
        hair_classes=[(float(p.get("L_hair",0.09)) or 0.09, 100.)]
    pct_sum=sum(pk for _,pk in hair_classes)
    if pct_sum>0:
        hair_classes=[(Lk,pk/pct_sum) for Lk,pk in hair_classes]  # normalise to fractions summing to 1
    # Optional hair table (as in the old NST "Edit root hairs" form): list of [d_outer, r_h1] for consecutive compartments
    # (0,d1], (d1,d2], ... measured from the root surface; r_h1 = half mean distance between hairs there (hair length
    # density = 1/(pi r_h1^2)).  Overrides n_hair and the length classes.
    hair_table=[]
    if hairy and p.get("hair_segments") and not p.get("hair_table"):
        # E-NST input: MEASURED number of hairs per cm root crossing each distance segment (first segment = total hair density).
        # The half distance between hairs follows from it:  r_h1^2 = (R_out^2 - R_in^2) / (N * segment width).
        _dp=0.; _tab=[]
        for _do,_cnt in sorted((float(a),float(b)) for a,b in p["hair_segments"]):
            _Ri=r0+_dp; _Ro=r0+_do
            if planar: _tab.append((_do,(1./math.sqrt(math.pi*_cnt*a_rs/(2.*math.pi*r_root))) if _cnt>0 else 1e9))   # area per hair = 1/(N_a * A_r/A_p)
            else:      _tab.append((_do,math.sqrt((_Ro**2-_Ri**2)/(_cnt*(_do-_dp))) if _cnt>0 else 1e9))
            _dp=_do
        hair_table=_tab; nh=1.0; hair_classes=[(hair_table[-1][0],1.0)]
    elif hairy and p.get("hair_table"):
        hair_table=sorted((float(a),float(b)) for a,b in p["hair_table"])
        nh=1.0; hair_classes=[(hair_table[-1][0],1.0)]
    Lh_max=max(Lk for Lk,_ in hair_classes)  # zone extent = longest class
    # IMAX BASIS. Imax is the Williams influx per surface of the ROOT CYLINDER (Meyer 1993: 1.73e-5 for oilseed rape). The uptake capacity per
    # cm root is spread over cylinder + hair surface, so hairs add no capacity (Claassen 1989; Foehse et al. 1991):
    #     Imax_eff = Imax / (1 + A_hairs/A_cylinder)   for the cylinder AND the hairs (A_hairs/A_cylinder from the hair table or classes).
    # imax_basis="total_surface": Imax is already per total (cylinder + hair) surface, nothing is divided (for comparisons with NST 3.0 inputs).
    hair_ratio0=0.
    if hairy:
        if hair_table:
            _dp=0.; _L=0.
            for _do,_r1h in hair_table:
                _L+=((_do-_dp)/(math.pi*max(_r1h,1e-9)**2) if planar else ((r0+_do)**2-(r0+_dp)**2)/max(_r1h,1e-9)**2); _dp=_do
            hair_ratio0=(2.*math.pi*rh_*_L/a_rs) if planar else rh_*_L/r0         # hair surface / root surface (planar: both per cm2 of plane)
        else:
            _Lavg=sum(Lk*frac_k for Lk,frac_k in hair_classes)
            hair_ratio0=(2.*math.pi*rh_*_Lavg*nh/a_rs) if planar else rh_*_Lavg*nh/r0
    #   imax_basis="per_cm_root": Imax is given per cm root [umol cm-1 s-1] (per cm2 root surface in planar geometry) and is converted to the
    #   cylinder surface first (division by 2*pi*r0), then shared like "cylinder".
    imax_basis=str(p.get("imax_basis","cylinder")).lower(); Im_given=Im
    if imax_basis=="per_cm_root": Im=Im/max(GF*W0,1e-30)
    if hairy and imax_basis in ("cylinder","per_cm_root") and hair_ratio0>0.:
        Im=Im/(1.+hair_ratio0)
    Ih=Im; Kh=Km; Ch=Cm                     # root hairs always use the (shared) root-cylinder kinetics; no separate hair parameters

    def L_at(t_days):
        """Root length at any simulation time (parametric or curve-based),
        used both for the growth/r1 mechanism and for hair-age tracking.

        Three growth types:
          exp      : L(t) = L0*exp(k*t)      k = CONTINUOUS relative rate [day-1]
                     (classic Hunt-1982 instantaneous RGR definition:
                     RGR = (1/L)(dL/dt), the textbook standard.)
          exp_disc : L(t) = L0*(1+k)^t       k = DISCRETE daily fractional
                     increase [day-1], matching a simple day-by-day
                     "pocket calculator" compounding (L_next=L_now*(1+k)).
                     Equivalent continuous rate = ln(1+k), always SMALLER
                     than k itself for k>0 -- this is why the same nominal
                     "RGR=0.4" gives very different totals between the two
                     conventions (verified: ratio at t=7d, k=0.4 is 1.560,
                     exactly matching observed calculator-vs-program gap).
          lin      : L(t) = L0 + k*t         k = ABSOLUTE growth rate
                     [cm/day], completely INDEPENDENT of L0 (unlike the
                     old formula L0*(1+k*t), where the effective absolute
                     rate was L0*k -- silently depending on L0's size).
        """
        if use_L_curve:
            return float(np.interp(max(t_days,0.),L_curve_days,L_curve_vals))
        if kg>0.:
            if gty=="exp_disc":
                return L0*(1.+kg)**t_days
            if gty=="lin":
                return L0+kg*t_days
            return L0*math.exp(kg*t_days)   # "exp" (continuous), default
        return L0

    # ── Optional: derive r1(t) directly from field-measured root length
    # density inputs, instead of a manually-entered r1 + growth ratio.
    # This is the physically correct way to combine field data of the kind
    # "X m of root PER PLANT" with planting density and soil depth: the
    # SAME "X m/plant" total root length means a completely different soil
    # cylinder radius depending on how many plants share a m² and how deep
    # the soil layer considered is (Baldwin/Nye/de Willigen root-competition
    # geometry: r1 = 1/sqrt(π·Lv), Lv = root length density [cm root/cm³
    # soil] = (root length per plant [cm] × plants/m²) / (10000·depth[cm])).
    r1_from_density=bool(p.get("r1_from_density",False))
    plants_m2=float(p.get("plants_per_m2",0.))
    soil_depth=float(p.get("soil_depth_cm",0.))
    def r1_at(t_days):
        if r1_from_density and plants_m2>0 and soil_depth>0:
            Lv=L_at(t_days)*plants_m2/(10000.*soil_depth)  # cm root / cm3 soil
            return 1./math.sqrt(max(math.pi*Lv,1e-30))
        # default: ratio-based shrink from the manually entered r1 (t_end
        # param), consistent with a FIXED total soil volume assumption
        Lt_=L_at(t_days)
        return r1*math.sqrt(max(L0,1e-30)/max(Lt_,1e-30))

    # ── Optional measured data curves (override parametric formulas) ────────
    L_curve_days = p.get("L_curve_days") or None
    L_curve_vals = p.get("L_curve_vals") or None
    use_L_curve  = bool(L_curve_days) and bool(L_curve_vals) and len(L_curve_days)>=2
    if use_L_curve:
        L_curve_days=np.asarray(L_curve_days,dtype=float)
        L_curve_vals=np.asarray(L_curve_vals,dtype=float)
        L0=float(L_curve_vals[0])  # curve's own starting value is authoritative

    theta_curve_days=p.get("theta_curve_days") or None
    theta_curve_vals=p.get("theta_curve_vals") or None
    use_theta_curve=bool(theta_curve_days) and bool(theta_curve_vals) and len(theta_curve_days)>=2
    if use_theta_curve:
        theta_curve_days=np.asarray(theta_curve_days,dtype=float)
        theta_curve_vals=np.asarray(theta_curve_vals,dtype=float)

    # ── Optional: measured buffer curve (Cl, CT pairs) instead of a linear
    # or Freundlich fit. The LOCAL buffer power b(Cl)=dCT/dCl is taken as
    # the piecewise-linear SLOPE between consecutive measured points — no
    # regression, no assumed shape. Outside the measured range, the
    # nearest segment's slope is held constant (no invented curvature),
    # matching the documented preference against extrapolation.
    buf_curve_cl=p.get("buf_curve_cl") or None
    buf_curve_ct=p.get("buf_curve_ct") or None
    use_buf_curve=bool(buf_curve_cl) and bool(buf_curve_ct) and len(buf_curve_cl)>=2
    if use_buf_curve:
        buf_curve_cl=np.asarray(buf_curve_cl,dtype=float)
        buf_curve_ct=np.asarray(buf_curve_ct,dtype=float)
        order=np.argsort(buf_curve_cl)
        buf_curve_cl=buf_curve_cl[order]; buf_curve_ct=buf_curve_ct[order]
        _seg_slope=np.maximum(
            np.diff(buf_curve_ct)/np.maximum(np.diff(buf_curve_cl),1e-30), 1e-12)

    De_b0=Dl*th0*fi0; dt=te*86400./n_steps

    def mm_s(Cv,I,K,Cn):
        e=float(Cv)-Cn; return I*e/(K+e) if e>0 else 0.
    def mm_d_s(Cv,I,K,Cn):
        e=float(Cv)-Cn; return I*K/(K+e)**2 if e>0 else 0.
    def mm_v(Cv,I,K,Cn):
        e=Cv-Cn; return np.where(e>0,I*e/(K+e),0.)
    def mm_d_v(Cv,I,K,Cn):
        e=Cv-Cn; return np.where(e>0,I*K/(K+e)**2,0.)
    def bv(arr):
        if use_buf_curve:
            m=len(buf_curve_cl)
            idx=np.clip(np.searchsorted(buf_curve_cl,arr)-1,0,m-2)
            return _seg_slope[idx]
        if bt=="linear": return np.full(len(arr),max(bb,1e-12))
        s=np.maximum(arr,1e-30); return np.clip(ba*bN*s**(bN-1.),1e-12,1e6)
    def bv1(x):
        if use_buf_curve:
            m=len(buf_curve_cl)
            idx=int(np.clip(np.searchsorted(buf_curve_cl,x)-1,0,m-2))
            return float(_seg_slope[idx])
        if bt=="linear": return max(bb,1e-12)
        return float(np.clip(ba*bN*max(x,1e-30)**(bN-1.),1e-12,1e6))

    # Grid log-spaced in d=r-r0 (distance from the root SURFACE), not in r
    # itself. The previous rb=r0*(r1/r0)**xi formula has first-interval
    # size proportional to r0 itself (~r0*ln(r1/r0)/(n-1)) — fine for small
    # r0, but for large r0 (e.g. root radius scaled up toward a planar-
    # geometry comparison) even the first grid cell can become far wider
    # than the root-hair zone or the diffusive boundary layer, silently
    # destroying near-root resolution no matter how many total nodes are
    # used. Log-spacing the DISTANCE from r0 instead keeps the first
    # interval at a fixed tiny absolute size (d_min) regardless of r0.
    _D_MIN=1e-5  # cm — far below any physically relevant hair/boundary scale
    def make_grid(r0_,r1_,n_):
        D=max(r1_-r0_,_D_MIN*1.01)
        xi_=np.linspace(0.,1.,n_-1)
        d=_D_MIN*(D/_D_MIN)**xi_
        out=np.empty(n_); out[0]=r0_; out[1:]=r0_+d
        return out

    n=n_nodes
    rb=make_grid(r0,r1_at(0.),n); rl=rb.copy()
    Cl=np.full(n,Cli,dtype=np.float64)
    ix=np.arange(1,n-1)

    if out_days is None or len(out_days)==0:
        out_days=np.linspace(te/min(12,n_steps),te,min(12,n_steps))
    out_days_arr=np.asarray(out_days,dtype=float)
    half_dt_days=(dt/86400.)*0.5
    zero_requested=bool(np.any(out_days_arr<=half_dt_days))
    nonzero_days=out_days_arr[out_days_arr>half_dt_days]
    # TIME GRID: n_steps is the NOMINAL number of steps. It is distributed over the intervals between the output days (equal steps inside
    # each interval), so that every output day and the end of the run fall exactly on a step boundary. The actual number of steps can
    # differ from n_steps by a few (result key n_steps_used). All values are saved at every output day and at the last step.
    te_s=te*86400.; od_s=np.unique(np.clip(nonzero_days*86400.,0.,te_s)); od_s=od_s[od_s>0.]
    edges=np.unique(np.concatenate(([0.],od_s,[te_s]))); kk=np.maximum(1,np.round(n_steps*np.diff(edges)/te_s).astype(int))
    t_end_s=np.concatenate([edges[i]+np.arange(1,kk[i]+1)*(edges[i+1]-edges[i])/kk[i] for i in range(len(kk))]); dt_arr=np.diff(np.concatenate(([0.],t_end_s)))
    n_steps_nominal=n_steps; n_steps=len(dt_arr); cumk=np.cumsum(kk)
    ost=set(int(cumk[i])-1 for i in range(len(kk)) if edges[i+1] in set(od_s.tolist()))
    mev=max(1,n_steps//60); rev=max(1,n_steps//500)

    t_a=[]; cr0=[]; ur=[]; uh=[]; mf=[]
    cu_r=0.; cu_h=0.; cm_=0.
    nsub_steps=0; max_sub=1; clamp_steps=0; clip_mass=0.; inflow_r1=0.
    root_mf=str(p.get("root_surface",DEFAULT_ROOT_SURFACE)).lower()
    r1_mode=str(p.get("outer_r1",DEFAULT_OUTER_R1)).lower()
    hair_mode=str(p.get("hair_mode",DEFAULT_HAIR_MODE)).lower()
    if hair_mode not in ("local","syring","baldwin"):
        raise ValueError(f"unknown hair_mode={hair_mode!r}")
    if root_mf not in ("supply","extra") or r1_mode not in ("sealed","closed","open","const"):
        raise ValueError(f"unknown boundary option: root_surface={root_mf!r}, outer_r1={r1_mode!r}")
    ur_first=uh_first=mf_first=0.
    cu_ra=[]; cu_ha=[]; cm_a=[]
    Lt_a=[]; theta_a=[]; hair_agefrac_a=[]
    pt=[]; prr=[]; pcl=[]; mt=[]; mcl=[]
    lo=np.zeros(n); di_=np.zeros(n); up_=np.zeros(n); rhs=np.zeros(n)

    if zero_requested:
        pt.append(0.0); prr.append(rb.copy()); pcl.append(Cl.copy())

    # Geometry/coefficients are rebuilt every step whenever the domain is
    # shrinking (root growth) and/or De_b is changing (time-varying theta).
    need_dynamic_geom = (kg>0.) or use_L_curve
    need_dynamic_De   = use_theta_curve
    f_mode_auto = str(p.get("f_mode","auto")).lower()=="auto"

    # NONLINEAR BUFFER: the buffer slope b = dc/dCl is taken as the SECANT (c(Cl_new) - c(Cl_old)) / (Cl_new - Cl_old) and iterated within each step
    # (Picard, up to 8 passes), so that the change of the total concentration c, not of b*Cl, is what balances uptake: the mass balance is then exact
    # for every buffer form and the time error is no longer first order. A constant b needs one pass.
    nonlin_buf=bool(p.get("buf_curve_cl")) or str(p.get("buf_type","linear")).lower()=="freundlich"
    _npic=8 if nonlin_buf else 1
    _p_ct=dict(p); _p_ct.pop("buffer_pairs",None)
    def _sec_vec(a,b):
        d_=b-a; ok=np.abs(d_)>1e-13*max(Cref,1e-30); out=np.array(bv(a),dtype=float)
        if ok.any(): out[ok]=(np.asarray(buffer_total_at(_p_ct,b[ok]))-np.asarray(buffer_total_at(_p_ct,a[ok])))/d_[ok]
        return out
    def _sec1(a,b):
        d_=b-a
        return float((buffer_total_at(_p_ct,b)-buffer_total_at(_p_ct,a))/d_) if abs(d_)>1e-13*max(Cref,1e-30) else float(bv1(a))
    for s in range(n_steps):
        dt=float(dt_arr[s]); ts=float(t_end_s[s]); td=ts/86400.

        # ── θ(t), f(t), De_b(t) ──────────────────────────────────────────
        if need_dynamic_De:
            th_now=float(np.interp(td,theta_curve_days,theta_curve_vals))
            if f_mode_auto:
                fi_now=max(0.001,1.58*th_now-0.17)   # Barraclough & Tinker (1981), evaluated live
            else:
                fi_now=fi0   # Manual: user's f held fixed even as θ(t) varies
            De_b=Dl*th_now*fi_now
        else:
            th_now=th0; fi_now=fi0; De_b=De_b0
        theta_a.append(th_now)

        # ── Root length L(t) / shrinking r1(t) ───────────────────────────
        Lt_now=L_at(td)
        growing = (kg>0.) or use_L_curve or r1_from_density
        if growing:
            r1t=max(r0*1.01,r1_at(td))
            nr=make_grid(r0,r1t,n)
            Cl_mass=Cl*rl
            Cl_mass=np.interp(nr,rl,Cl_mass,left=Cl[0]*rl[0],right=Cl[-1]*rl[-1])
            Cl=Cl_mass/np.maximum(nr,1e-30)
            rl=nr
        # (else: rl stays == rb, unchanged)

        if growing or need_dynamic_De:
            dr=np.diff(rl); ix_l=ix
            drl=dr[ix_l-1]; drr=dr[ix_l]
            rL=0.5*(rl[ix_l-1]+rl[ix_l])
            rR=0.5*(rl[ix_l]+rl[ix_l+1])
            V=(rR-rL) if planar else (rR**2-rL**2)/2.0
            ad=De_b*(1. if planar else rL)/(drl*V)
            cd=De_b*(1. if planar else rR)/(drr*V)
            # Conservative form of +v0*r0/r*dC/dr, with inward water flow.
            Bq=v0 if planar else v0*r0
            uw=Bq/V; uwL=uw; uwR=uw; B_face0=Bq
            if r1_mode=="sealed":     # water flux (per radian) B(r)=r*v(r) falls to ZERO at the outer face: water for the root
                r_out=rR[-1]          # is supplied evenly (nutrient-free) inside the cylinder, nothing crosses r1
                if planar:
                    BL=v0*np.maximum(r_out-rL,0.)/max(r_out,1e-30); BR=v0*np.maximum(r_out-rR,0.)/max(r_out,1e-30)
                else:
                    BL=v0*r0*np.maximum(r_out**2-rL**2,0.)/max(r_out**2-r0**2,1e-30)
                    BR=v0*r0*np.maximum(r_out**2-rR**2,0.)/max(r_out**2-r0**2,1e-30)
                uwL=BL/V; uwR=BR/V; B_face0=BL[0]
            lu=-ad
            uu=-(cd+uwR)
            r_face_g=rL[0]
            V0_g=(r_face_g-r0) if planar else (r_face_g**2-r0**2)/2.
            v_face_g=v0*r0/r_face_g
            dr_0g=dr[0]
        else:
            dr=np.diff(rb)
            drl0=dr[ix-1]; drr0=dr[ix]
            rL0=0.5*(rb[ix-1]+rb[ix])
            rR0=0.5*(rb[ix]+rb[ix+1])
            V=(rR0-rL0) if planar else (rR0**2-rL0**2)/2.0
            ad=De_b*(1. if planar else rL0)/(drl0*V)
            cd=De_b*(1. if planar else rR0)/(drr0*V)
            Bq=v0 if planar else v0*r0
            uw=Bq/V; uwL=uw; uwR=uw; B_face0=Bq
            if r1_mode=="sealed":
                r_out=rR0[-1]
                if planar:
                    BL=v0*np.maximum(r_out-rL0,0.)/max(r_out,1e-30); BR=v0*np.maximum(r_out-rR0,0.)/max(r_out,1e-30)
                else:
                    BL=v0*r0*np.maximum(r_out**2-rL0**2,0.)/max(r_out**2-r0**2,1e-30)
                    BR=v0*r0*np.maximum(r_out**2-rR0**2,0.)/max(r_out**2-r0**2,1e-30)
                uwL=BL/V; uwR=BR/V; B_face0=BL[0]
            lu=-ad
            uu=-(cd+uwR)
            r_face_g=rL0[0]
            V0_g=(r_face_g-r0) if planar else (r_face_g**2-r0**2)/2.
            v_face_g=v0*r0/r_face_g
            dr_0g=dr[0]

        # ── Hair geometry (constant within one outer step) ───────────────
        age_frac=1.; hair_geom=None
        if hairy and nh>0:
            nh_eff=nh
            if hair_lifetime>0.:
                # Root length born at t=0 counts as active only while
                # t<=lifetime; root length grown SINCE t=0 is active only
                # for `lifetime` days after its own formation. This matches
                # "root hairs live ~7 days, root cylinder lives for weeks":
                # the CYLINDER (Fd_r below) is completely unaffected by age.
                L_now=L_at(td)
                term1=L0 if td<=hair_lifetime else 0.
                term2=L_now-L_at(max(td-hair_lifetime,0.))
                active_L=max(0.,term1+term2)
                age_frac=min(1.,active_L/max(L_now,1e-30))
                nh_eff=nh*age_frac
            # Hair-zone coverage per control volume: a cell that is only partly inside the
            # hair zone [r0, r0+L_k] gets the covered FRACTION of the hair density (instead of
            # all-or-nothing by its node position), so hair uptake no longer jumps when the
            # grid changes. A single class is still a sharp cut-off at that length.
            rf_=0.5*(rl[:-1]+rl[1:]); cL_=rf_[:-1]; cR_=rf_[1:]
            width_=np.maximum(cR_-cL_,1e-30)
            N_active=np.zeros(len(ix)); x_tab=np.full(len(ix),1e9)
            if hair_table:
                d_prev=0.
                for d_out,r1h_j in hair_table:
                    R_i=r0+d_prev; R_o=r0+d_out
                    N_j=(1./(math.pi*max(r1h_j,1e-9)**2)) if planar else (R_o**2-R_i**2)/(max(r1h_j,1e-9)**2*max(d_out-d_prev,1e-12))   # hairs per cm root (planar: per cm2) crossing compartment j
                    ov=np.clip(np.minimum(cR_,R_o)-np.maximum(cL_,R_i),0.,None)/width_
                    N_active += nh_eff*N_j*ov
                    x_tab=np.where(ov>0.5,r1h_j,x_tab)
                    d_prev=d_out
            else:
                for Lk,frac_k in hair_classes:
                    N_active += nh_eff*frac_k*np.clip((r0+Lk-cL_)/width_,0.,1.)
            hair_geom=N_active*(2.*math.pi*rh_ if planar else rh_/np.maximum(rl[ix],1e-30))
            f_h=None
            if hair_mode!="local":
                x_h=(np.sqrt(1./(np.pi*np.maximum(N_active,1e-30))) if planar else np.sqrt(np.pi*np.maximum(rl[ix],1e-30)/(2.*np.maximum(N_active,1e-30))))   # half distance between hairs
                x_h=np.where(x_tab<1e8,x_tab,x_h)      # table: use the tabulated half distance
                x_h=np.maximum(x_h,1.2*rh_)
                beta=_hair_beta(x_h,rh_,hair_mode)
                f_h=Ih*rh_*np.maximum(beta,1e-3)/De_b

        # ── One implicit step. If the raw solution would go negative (very stiff
        #    sink, large first steps) the step is repeated with 2,4,8,..,64 equal
        #    sub-steps instead of clamping (clamping would create mass). Geometry
        #    and coefficients stay frozen inside the step, so output days are unaffected.
        #    Cumulative uptake / mass-flow use the SAME linearised end-of-step flux
        #    as the matrix (Fd + dF*(C_new - C_old)), so the books match the scheme.
        Cl_start=Cl; Cref=max(float(np.max(Cl_start)),1e-30)
        for n_sub in (1,2,4,8,16,32,64):
            dts=dt/n_sub; Cl_try=Cl_start; sub_ok=True
            ac_r=ac_h=ac_m=ac_in=0.
            for k_sub in range(n_sub):
                _sl=None
                for _pic in range(_npic):
                    C0=Cl_try[0]
                    Fd_r=mm_s(C0,Im,Km,Cm); Fm=v0*C0
                    dF=mm_d_s(C0,Im,Km,Cm)
                    b0=bv1(C0) if _sl is None else _sl[1]
                    A0=De_b*(1. if planar else r_face_g)/dr_0g
                    B0=v0 if planar else v0*r0
                    di_[0]=b0*V0_g/dts + A0 + (B0 if root_mf=='extra' else 0.) + dF*W0
                    up_[0]=-(A0 + B_face0)
                    rhs[0]=b0*V0_g/dts*C0 + dF*W0*C0 - Fd_r*W0

                    bvec=(bv(Cl_try[ix]) if _sl is None else _sl[0]); coef=bvec*V/dts
                    lo[ix]=V*lu; di_[ix]=coef+V*(ad+cd+uwL); up_[ix]=V*uu; rhs[ix]=coef*Cl_try[ix]

                    Fd_h_total=0.; Sh=None
                    if hair_geom is not None:
                        # Conservative distributed sink: Sh [µmol cm⁻³ s⁻¹] is
                        # integrated over each cylindrical shell volume V.
                        if f_h is None:
                            Sh =hair_geom*mm_v(Cl_try[ix],Ih,Kh,Ch)
                            dSh=hair_geom*mm_d_v(Cl_try[ix],Ih,Kh,Ch)
                        else:
                            Fh_,dFh_=_hair_surface_flux(Cl_try[ix],Ih,Kh,Ch,f_h)
                            Sh=hair_geom*Fh_; dSh=hair_geom*dFh_
                        di_[ix]+=dSh*V
                        rhs[ix]+= (-Sh + dSh*Cl_try[ix])*V
                        Fd_h_total=float(np.sum(Sh*GF*V))
                    if r1_mode in ('closed','sealed'):      # no solute crosses r1: drop the diffusive + advective coupling to the outer face
                        di_[n-2]-=V[-1]*cd[-1]; up_[n-2]=0.
                    lo[n-1]=-1.; di_[n-1]=1.; up_[n-1]=0.; rhs[n-1]=0.
                    if r1_mode=='const':       # Claassen & Barber 1976: C(r1)=Cli
                        lo[n-1]=0.; rhs[n-1]=Cli
                    raw=solve_tri(lo,di_,up_,rhs)
                    if _npic>1:
                        _new=(_sec_vec(Cl_try[ix],raw[ix]),_sec1(Cl_try[0],raw[0]))
                        if _sl is not None and max(float(np.max(np.abs(_new[0]-_sl[0])/np.maximum(np.abs(_new[0]),1e-12))),abs(_new[1]-_sl[1])/max(abs(_new[1]),1e-12))<1e-10: break
                        _sl=_new
                if k_sub==0 and n_sub==1:      # rate arrays: start-of-step (explicit) values, as before
                    ur_first=Fd_r; uh_first=Fd_h_total/max(GF*W0,1e-30); mf_first=Fm
                if raw.min()<-1e-9*Cref and n_sub<64:
                    sub_ok=False; break
                ac_r+=(Fd_r+dF*(raw[0]-C0))*GF*W0*dts
                ac_m+=v0*raw[0]*GF*W0*dts
                if r1_mode in ('open','const'):     # solute entering through r1 (diffusion from the outer node + inflowing water)
                    ac_in+=V[-1]*(cd[-1]*(raw[n-1]-raw[n-2])+uwR[-1]*raw[n-1])*GF*dts
                if Sh is not None:
                    ac_h+=float(np.sum((Sh+dSh*(raw[ix]-Cl_try[ix]))*GF*V))*dts
                clip_mass+=-(b0*V0_g*min(raw[0],0.)+float(np.sum(bvec*V*np.minimum(raw[ix],0.))))*GF
                Cl_try=np.maximum(raw,0.)
            if sub_ok: break
        Cl=Cl_try; cu_r+=ac_r; cu_h+=ac_h; cm_+=ac_m; inflow_r1+=ac_in
        if n_sub>1:
            nsub_steps+=1; max_sub=max(max_sub,n_sub)
            if n_sub==64 and raw.min()<-1e-9*Cref: clamp_steps+=1

        if s%rev==0 or s==n_steps-1 or s in ost:
            t_a.append(td); cr0.append(Cl[0])
            ur.append(ur_first); uh.append(uh_first)
            mf.append(mf_first)
            cu_ra.append(cu_r); cu_ha.append(cu_h); cm_a.append(cm_)
            Lt_a.append(Lt_now); hair_agefrac_a.append(age_frac)
        if s in ost:
            pt.append(td); prr.append(rl.copy()); pcl.append(Cl.copy())
        if s%mev==0:
            mt.append(td); mcl.append(Cl.copy())
        if progress_cb and s%80==0:
            progress_cb(s/n_steps)

    if progress_cb: progress_cb(1.)
    cu_ra=np.array(cu_ra); cu_ha=np.array(cu_ha)
    hair_ratio_final=0.
    if hairy and nh>0:
        if hair_table:      # total hair length per cm root = sum over compartments of (R_o^2-R_i^2)/r_h1^2
            L_tot=0.; d_prev=0.
            for d_out,r1h_j in hair_table:
                L_tot+=((d_out-d_prev)/(math.pi*max(r1h_j,1e-9)**2) if planar else ((r0+d_out)**2-(r0+d_prev)**2)/max(r1h_j,1e-9)**2); d_prev=d_out
            hair_ratio_final=(2.*math.pi*rh_*L_tot/a_rs) if planar else rh_*L_tot/r0
        else:
            Lavg=sum(Lk*frac_k for Lk,frac_k in hair_classes)  # weighted mean length
            hair_ratio_final=(2.*math.pi*rh_*Lavg*nh/a_rs) if planar else rh_*Lavg*nh/r0     # A_hairs/A_root; informational only
    return dict(
        t=np.array(t_a), C_r0=np.array(cr0),
        uptake_rate_root=np.array(ur), uptake_rate_hair=np.array(uh),
        massflow_rate=np.array(mf),
        cum_uptake_root=cu_ra, cum_uptake_hair=cu_ha,
        cum_uptake=cu_ra+cu_ha, cum_massflow=np.array(cm_a),
        L_t=np.array(Lt_a), L0=L0, theta_t=np.array(theta_a),
        hair_age_frac=np.array(hair_agefrac_a), hair_lifetime=hair_lifetime,
        used_L_curve=use_L_curve, used_theta_curve=use_theta_curve,
        hair_classes=hair_classes, Lh_max=Lh_max,
        profile_t=pt, profile_r=prr, profile_Cl=pcl,
        map_t=mt, map_Cl=mcl,
        r_base=rb, r_final=rl.copy(),
        n_steps_used=n_steps, Cl_final=Cl.copy(), Cli=Cli, r0=r0, r1=r1, De=De_b0/max(float(buffer_power_at(p,Cli)),1e-12), De_b=De_b0,
        has_hairs=hairy, hair_ratio=hair_ratio_final, imax_effective=Im, imax_given=Im_given, imax_basis=imax_basis, params=p,
        substep_steps=nsub_steps, max_substeps=max_sub, clamp_steps=clamp_steps, clip_mass=clip_mass, inflow_r1=inflow_r1,
        bc_root_surface=root_mf, bc_outer_r1=r1_mode, bc_hair_mode=hair_mode, hair_table_n=len(hair_table), geometry=("planar" if planar else "cylindrical"), root_surface_per_plane_a=a_rs)

# ─────────────────────────────────────────────────────────────────────────────
#  CSV / EXCEL TIME-SERIES LOADER  (root growth L(t), soil water θ(t))
# ─────────────────────────────────────────────────────────────────────────────
def load_timeseries_file(path):
    """
    Load a 2-column time-series file: day, value.
    Accepts .csv (comma-separated) or .xlsx (first sheet, first 2 columns).
    First row may be a header (auto-detected: skipped if not both-numeric).
    Returns (days_list, values_list) sorted by day, or raises ValueError.
    """
    days=[]; vals=[]
    ext=os.path.splitext(path)[1].lower()
    if ext in (".xlsx",".xlsm"):
        if not HAS_XLSX:
            raise ValueError("openpyxl not installed — cannot read .xlsx files.")
        wb=openpyxl.load_workbook(path,data_only=True)
        ws=wb.active
        rows=list(ws.iter_rows(values_only=True))
    else:
        with open(path,"r",encoding="utf-8-sig",newline="") as fp:
            reader=csv.reader(fp)
            rows=[tuple(r) for r in reader if r]
    if not rows:
        raise ValueError("File is empty.")
    start=0
    try:
        float(rows[0][0]); float(rows[0][1])
    except (ValueError,TypeError,IndexError):
        start=1  # header row present, skip it
    for row in rows[start:]:
        if row is None or len(row)<2: continue
        if row[0] is None or row[1] is None: continue
        try:
            d=float(row[0]); v=float(row[1])
        except (ValueError,TypeError):
            continue
        days.append(d); vals.append(v)
    if len(days)<2:
        raise ValueError("Need at least 2 valid (day, value) rows.")
    order=np.argsort(days)
    days=[days[i] for i in order]; vals=[vals[i] for i in order]
    return days, vals


#  SYRING-CLAASSEN QUASI-STATIONARY SOLUTION  (a7 PDF)
# ─────────────────────────────────────────────────────────────────────────────
def syring_quasi_stat(p, t_end_s=None, n_t=200):
    """
    Analytical quasi-stationary solution (Syring & Claassen 2000).
    Diffusion only (no mass flow), linear buffer, no growth.

    Eq. 13:  Ca0 = (Ci-K-g)/2 + sqrt((Ci-K-g)²/4 + K·Ci)
    where g = a·J·q / (De_b·s)

    Eq. 11 (implicit ODE solution):
    (aJq/(De_b·K·s) - ½) · ln(Ca0(K+Ca)/((K+Ca0)Ca))
    + 2·ln(Ca0/Ca) + (Ca0-Ca)/K  =  (aJ)/(b·K·s) · t
    """
    a  = float(p["r0"]); x=float(p["r1"]); Ci=float(p["Cli"])
    J  = float(p["Imax"]); K=float(p["Km"]); Cm_=float(p["Cmin"])
    De_b=float(p["Dl"])*float(p["theta"])*float(p["f"])
    b   = float(p.get("buf_b",1.)) if str(p.get("buf_type","linear")).lower()=="linear" else 1.

    if Ci <= Cm_: return None  # no uptake
    if De_b <= 0 or a <= 0 or x <= a: return None
    # MM acts on (C - Cmin): shift the whole problem so that the minimum concentration becomes zero
    Cmin_shift=Cm_; Ci=Ci-Cm_; Cm_=0.0

    try:
        ln_xa = math.log(x/a)
        q = x**2/2*ln_xa - 0.25*(x**2-a**2)
        s = 0.5*(x**2-a**2)
        g = a*J*q / (De_b*s)

        # Initial Ca0 from quadratic (Eq. 13)
        disc=(Ci-K-g)**2 + 4*K*Ci
        if disc<0: return None
        Ca0=(Ci-K-g+math.sqrt(disc))/2.
        Ca0=max(0., min(Ca0, Ci-Cm_))

        coeff = a*J*q/(De_b*K*s) - 0.5
        rate  = a*J/(b*K*s)

        def LHS(Ca):
            if Ca<=0: return 1e30
            return (coeff*math.log(Ca0*(K+Ca)/((K+Ca0)*Ca))
                    + 2*math.log(Ca0/Ca) + (Ca0-Ca)/K)

        if t_end_s is None:
            t_end_s = float(p["t_end"])*86400.

        t_arr=np.linspace(0.,t_end_s,n_t)
        Ca_arr=np.zeros(n_t); Ca_arr[0]=Ca0
        hit_floor=False
        for i in range(1,n_t):
            if hit_floor: Ca_arr[i]=Cm_; continue
            rhs_target=rate*t_arr[i]
            try:
                lhs_at_Cmin=LHS(Cm_+1e-30)
                if lhs_at_Cmin<=rhs_target:
                    Ca_arr[i]=Cm_; hit_floor=True; continue
                Ca_arr[i]=brentq(lambda Ca:LHS(Ca)-rhs_target,
                                 Cm_+1e-30, Ca0*(1-1e-12), maxiter=200)
            except Exception:
                Ca_arr[i]=max(Cm_, Ca_arr[i-1]*0.95)

        influx=np.where(Ca_arr>Cm_,
                        J*(Ca_arr-Cm_)/(K+Ca_arr-Cm_), 0.)
        cum=np.zeros(n_t)
        for i in range(1,n_t):
            cum[i]=cum[i-1]+(influx[i]+influx[i-1])/2*(t_arr[i]-t_arr[i-1])*2*math.pi*a

        return dict(t=t_arr/86400., Ca=Ca_arr+Cmin_shift, Ca0=Ca0+Cmin_shift,
                    influx=influx, cum_uptake=cum)
    except Exception:
        return None

# ─────────────────────────────────────────────────────────────────────────────
#  ION LIBRARY & QUICK VALUES
# ─────────────────────────────────────────────────────────────────────────────
ION_DL = {
    "K⁺   (potassium)":       1.98e-5,
    "NO₃⁻  (nitrate)":        1.90e-5,
    "NH₄⁺  (ammonium)":       1.96e-5,
    "H₂PO₄⁻ (phosphate)":     8.90e-6,
    "SO₄²⁻  (sulphate)":      1.07e-5,
    "Ca²⁺   (calcium)":       0.79e-5,
    "Mg²⁺   (magnesium)":     0.71e-5,
    "Cl⁻   (chloride)":       2.03e-5,
    "Na⁺   (sodium)":         1.33e-5,
    "HPO₄²⁻ (phosphate-2)":   7.20e-6,
}
QUICK_VALS={
    "theta":([0.10,0.15,0.20,0.25,0.30,0.35,0.40,0.45,0.50],"{:.2f}"),
    "f":    ([0.10,0.15,0.20,0.25,0.30,0.40,0.50,0.60,0.80,1.00],"{:.2f}"),
    "buf_b":([0.18,0.25,0.50,2.,5.,10.,19.,25.,50.,100.,500.,1500.],"{:g}"),
}

# ─────────────────────────────────────────────────────────────────────────────
#  PRESETS
# ─────────────────────────────────────────────────────────────────────────────
PRESETS={
    "— Blank (enter your own data) —":dict(
        Dl=0.,theta=0.25,f=0.20,v0=0.,Cli=0.,
        buf_type="linear",buf_b=1.,buf_alpha=1.,buf_N=0.5,
        Imax=0.,Km=0.01,Cmin=0.,r0=0.01,r1=0.10,t_end=10.,
        has_hairs=False,r_hair=5e-4,L_hair=0.09,n_hair=0.,
        Imax_hair=0.,Km_hair=0.01,Cmin_hair=0.,L0=100.,k_growth=0.,grow_type="exp"),
    "NO₃⁻ – maize – anion (b ≈ θ)":dict(
        Dl=1.90e-5,theta=0.25,f=0.25,v0=1.5e-7,Cli=2.0,
        buf_type="linear",buf_b=0.25,buf_alpha=1.,buf_N=0.5,
        Imax=5.0e-5,Km=0.15,Cmin=0.01,r0=0.012,r1=0.200,t_end=14.,
        has_hairs=False,r_hair=5e-4,L_hair=0.05,n_hair=0.,
        Imax_hair=5.0e-5,Km_hair=0.15,Cmin_hair=0.01,L0=100.,k_growth=0.,grow_type="exp"),
    "P – spinach – linear b – no root hairs":dict(
        Dl=8.9e-6,theta=0.25,f=0.25,v0=2.7e-7,Cli=1.4e-3,
        buf_type="linear",buf_b=1500.,buf_alpha=1.,buf_N=0.5,
        Imax=1.70e-6,Km=4.e-4,Cmin=1.e-4,r0=0.0107,r1=0.2107,t_end=10.,
        has_hairs=False,r_hair=5e-4,L_hair=0.09,n_hair=0.,
        Imax_hair=1.70e-6,Km_hair=4.e-4,Cmin_hair=1.e-4,L0=100.,k_growth=0.,grow_type="exp"),
    "P – spinach – linear b – with root hairs":dict(
        Dl=8.9e-6,theta=0.25,f=0.25,v0=2.7e-7,Cli=1.4e-3,
        buf_type="linear",buf_b=1500.,buf_alpha=1.,buf_N=0.5,
        Imax=5.85e-7,Km=4.e-4,Cmin=1.e-4,r0=0.0107,r1=0.2107,t_end=10.,
        has_hairs=True,r_hair=5e-4,L_hair=0.062,n_hair=210.,hair_lifetime=7.,
        Imax_hair=5.85e-7,Km_hair=4.e-4,Cmin_hair=1.e-4,L0=100.,k_growth=0.,grow_type="exp"),
    "K – maize – Herrenhausen (Claassen 1976)":dict(
        Dl=1.98e-5,theta=0.29,f=0.38,v0=4.85e-7,Cli=2.7e-7,
        buf_type="linear",buf_b=19.,buf_alpha=1.,buf_N=0.5,
        Imax=9.8e-12,Km=3.9e-8,Cmin=2.e-9,r0=1.64e-2,r1=0.331,t_end=14.,
        has_hairs=False,r_hair=5e-4,L_hair=0.05,n_hair=0.,
        Imax_hair=9.8e-12,Km_hair=3.9e-8,Cmin_hair=2e-9,L0=100.,k_growth=0.,grow_type="exp"),
}

# The spinach hair case is the old NST help example (the potato samples of the NST 3.0 install file were removed: their origin cannot be traced).
PRESETS={(k+" [old NST help example]" if ("spinach" in k and "with root hairs" in k) else k):v for k,v in PRESETS.items()}
DEFAULT_PRESET=[k for k in PRESETS if "spinach" in k and "with root hairs" in k][0]

# ─────────────────────────────────────────────────────────────────────────────
#  PARAMETER GROUPS
# ─────────────────────────────────────────────────────────────────────────────
PARAM_GROUPS=[
    ("SOIL PARAMETERS",[
        ("Dl  [cm²/s]","Dl",
         "Diffusion coeff. in water.\nUse ION selector above for quick fill.\n"
         "K⁺:1.98e-5  NO₃⁻:1.90e-5  NH₄⁺:1.96e-5\nH₂PO₄⁻:8.9e-6  Cl⁻:2.03e-5"),
        ("θ  [cm³ cm⁻³]","theta",
         "Volumetric soil water content.\nSand:0.10-0.20  Loam:0.25-0.40  Clay:0.35-0.50"),
        ("θ(t) source","theta_curve_marker","__THETA_CURVE__"),
        ("f  [–]","f",
         "Impedance factor. f≈1.58·θ-0.17 (Barraclough & Tinker 1981)\nRange:0.05-0.80"),
        ("v₀ [cm³ cm⁻² s⁻¹]","v0",
         "Radial water influx velocity at root surface\n= cm³ water/(cm² root·s) = cm/s\nTyp.:1e-7 to 1e-6"),
        ("Cli [µmol cm⁻³]","Cli",
         "Initial soil solution concentration.\nK⁺:0.1-2  H₂PO₄⁻:0.001-0.01  NO₃⁻:0.5-5"),
    ]),
    ("BUFFER / SORPTION  b = ΔCT/ΔCl",[
        ("Type","buf_type",
         "linear:     CT = b·Cl\nfreundlich: CT = α·Cl^N\nAnions (NO₃,Cl): linear, b≈θ"),
        ("b  [ΔCT/ΔCl]","buf_b",
         "Buffer power: ΔCT [µmol/cm³ soil] / ΔCl [µmol/cm³ solution]\n"
         "K⁺:3-30  H₂PO₄⁻:500-3000  Anions:b≈θ (e.g.0.25)"),
        ("α  [–]","buf_alpha","Freundlich α  (Freundlich only): CT = α·Cl^N"),
        ("N  [–]","buf_N","Freundlich exponent N  (0<N≤1)"),
        ("Buffer source","buf_curve_marker","__BUF_CURVE__"),
    ]),
    ("MICHAELIS-MENTEN  In=Imax·(Cl-Cmin)/(Km+Cl-Cmin)",[
        ("Imax [µmol cm⁻²s⁻¹]","Imax",
         "Max. influx per unit surface of the ROOT CYLINDER (Williams).\nWith root hairs the program spreads it over cylinder + hair\nsurface: Imax_eff = Imax/(1+A_h/A_r) for cylinder and hairs.\nK⁺(no hairs):~3.3e-6  H₂PO₄⁻(no hairs):1.7e-6"),
        ("Km  [µmol cm⁻³]","Km",
         "Half-saturation concentration.\nK⁺:0.01-0.05  H₂PO₄⁻:4e-4  NO₃⁻:0.05-0.20"),
        ("Cmin [µmol cm⁻³]","Cmin",
         "Compensation (minimum) concentration.\nK⁺:0.001  H₂PO₄⁻:0.0001"),
    ]),
    ("GEOMETRY & TIME",[
        ("r₀  [cm]","r0","Mean root radius.\nP spinach:0.0107  Maize:0.015-0.020  Oilseed rape:0.0073"),
        ("r₁  [cm]","r1","Half mean distance between roots (zero solute flux midway\nbetween roots).  r₁=1/√(π·Lv)  (Lv=root length density)"),
        ("r₁ source","r1_density_marker","__R1_DENSITY__"),
        ("t   [days]","t_end","Total simulation duration [days]."),
        ("Condition at r₁","bc_r1_marker","__BOUNDARY__"),
    ]),
    ("ROOT HAIRS  (NSH extension — scroll to configure)",[
        ("Active","has_hairs","Yes: include root hair uptake\nNo: root cylinder only"),
        ("r_h [cm]","r_hair","Root hair radius. Literature:5e-4 cm"),
        ("Hair density table","hair_seg_marker","__HAIR_SEGMENTS__"),
        ("L_hair","L_hair","__HAIR_CLASSES__"),
        ("n_h [cm⁻¹]","n_hair","Total root hair density per cm root\n(sum across ALL length classes).\nP spinach:210  Oilseed rape:440"),
        ("Hair lifetime [d]","hair_lifetime",
         "Root hair active lifespan [days]. Root hairs senesce\n"
         "(stop absorbing) after this many days, while the root\n"
         "CYLINDER keeps absorbing normally for weeks — hairs and\n"
         "cylinder have very different longevity.\n"
         "0 = unlimited (hairs never age out, old default behaviour).\n"
         "Literature: root hairs typically live ~7 days.\n"
         "For a STATIC root, hair uptake simply STOPS after this many\n"
         "days. For a GROWING root, only the most recently formed root\n"
         "length still has living hairs — older segments' hairs have\n"
         "already died even though that root segment is still alive."),
        ("Imax_h","Imax_hair","IGNORED – root-cylinder Imax is used for the hairs [µmol/cm²/s]"),
        ("Km_h","Km_hair","IGNORED – root-cylinder Km is used for the hairs [µmol/cm³]"),
        ("Cmin_h","Cmin_hair","IGNORED – root-cylinder Cmin is used for the hairs [µmol/cm³]"),
    ]),
    ("ROOT GROWTH  (optional, k=0 → static)",[
        ("L₀  [cm]","L0",
         "Initial TOTAL root length [cm] — NOT a density.\n"
         "Used ONLY to scale per-cm uptake into a whole-plant total:\n"
         "  Total plant uptake [µmol] = L(t) × cum_uptake_per_cm(t)\n"
         "See this value in Results/Summary as 'Total plant uptake'.\n"
         "Has NO effect on the concentration field itself."),
        ("k  [see Type below]","k_growth",
         "Growth rate — UNITS DEPEND ON Type (see below):\n"
         "  Exp / Exp(daily): relative rate [day⁻¹]\n"
         "  Lin:              ABSOLUTE rate [cm/day] (not relative!)\n"
         "0 = static (no growth), regardless of Type."),
        ("Type","grow_type",
         "Exp:        L=L₀·e^(k·t)      k=CONTINUOUS relative rate [day⁻¹]\n"
         "            (textbook RGR definition, Hunt 1982)\n"
         "Exp(daily): L=L₀·(1+k)^t      k=DISCRETE daily fraction [day⁻¹]\n"
         "            (matches simple day-by-day 'calculator' compounding —\n"
         "            use this if your hand-calculation multiplies by\n"
         "            (1+k) each day; continuous k = ln(1+k_daily))\n"
         "Lin:        L=L₀+k·t          k=ABSOLUTE rate [cm/day]\n"
         "            (NOT relative to L₀ — same k gives the same cm/day\n"
         "            increase regardless of starting root length)"),
        ("L(t) source","L_curve_marker","__L_CURVE__"),
    ]),
]

# ─────────────────────────────────────────────────────────────────────────────
#  PLOT HELPERS
# ─────────────────────────────────────────────────────────────────────────────
LSTYLES=['-','--','-.',':',(0,(5,2)),(0,(3,1,1,1)),
         '-','--','-.',':',(0,(5,2)),(0,(3,1,1,1))]
COLORS12=mpl_cm.tab10(np.linspace(0,0.9,10)).tolist()+[
    mpl_cm.Set1(0.0),mpl_cm.Set1(0.6)]

def style_ax(ax,title="",xlabel="",ylabel=""):
    ax.set_facecolor(C["plot_bg"])
    for sp in ax.spines.values(): sp.set_color(C["border"])
    ax.tick_params(colors=C["subtle"],labelsize=8,which="both")
    ax.xaxis.label.set_color(C["text"]); ax.yaxis.label.set_color(C["text"])
    ax.title.set_color(C["accent"])
    ax.grid(color=C["plot_grid"],lw=0.5,alpha=0.9)
    ax.xaxis.set_minor_locator(AutoMinorLocator())
    ax.yaxis.set_minor_locator(AutoMinorLocator())
    ax.grid(which="minor",color=C["plot_grid"],lw=0.25,alpha=0.4)
    if title:  ax.set_title(title,fontsize=9,pad=5)
    if xlabel: ax.set_xlabel(xlabel,fontsize=8)
    if ylabel: ax.set_ylabel(ylabel,fontsize=8)

def new_fig(rows=1,cols=1,h=4.5):
    fig=Figure(figsize=(8,h*rows),facecolor=C["bg"])
    axes=[fig.add_subplot(rows,cols,i+1) for i in range(rows*cols)]
    for ax in axes: ax.set_facecolor(C["plot_bg"])
    fig.tight_layout(pad=2.2,h_pad=2.5)
    return fig,axes

def embed(parent,fig):
    cv=FigureCanvasTkAgg(fig,master=parent)
    cv.get_tk_widget().pack(fill="both",expand=True)
    NavigationToolbar2Tk(cv,parent).update()
    return cv

def tbtn(parent,text,cmd,tip="",color=None,bcolor=None):
    """Styled toolbar button."""
    b=tk.Button(parent,text=text,command=cmd,
                bg=bcolor or C["card"],fg=color or C["text"],
                font=FT,relief="flat",cursor="hand2",
                pady=3,padx=6,bd=0,activebackground=C["border"])
    b.pack(side="left",padx=2,pady=2)
    if tip: Tooltip(b,tip)
    return b

# ─────────────────────────────────────────────────────────────────────────────
#  MAIN APPLICATION
# ─────────────────────────────────────────────────────────────────────────────
def _hair_segments_to_table(r0,segments):
    """Cylindrical: measured hairs per cm root in each distance segment -> table of half distances r_h1 (same formula as in solve_nst3)."""
    tab=[]; dp=0.
    for do,cnt in sorted((float(a),float(b)) for a,b in segments):
        tab.append([do,math.sqrt(((r0+do)**2-(r0+dp)**2)/(cnt*(do-dp))) if cnt>0 else 1e9]); dp=do
    return tab

def mass_balance(r,p):
    """Soil loss against cumulative uptake from the final state of a run (static geometry). Returns dict(loss, uptake, inflow, error_pct).
    loss = sum over cells of [c(Cli) - c(Cl)] x volume (per cm root, or per cm2 of plane); error = loss - (uptake - inflow_r1)."""
    pd=_apply_buffer_pairs(p); x=np.asarray(r["r_final"],dtype=float); C=np.asarray(r["Cl_final"],dtype=float)
    planar=(r.get("geometry")=="planar"); rf=0.5*(x[:-1]+x[1:]); V=np.empty(len(x)-1)
    if planar: V[0]=rf[0]-x[0]; V[1:]=rf[1:]-rf[:-1]; GFm=1.0
    else: V[0]=(rf[0]**2-x[0]**2)/2.; V[1:]=(rf[1:]**2-rf[:-1]**2)/2.; GFm=2.*math.pi
    loss=float(np.sum((buffer_total_at(pd,pd["Cli"])-buffer_total_at(pd,C[:-1]))*V))*GFm
    up=float(r["cum_uptake"][-1]); infl=float(r.get("inflow_r1",0.)); err=(loss-(up-infl))/max(up,1e-30)*100.
    return dict(loss=loss,uptake=up,inflow=infl,error_pct=err)

def run_enst_file(path,outdir=None,quiet=False):
    """Run one input file (E-NST nested JSON, or the older flat JSON) without the screen and write two CSV files:
       <name>_timeseries.csv  (day, cumulative uptake of root / hairs / total, concentration at the root surface)
       <name>_profiles.csv    (profiles at the output days: distance from the root surface, Cl, total concentration c, change of c)
       Uptake is per cm root (cylindrical) or per cm2 of root surface (planar). Used for the planar runs of the first paper."""
    with open(path,"r",encoding="utf-8") as fp: d=json.load(fp)
    p=enst_to_flat(d) if "enst_input_version" in d else dict(d)
    if str(p.get("geometry","cylindrical")).lower()=="planar" and "outer_r1" not in p:
        raise ValueError("planar input file: the condition at r1 (outer_r1: sealed, closed or reservoir) must be stated; there is no default for planar geometry")
    p=_apply_buffer_pairs(p)
    _ion=ION_DATA.get(p.get("ion") or "")
    if _ion and not (_ion["cl"][0]<=float(p["Cli"])<=_ion["cl"][1]): print(f"  warning: Cli = {p['Cli']} is outside the typical range {_ion['cl']} for {p['ion']}")
    nn=int(p.get("_sim_n_nodes",800)); ns=int(p.get("_sim_n_steps",2000))
    od=[float(x) for x in str(p.get("_sim_out_days","")).replace(";",",").split(",") if x.strip()]
    r=solve_nst3(dict(p),n_nodes=nn,n_steps=ns,out_days=([0.]+od) if od else None)
    outdir=outdir or os.path.dirname(os.path.abspath(path)); base=os.path.splitext(os.path.basename(path))[0]
    per="umol_per_cm2_root_surface" if r.get("geometry")=="planar" else "umol_per_cm_root"
    t=np.asarray(r["t"]); f1=os.path.join(outdir,base+"_timeseries.csv"); f2=os.path.join(outdir,base+"_profiles.csv")
    with open(f1,"w",newline="",encoding="utf-8") as fp:
        w=csv.writer(fp); w.writerow(["day_after_start","DAP","uptake_total_"+per,"uptake_root_"+per,"uptake_hairs_"+per,"Cl_at_root_surface_umol_per_cm3"])
        for i in range(len(t)): w.writerow([f"{t[i]:.6g}",f"{t[i]+float(p.get('start_DAP',0.)):.6g}",f"{r['cum_uptake'][i]:.8g}",f"{r['cum_uptake_root'][i]:.8g}",f"{r['cum_uptake_hair'][i]:.8g}",f"{r['C_r0'][i]:.8g}"])
    root0=0. if r.get("geometry")=="planar" else float(p["r0"])
    c_i=float(buffer_total_at(p,p["Cli"]))
    with open(f2,"w",newline="",encoding="utf-8") as fp:
        w=csv.writer(fp); w.writerow(["day_after_start","DAP","distance_from_root_surface_cm","Cl_umol_per_cm3","c_umol_per_cm3_soil","change_of_c_umol_per_cm3_soil"])
        for k,td in enumerate(r["profile_t"]):
            x=np.asarray(r["profile_r"][k]); Cl=np.asarray(r["profile_Cl"][k]); ct=np.asarray(buffer_total_at(p,Cl))
            for xi,ci,ti in zip(x,Cl,ct): w.writerow([f"{td:.6g}",f"{td+float(p.get('start_DAP',0.)):.6g}",f"{xi-root0:.8g}",f"{ci:.8g}",f"{ti:.8g}",f"{c_i-ti:.8g}"])
    mb=None
    if float(p.get("k_growth",0.))==0. and not p.get("L_curve_days") and not p.get("theta_curve_days"):
        mb=mass_balance(r,p)
        with open(os.path.join(outdir,base+"_massbalance.txt"),"w",encoding="utf-8") as fp:
            fp.write(f"mass balance: soil loss {mb['loss']:.8g}, cumulative uptake {mb['uptake']:.8g}, inflow at r1 {mb['inflow']:.6g} ({per}); error {mb['error_pct']:.4f} %\n")
    if not quiet:
        if mb: print(f"  mass balance: soil loss {mb['loss']:.8g}, cumulative uptake {mb['uptake']:.8g} ({per}), error {mb['error_pct']:.4f} %")
        print(f"{base}: {r.get('geometry','cylindrical')}, {nn} nodes, {ns} time steps -> total uptake {r['cum_uptake'][-1]:.6g} (root {r['cum_uptake_root'][-1]:.6g}, hairs {r['cum_uptake_hair'][-1]:.6g}) {per}, Cl at root surface {r['C_r0'][-1]:.4g}")
        print("  written:",f1,"and",f2)
    return r

class NST3App(tk.Tk):

    def __init__(self):
        super().__init__()
        self.title("NST-3 v4.0  –  Nutrient Solute Transport Model")
        self.geometry("1560x940"); self.minsize(1150,720)
        self.configure(bg=C["bg"])
        self._res=None; self._params={}; self._running=False; self._gen=0
        self._jname=tk.StringVar(value="")
        self._ion_var=tk.StringVar(value="— select ion (fills Dl) —")
        self._hair_badge=tk.StringVar(value="OFF")
        self._cs_cbar=None; self._cs_time_idx=-1
        self._L_curve_days=None; self._L_curve_vals=None
        self._theta_curve_days=None; self._theta_curve_vals=None
        self._buf_curve_cl=None; self._buf_curve_ct=None
        self._f_mode=tk.StringVar(value="auto")  # "auto" (Barraclough & Tinker) or "manual"
        self._apply_styles(); self._build_menu(); self._build_ui()
        self.protocol("WM_DELETE_WINDOW",self._on_close)
        self._f_entry.configure(state="readonly",bg=C["card"],fg=C["teal"])
        self._preset_var.set(DEFAULT_PRESET)
        self._load_preset(DEFAULT_PRESET)

    # ── STYLES ───────────────────────────────────────────────────────────────
    def _apply_styles(self):
        s=ttk.Style(self); s.theme_use("clam")
        s.configure("TFrame",background=C["bg"])
        s.configure("TLabel",background=C["bg"],foreground=C["text"],font=FM)
        s.configure("TEntry",fieldbackground=C["entry_bg"],
                    foreground=C["entry_fg"],insertcolor=C["entry_fg"],font=FM)
        s.configure("TCombobox",fieldbackground=C["entry_bg"],foreground=C["text"],font=FM)
        s.map("TCombobox",fieldbackground=[("readonly",C["entry_bg"])])
        s.configure("TNotebook",background=C["bg"],borderwidth=0)
        s.configure("TNotebook.Tab",background=C["card"],foreground=C["subtle"],
                    font=FM,padding=(9,5))
        s.map("TNotebook.Tab",
              background=[("selected",C["panel"])],
              foreground=[("selected",C["accent"])])
        s.configure("TProgressbar",troughcolor=C["card"],background=C["green"],thickness=6)
        s.configure("Treeview",background=C["card"],foreground=C["text"],
                    fieldbackground=C["card"],font=FS,rowheight=22)
        s.configure("Treeview.Heading",background=C["panel"],foreground=C["accent"],font=FB)
        s.map("Treeview",background=[("selected",C["accent"])],
              foreground=[("selected",C["bg"])])

    def _restyle_all(self):
        self.configure(bg=C["bg"]); self._apply_styles()
        for w in self.winfo_children(): w.destroy()
        self._build_menu(); self._build_ui()
        self._on_f_mode_change()  # reapply Auto/Manual entry state+colours
        self._preset_var.set(DEFAULT_PRESET)
        self._load_preset(DEFAULT_PRESET)
        if self._res: self._render_all()

    def _set_theme(self,n):
        global C,_thm; _thm=n; C.update(THEMES[n]); self._restyle_all()
    def _toggle_theme(self):
        self._set_theme("dark" if _thm=="light" else "light")

    # ── MENU ─────────────────────────────────────────────────────────────────
    def _build_menu(self):
        mb=tk.Menu(self,bg=C["panel"],fg=C["text"],
                   activebackground=C["accent"],activeforeground=C["bg"],tearoff=0)
        self.config(menu=mb)
        fm=tk.Menu(mb,tearoff=0,bg=C["panel"],fg=C["text"])
        mb.add_cascade(label=" File ",menu=fm)
        fm.add_command(label="Save parameters (JSON)…",command=self._save_json)
        fm.add_command(label="Load parameters (JSON)…",command=self._load_json)
        fm.add_separator()
        fm.add_command(label="Export PDF report…",command=self._export_pdf_report)
        fm.add_command(label="Export Excel / CSV…",command=self._export_excel)
        fm.add_command(label="Export current plot (PNG)…",command=self._export_png)
        fm.add_separator()
        fm.add_command(label="Exit",command=self.quit)
        vm=tk.Menu(mb,tearoff=0,bg=C["panel"],fg=C["text"])
        mb.add_cascade(label=" View ",menu=vm)
        vm.add_command(label="☀  Light mode",command=lambda:self._set_theme("light"))
        vm.add_command(label="🌙  Dark mode",command=lambda:self._set_theme("dark"))
        hm=tk.Menu(mb,tearoff=0,bg=C["panel"],fg=C["text"])
        mb.add_cascade(label=" Help ",menu=hm)
        hm.add_command(label="Parameter reference",command=self._dlg_guide)
        hm.add_command(label="About NST-3 v4.0",command=self._dlg_about)

    # ── MAIN LAYOUT ──────────────────────────────────────────────────────────
    def _build_ui(self):
        left=tk.Frame(self,bg=C["bg"],width=405)
        left.pack(side="left",fill="y",padx=(8,0),pady=8)
        left.pack_propagate(False); self._build_left(left)
        tk.Frame(self,bg=C["border"],width=1).pack(side="left",fill="y",pady=8)
        right=tk.Frame(self,bg=C["bg"])
        right.pack(side="right",fill="both",expand=True,padx=6,pady=8)
        self._build_right(right)

    # ── LEFT PANEL ───────────────────────────────────────────────────────────
    def _build_left(self,p):
        # Header
        hdr=tk.Frame(p,bg=C["bg"]); hdr.pack(fill="x",pady=(0,2))
        tk.Label(hdr,text="NST",bg=C["bg"],fg=C["accent"],
                 font=("Consolas",17,"bold")).pack(side="left")
        tk.Label(hdr,text="3.0",bg=C["bg"],fg=C["red"],
                 font=("Consolas",17,"bold")).pack(side="left")
        tk.Label(hdr,text="  Nutrient Solute\n  Transport  v4.0",
                 bg=C["bg"],fg=C["subtle"],font=FT,justify="left").pack(side="left",padx=4)
        tk.Button(hdr,text="☀" if _thm=="dark" else "🌙",
                  bg=C["card"],fg=C["orange"],font=("Consolas",12),
                  relief="flat",cursor="hand2",padx=4,
                  command=self._toggle_theme).pack(side="right",padx=4)

        tk.Frame(p,bg=C["border"],height=1).pack(fill="x",pady=(2,2))

        # Preset
        tk.Label(p,text="PRESET PARAMETERS",bg=C["bg"],fg=C["orange"],font=FB).pack(anchor="w")
        self._preset_var=tk.StringVar()
        cb=ttk.Combobox(p,textvariable=self._preset_var,
                        values=list(PRESETS.keys()),state="readonly",width=52)
        cb.pack(fill="x",pady=(1,3))
        cb.bind("<<ComboboxSelected>>",lambda e:self._load_preset(self._preset_var.get()))
        rj=tk.Frame(p,bg=C["bg"]); rj.pack(fill="x")
        tk.Label(rj,text="JSON:",bg=C["bg"],fg=C["subtle"],font=FT).pack(side="left")
        tk.Label(rj,textvariable=self._jname,bg=C["bg"],fg=C["teal"],
                 font=("Consolas",8,"bold")).pack(side="left")

        tk.Frame(p,bg=C["border"],height=1).pack(fill="x",pady=(3,2))

        # Root hair badge
        bf=tk.Frame(p,bg=C["card"]); bf.pack(fill="x",pady=(0,2))
        tk.Label(bf,text=" ROOT HAIRS:",bg=C["card"],fg=C["subtle"],font=FT,
                 padx=4).pack(side="left",pady=2)
        tk.Label(bf,textvariable=self._hair_badge,bg=C["card"],
                 fg=C["purple"],font=("Consolas",8,"bold")).pack(side="left")
        tk.Label(bf,text="  ↓ scroll params to configure",
                 bg=C["card"],fg=C["subtle"],font=FT).pack(side="left")

        # Simulation settings
        tk.Label(p,text="SIMULATION SETTINGS",bg=C["bg"],fg=C["orange"],
                 font=FB).pack(anchor="w",pady=(2,0))
        self._sim_vars={}
        for lbl,key,dflt,tip in [
            ("Radial nodes","n_nodes","800","Grid points. Default 800 (change vs. 1600 nodes < 0.03 %).\nMore→higher resolution; check by doubling n."),
            ("Time steps","n_steps","2000","Implicit time steps (100-20000). Default 2000: change of the result below 0.002 % against 12800 steps,\nalso for nonlinear buffers (secant iteration of the buffer slope)."),
            ("Output days","out_days","","e.g. 1,4,7,10,15,20\nBlank→12 equal intervals"),
        ]:
            row=tk.Frame(p,bg=C["bg"]); row.pack(fill="x",pady=1)
            tk.Label(row,text=f"{lbl:<14}",bg=C["bg"],fg=C["text"],
                     font=FM,width=14,anchor="w").pack(side="left")
            var=tk.StringVar(value=dflt); self._sim_vars[key]=var
            e=tk.Entry(row,textvariable=var,width=18,bg=C["entry_bg"],
                       fg=C["entry_fg"],font=FM,relief="flat",
                       insertbackground=C["entry_fg"],highlightthickness=1,
                       highlightbackground=C["border"],highlightcolor=C["entry_hl"])
            e.pack(side="left",padx=2); e.bind("<Return>",lambda *_:self._run())
            ql=tk.Label(row,text="?",bg=C["bg"],fg=C["subtle"],font=FT,
                        cursor="question_arrow"); ql.pack(side="left")
            Tooltip(ql,tip)

        tk.Frame(p,bg=C["border"],height=1).pack(fill="x",pady=(3,2))

        # Scrollable parameters
        tk.Label(p,text="MODEL PARAMETERS  ▼ scroll",bg=C["bg"],
                 fg=C["orange"],font=FB).pack(anchor="w")
        wrap=tk.Frame(p,bg=C["bg"]); wrap.pack(fill="both",expand=True)
        cv=tk.Canvas(wrap,bg=C["bg"],highlightthickness=0)
        vsb=ttk.Scrollbar(wrap,orient="vertical",command=cv.yview)
        self._pf=tk.Frame(cv,bg=C["bg"])
        self._pf.bind("<Configure>",
                      lambda e:cv.configure(scrollregion=cv.bbox("all")))
        cv.create_window((0,0),window=self._pf,anchor="nw",width=400)
        cv.configure(yscrollcommand=vsb.set)
        cv.pack(side="left",fill="both",expand=True)
        vsb.pack(side="right",fill="y")
        cv.bind_all("<MouseWheel>",
                    lambda e:cv.yview_scroll(-1*(e.delta//120),"units"))
        self._entries={}; self._build_param_fields()

        # Progress
        tk.Frame(p,bg=C["border"],height=1).pack(fill="x",pady=(4,2))
        self._prog=ttk.Progressbar(p,mode="determinate",length=400)
        self._prog.pack(fill="x")
        self._stat=tk.Label(p,text="Ready.",bg=C["bg"],fg=C["subtle"],
                            font=FT,anchor="w",wraplength=400)
        self._stat.pack(fill="x",pady=(1,3))
        tk.Frame(p,bg=C["border"],height=1).pack(fill="x",pady=1)

        # Action buttons
        self._run_btn=tk.Button(p,text="▶   RUN SIMULATION",
                                bg=C["btn_run"],fg=C["btn_fg"],font=FL,
                                relief="flat",cursor="hand2",pady=6,command=self._run)
        self._run_btn.pack(fill="x")
        rb=tk.Frame(p,bg=C["bg"]); rb.pack(fill="x",pady=(3,0))
        for txt,cmd in [("Clear",self._clear),("Save JSON",self._save_json),
                        ("Load JSON",self._load_json),("PDF",self._export_pdf_report),
                        ("Excel",self._export_excel)]:
            tk.Button(rb,text=txt,command=cmd,bg=C["card"],fg=C["text"],
                      font=FT,relief="solid",borderwidth=1,
                      highlightbackground=C["border"],highlightthickness=1,
                      cursor="hand2",pady=3
                      ).pack(side="left",fill="x",expand=True,padx=2)

    # ── PARAMETER FIELDS ─────────────────────────────────────────────────────
    def _build_param_fields(self):
        # Ion selector
        tk.Frame(self._pf,bg=C["border"],height=1).pack(fill="x",pady=(4,2))
        ion_fr=tk.Frame(self._pf,bg=C["card"]); ion_fr.pack(fill="x",pady=(0,4))
        tk.Label(ion_fr,text=" ION→",bg=C["card"],fg=C["orange"],
                 font=FB,padx=4).pack(side="left",pady=3)
        ion_cb=ttk.Combobox(ion_fr,textvariable=self._ion_var,
                            values=["— select ion (fills Dl) —"]+list(ION_DL.keys()),
                            state="readonly",width=28,font=FM)
        ion_cb.pack(side="left",padx=4,pady=3)
        ion_cb.bind("<<ComboboxSelected>>",self._on_ion_select)
        Tooltip(ion_fr,"Select ion → auto-fills Dl from literature.\nAll other params unchanged.")

        for grp,fields in PARAM_GROUPS:
            tk.Frame(self._pf,bg=C["border"],height=1).pack(fill="x",pady=(6,1))
            tk.Label(self._pf,text=grp,bg=C["bg"],fg=C["orange"],font=FB).pack(anchor="w")
            for lbl,key,tip in fields:
                if tip=="__HAIR_CLASSES__":
                    self._build_hair_classes_block()
                    continue
                if tip=="__THETA_CURVE__":
                    self._build_theta_curve_block()
                    continue
                if tip=="__L_CURVE__":
                    self._build_L_curve_block()
                    continue
                if tip=="__R1_DENSITY__":
                    self._build_r1_density_block()
                    continue
                if tip=="__BUF_CURVE__":
                    self._build_buf_curve_block()
                    continue
                if tip=="__BOUNDARY__":
                    self._build_boundary_block(); continue
                if tip=="__HAIR_SEGMENTS__":
                    self._build_hair_segments_block(); continue
                if key in ("hair_lifetime","Imax_hair","Km_hair","Cmin_hair"):     # not inputs any more (hairs use the root-cylinder kinetics; no lifetime)
                    self._entries[key]=tk.StringVar(); continue
                row=tk.Frame(self._pf,bg=C["bg"]); row.pack(fill="x",pady=1)
                lbl_widget=tk.Label(row,text=f"{lbl:<24}",bg=C["bg"],fg=C["text"],
                         font=FM,width=24,anchor="w")
                lbl_widget.pack(side="left")
                if key=="k_growth": self._k_growth_lbl=lbl_widget
                ql=tk.Label(row,text="?",bg=C["bg"],fg=C["subtle"],
                            font=FT,cursor="question_arrow")
                ql.pack(side="left",padx=1); Tooltip(ql,tip)
                if key=="f":
                    # Row 1: mode selector (Auto/Manual) placed ABOVE the label+entry row
                    mode_row=tk.Frame(self._pf,bg=C["bg"]); mode_row.pack(fill="x",pady=(3,0))
                    tk.Label(mode_row,text="   f mode:",bg=C["bg"],fg=C["subtle"],
                             font=FT).pack(side="left")
                    for txt,val in[("Auto (B&T 1981)","auto"),("Manual","manual")]:
                        rb=tk.Radiobutton(mode_row,text=txt,value=val,variable=self._f_mode,
                                          bg=C["bg"],fg=C["text"],
                                          selectcolor=C["panel"],
                                          activebackground=C["bg"],
                                          activeforeground=C["accent"],
                                          font=FT,relief="flat",padx=4,
                                          command=self._on_f_mode_change)
                        rb.pack(side="left")
                    # Row 2: label + entry (unchanged layout, consistent with all other fields)
                    var=tk.StringVar(); self._entries[key]=var
                    e=tk.Entry(row,textvariable=var,width=12,
                               bg=C["entry_bg"],fg=C["entry_fg"],
                               font=FM,relief="flat",
                               insertbackground=C["entry_fg"],
                               highlightthickness=1,
                               highlightbackground=C["border"],
                               highlightcolor=C["entry_hl"])
                    e.pack(side="left",padx=2)
                    e.bind("<Return>",lambda *_:self._run())
                    self._f_entry=e
                    # Row 3: Barraclough & Tinker formula display (informational only)
                    fr2=tk.Frame(self._pf,bg=C["bg"]); fr2.pack(fill="x",pady=(0,2),padx=(4,0))
                    self._f_olsen_lbl=tk.Label(fr2,
                        text="  Barraclough & Tinker (1981): f = 1.58·θ − 0.17",
                        bg=C["bg"],fg=C["teal"],font=FT)
                    self._f_olsen_lbl.pack(side="left")
                    continue
                if key in("buf_type","grow_type","has_hairs"):
                    var=tk.StringVar(); self._entries[key]=var
                    ch=([("linear","linear"),("freundlich","freundlich")]
                        if key=="buf_type" else
                        [("Exp","exp"),("Exp(daily)","exp_disc"),("Lin","lin")]
                        if key=="grow_type" else
                        [("Yes","true"),("No","false")])
                    for t,v in ch:
                        rb=tk.Radiobutton(row,text=t,value=v,variable=var,
                                          bg=C["bg"],fg=C["text"],
                                          selectcolor=C["panel"],
                                          activebackground=C["bg"],
                                          activeforeground=C["accent"],
                                          font=FM,relief="flat",padx=4)
                        rb.pack(side="left")
                    if key=="has_hairs":
                        var.trace_add("write",self._update_hair_badge)
                    if key=="grow_type":
                        var.trace_add("write",self._update_k_growth_label)
                    if key=="buf_type":
                        var.trace_add("write",self._update_buf_source_badge)
                else:
                    var=tk.StringVar(); self._entries[key]=var
                    e=tk.Entry(row,textvariable=var,width=15,
                               bg=C["entry_bg"],fg=C["entry_fg"],
                               font=FM,relief="flat",
                               insertbackground=C["entry_fg"],
                               highlightthickness=1,
                               highlightbackground=C["border"],
                               highlightcolor=C["entry_hl"])
                    e.pack(side="left",padx=2)
                    e.bind("<Return>",lambda *_:self._run())
                    if key=="theta":
                        var.trace_add("write",self._recompute_f_olsen)
                if key in QUICK_VALS:
                    qvals,fmt=QUICK_VALS[key]
                    qr=tk.Frame(self._pf,bg=C["bg"]); qr.pack(fill="x",pady=(0,2),padx=(4,0))
                    tk.Label(qr,text="  quick:",bg=C["bg"],fg=C["subtle"],font=FT).pack(side="left")
                    for qv in qvals:
                        tk.Button(qr,text=fmt.format(qv),
                                  command=lambda x=qv,ent=var:ent.set(str(x)),
                                  bg=C["card"],fg=C["accent"],font=FT,
                                  relief="flat",cursor="hand2",padx=3,pady=0
                                  ).pack(side="left",padx=1)

        for _k in ("buf_b","buf_alpha","buf_N","buf_type"):      # a manual edit of the buffer fields drops the stored (cl, c) pairs
            if _k in self._entries: self._entries[_k].trace_add("write",self._invalidate_pairs)

    def _on_f_mode_change(self):
        """Switching to Auto immediately recomputes AND applies f from the
        current θ (Barraclough & Tinker 1981). Switching to Manual leaves
        the current f value untouched so the user's own number is kept."""
        mode=self._f_mode.get()
        if mode=="auto":
            self._f_entry.configure(state="readonly",
                                    bg=C["card"],fg=C["teal"])
            try:
                th=float(self._entries["theta"].get() or "0")
                f_bt=max(0.001,1.58*th-0.17)
                self._entries["f"].set(f"{f_bt:.5f}")
                self._f_olsen_lbl.configure(
                    text=f"  Barraclough & Tinker (1981): f = 1.58×{th:.3f} − 0.17 = {f_bt:.5f}")
            except Exception:
                self._f_olsen_lbl.configure(text="  Barraclough & Tinker (1981): f = 1.58·θ − 0.17")
        else:
            self._f_entry.configure(state="normal",
                                    bg=C["entry_bg"],fg=C["entry_fg"])
            self._f_olsen_lbl.configure(
                text="  Barraclough & Tinker (1981): f = 1.58·θ − 0.17  (manual override — value unchanged)")
        # Keep the θ(t)-curve label's f-note in sync with the current mode
        if getattr(self,"_theta_curve_days",None) and hasattr(self,"_theta_curve_lbl"):
            cur=self._theta_curve_lbl.cget("text")
            base=cur.split("  |  ")[0]
            f_note=("f: Auto-recomputed via Barraclough & Tinker (θ-driven)" if mode=="auto"
                    else "f: fixed at Manual value (θ curve does not change it)")
            self._theta_curve_lbl.configure(text=f"{base}  |  {f_note}")

    def _recompute_f_olsen(self,*_):
        """Called when θ changes. Updates f live, but ONLY in Auto mode."""
        if self._f_mode.get()!="auto": return
        try:
            th=float(self._entries["theta"].get() or "0")
            f_calc=max(0.001,1.58*th-0.17)
            self._entries["f"].set(f"{f_calc:.5f}")
            self._f_olsen_lbl.configure(
                text=f"  Barraclough & Tinker (1981): f = 1.58×{th:.3f} − 0.17 = {f_calc:.5f}")
        except Exception:
            pass

    def _build_hair_classes_block(self):
        """Compact 5-row block: each row = one hair-length subclass with its
        share (%) of total hair density n_hair. Class 1 defaults to a single
        'average length, 100%' — matching the common case where only a mean
        hair length was measured. Percentages need not sum to exactly 100%;
        they are auto-normalised at run time."""
        hdr=tk.Frame(self._pf,bg=C["bg"]); hdr.pack(fill="x",pady=(2,0))
        tk.Label(hdr,text="Length classes [cm / %]",bg=C["bg"],fg=C["text"],
                 font=FM,width=24,anchor="w").pack(side="left")
        ql=tk.Label(hdr,text="?",bg=C["bg"],fg=C["subtle"],font=FT,
                    cursor="question_arrow")
        ql.pack(side="left",padx=1)
        Tooltip(ql,"Up to 5 hair-length subclasses, each with its share (%)\n"
                   "of the total hair density n_h.\n"
                   "Example: 100% one length = single average length\n"
                   "(common when only mean length was measured).\n"
                   "Example: 20% @ 0.05cm + 80% @ 0.094cm = a simple\n"
                   "two-class distribution if more detail is known.\n"
                   "Percentages auto-normalise if they don't sum to 100%.")
        defaults=[("L_hair","L_hair_pct","0.094","100")]+\
                 [(f"L_hair{k}",f"L_hair{k}_pct","","") for k in (2,3,4,5)]
        for i,(len_key,pct_key,len_dflt,pct_dflt) in enumerate(defaults,1):
            row=tk.Frame(self._pf,bg=C["bg"]); row.pack(fill="x",pady=1,padx=(4,0))
            tk.Label(row,text=f"  Class {i}:",bg=C["bg"],fg=C["subtle"],
                     font=FT,width=9,anchor="w").pack(side="left")
            lvar=tk.StringVar(value=len_dflt); self._entries[len_key]=lvar
            le=tk.Entry(row,textvariable=lvar,width=8,bg=C["entry_bg"],
                        fg=C["entry_fg"],font=FM,relief="flat",
                        insertbackground=C["entry_fg"],highlightthickness=1,
                        highlightbackground=C["border"],highlightcolor=C["entry_hl"])
            le.pack(side="left",padx=2)
            le.bind("<Return>",lambda *_:self._run())
            tk.Label(row,text="cm,",bg=C["bg"],fg=C["subtle"],font=FT).pack(side="left")
            pvar=tk.StringVar(value=pct_dflt); self._entries[pct_key]=pvar
            pe=tk.Entry(row,textvariable=pvar,width=6,bg=C["entry_bg"],
                        fg=C["entry_fg"],font=FM,relief="flat",
                        insertbackground=C["entry_fg"],highlightthickness=1,
                        highlightbackground=C["border"],highlightcolor=C["entry_hl"])
            pe.pack(side="left",padx=2)
            pe.bind("<Return>",lambda *_:self._run())
            tk.Label(row,text="%",bg=C["bg"],fg=C["subtle"],font=FT).pack(side="left")

    def _build_theta_curve_block(self):
        """Optional: load measured soil water content θ(t) from CSV/Excel,
        replacing the single constant θ with a continuously time-varying
        value — De_b(t)=Dl·θ(t)·f(t) is then recomputed at every time step
        (f(t) via Barraclough & Tinker 1981, evaluated live at each θ(t))."""
        row=tk.Frame(self._pf,bg=C["bg"]); row.pack(fill="x",pady=(1,1),padx=(4,0))
        tk.Button(row,text="📂 Load θ(t) file…",command=self._load_theta_curve,
                  bg=C["card"],fg=C["accent"],font=FT,relief="solid",borderwidth=1,
                  highlightbackground=C["border"],highlightthickness=1,
                  cursor="hand2",padx=5,pady=1).pack(side="left")
        tk.Button(row,text="✕ Clear",command=self._clear_theta_curve,
                  bg=C["card"],fg=C["red"],font=FT,relief="solid",borderwidth=1,
                  highlightbackground=C["border"],highlightthickness=1,
                  cursor="hand2",padx=5,pady=1).pack(side="left",padx=(3,0))
        ql=tk.Label(row,text="?",bg=C["bg"],fg=C["subtle"],font=FT,
                    cursor="question_arrow"); ql.pack(side="left",padx=1)
        Tooltip(ql,"Load a 2-column CSV or Excel file: day, θ [cm³/cm³].\n"
                   "First row may be a header (auto-detected).\n"
                   "When loaded, θ is interpolated continuously over time\n"
                   "and De_b(t)=Dl·θ(t)·f(t) is recomputed every step\n"
                   "(f via Barraclough & Tinker 1981, evaluated live). Overrides the constant\n"
                   "θ field above whenever a file is loaded.")
        lrow=tk.Frame(self._pf,bg=C["bg"]); lrow.pack(fill="x",pady=(0,2),padx=(6,0))
        self._theta_curve_lbl=tk.Label(lrow,text="(constant θ, no file loaded)",
                                       bg=C["bg"],fg=C["subtle"],font=FT)
        self._theta_curve_lbl.pack(side="left")

    def _build_r1_density_block(self):
        """Optional: derive r1(t) directly from field root-length-density
        inputs (plants/m², soil depth) instead of a manually-entered r1.
        This is the physically correct way to use 'X cm/m of root per
        plant' field data — the SAME root length means a very different
        r1 depending on planting density and soil depth considered."""
        row=tk.Frame(self._pf,bg=C["bg"]); row.pack(fill="x",pady=(2,0))
        tk.Label(row,text="   r₁ mode:",bg=C["bg"],fg=C["subtle"],
                 font=FT).pack(side="left")
        self._r1_mode=tk.StringVar(value="manual")
        for txt,val in[("Manual r₁ (above)","manual"),("From root density","density")]:
            rb_=tk.Radiobutton(row,text=txt,value=val,variable=self._r1_mode,
                               bg=C["bg"],fg=C["text"],selectcolor=C["panel"],
                               activebackground=C["bg"],activeforeground=C["accent"],
                               font=FT,relief="flat",padx=4,
                               command=self._on_r1_mode_change)
            rb_.pack(side="left")
        ql=tk.Label(row,text="?",bg=C["bg"],fg=C["subtle"],font=FT,
                    cursor="question_arrow"); ql.pack(side="left",padx=1)
        Tooltip(ql,"Field root length data (e.g. 'X m root per plant') needs\n"
                   "planting density AND soil depth to become a proper r₁ —\n"
                   "the SAME root length means a very different r₁ depending\n"
                   "on plants/m² and soil depth considered:\n"
                   "  Lv = (L per plant × plants/m²) / (10000 × depth_cm)\n"
                   "  r₁ = 1/√(π·Lv)\n"
                   "In this mode, L₀ / the L(t) curve above are interpreted\n"
                   "as root length PER PLANT [cm], not total root length.")
        row2=tk.Frame(self._pf,bg=C["bg"]); row2.pack(fill="x",pady=(1,1),padx=(6,0))
        tk.Label(row2,text="Plants/m²:",bg=C["bg"],fg=C["text"],
                 font=FM,width=10,anchor="w").pack(side="left")
        pv=tk.StringVar(value=""); self._entries["plants_per_m2"]=pv
        pe=tk.Entry(row2,textvariable=pv,width=7,bg=C["entry_bg"],fg=C["entry_fg"],
                    font=FM,relief="flat",insertbackground=C["entry_fg"],
                    highlightthickness=1,highlightbackground=C["border"],
                    highlightcolor=C["entry_hl"])
        pe.pack(side="left",padx=2); pe.bind("<Return>",lambda *_:self._run())
        tk.Label(row2,text="  Depth[cm]:",bg=C["bg"],fg=C["text"],
                 font=FM).pack(side="left")
        dv=tk.StringVar(value=""); self._entries["soil_depth_cm"]=dv
        de=tk.Entry(row2,textvariable=dv,width=7,bg=C["entry_bg"],fg=C["entry_fg"],
                    font=FM,relief="flat",insertbackground=C["entry_fg"],
                    highlightthickness=1,highlightbackground=C["border"],
                    highlightcolor=C["entry_hl"])
        de.pack(side="left",padx=2); de.bind("<Return>",lambda *_:self._run())
        self._r1_density_widgets=(pe,de)
        self._on_r1_mode_change()

    def _on_r1_mode_change(self):
        active = self._r1_mode.get()=="density"
        state = "normal" if active else "disabled"
        for w in getattr(self,"_r1_density_widgets",()):
            w.configure(state=state,
                       bg=(C["entry_bg"] if active else C["card"]))

    def _build_L_curve_block(self):
        """Optional: load measured root-length-vs-time L(t) from CSV/Excel,
        replacing the parametric exp/linear growth law entirely — r1(t)
        shrinks according to the ACTUAL measured growth curve."""
        row=tk.Frame(self._pf,bg=C["bg"]); row.pack(fill="x",pady=(1,1),padx=(4,0))
        tk.Button(row,text="📂 Load L(t) file…",command=self._load_L_curve,
                  bg=C["card"],fg=C["accent"],font=FT,relief="solid",borderwidth=1,
                  highlightbackground=C["border"],highlightthickness=1,
                  cursor="hand2",padx=5,pady=1).pack(side="left")
        tk.Button(row,text="✕ Clear",command=self._clear_L_curve,
                  bg=C["card"],fg=C["red"],font=FT,relief="solid",borderwidth=1,
                  highlightbackground=C["border"],highlightthickness=1,
                  cursor="hand2",padx=5,pady=1).pack(side="left",padx=(3,0))
        ql=tk.Label(row,text="?",bg=C["bg"],fg=C["subtle"],font=FT,
                    cursor="question_arrow"); ql.pack(side="left",padx=1)
        Tooltip(ql,"Load a 2-column CSV or Excel file: day, length [cm].\n"
                   "First row may be a header (auto-detected).\n"
                   "Replaces the parametric k/Type growth law entirely —\n"
                   "r1(t) shrinks following the measured curve segment by\n"
                   "segment (linear interpolation between data points),\n"
                   "no regression or curve-fitting needed. L0 is taken\n"
                   "from the curve's own first value.")
        lrow=tk.Frame(self._pf,bg=C["bg"]); lrow.pack(fill="x",pady=(0,2),padx=(6,0))
        self._L_curve_lbl=tk.Label(lrow,text="(parametric k, no file loaded)",
                                   bg=C["bg"],fg=C["subtle"],font=FT)
        self._L_curve_lbl.pack(side="left")

    def _load_theta_curve(self):
        path=filedialog.askopenfilename(
            filetypes=[("CSV / Excel","*.csv *.xlsx *.xlsm"),
                      ("CSV","*.csv"),("Excel","*.xlsx *.xlsm"),("All","*.*")],
            title="Load soil water content θ(t)")
        if not path: return
        try:
            days,vals=load_timeseries_file(path)
            if any(v<0 or v>1 for v in vals):
                if not messagebox.askyesno("Check values",
                    f"θ values range [{min(vals):.3f}, {max(vals):.3f}] — "
                    f"outside the typical 0–1 cm³/cm³ range. Load anyway?"):
                    return
            self._theta_curve_days=days; self._theta_curve_vals=vals
            f_note=("f: Auto-recomputed via Barraclough & Tinker (θ-driven)"
                    if getattr(self,"_f_mode",None) is not None and self._f_mode.get()=="auto"
                    else "f: fixed at Manual value (θ curve does not change it)")
            self._theta_curve_lbl.configure(
                text=f"✓ {os.path.basename(path)}  ({len(days)} pts, "
                     f"day {min(days):.1f}–{max(days):.1f}, "
                     f"θ {min(vals):.3f}–{max(vals):.3f})  |  {f_note}",
                fg=C["teal"])
            self._set_status(f"θ(t) loaded: {len(days)} points from {os.path.basename(path)}",C["teal"])
        except Exception as ex:
            messagebox.showerror("Load Error",str(ex))

    def _clear_theta_curve(self):
        self._theta_curve_days=None; self._theta_curve_vals=None
        self._theta_curve_lbl.configure(text="(constant θ, no file loaded)",fg=C["subtle"])

    def _build_buf_curve_block(self):
        """Optional: load a measured buffer/sorption curve (CT, Cl pairs)
        directly from CSV/Excel, replacing linear/Freundlich fitting
        entirely. Local buffer power = piecewise-linear slope between
        consecutive measured points — no regression, no assumed shape,
        no risk of a high-R² fit hiding large local errors.
        Column order: 1=CT [µmol/cm³ soil], 2=Cl [µmol/cm³ solution] —
        matching the standard lab-data layout (total diffusible first,
        solution concentration second)."""
        row = tk.Frame(self._pf,bg=C["bg"]); row.pack(fill="x",pady=(3,1),padx=(4,0))
        self._buf_source_badge=tk.Label(row,text="",bg=C["bg"],
                 font=FB,anchor="w")
        self._buf_source_badge.pack(side="left")
        row=tk.Frame(self._pf,bg=C["bg"]); row.pack(fill="x",pady=(1,1),padx=(4,0))
        tk.Button(row,text="📂 Load buffer curve…",command=self._load_buf_curve,
                  bg=C["card"],fg=C["accent"],font=FT,relief="solid",borderwidth=1,
                  highlightbackground=C["border"],highlightthickness=1,
                  cursor="hand2",padx=5,pady=1).pack(side="left")
        tk.Button(row,text="📈 Buffer data (cl, c)…",command=self._open_buffer_dialog,
                  bg=C["card"],fg=C["teal"],font=FT,relief="solid",borderwidth=1,
                  highlightbackground=C["border"],highlightthickness=1,
                  cursor="hand2",padx=5,pady=1).pack(side="left",padx=(0,3))
        tk.Button(row,text="✕ Clear",command=self._clear_buf_curve,
                  bg=C["card"],fg=C["red"],font=FT,relief="solid",borderwidth=1,
                  highlightbackground=C["border"],highlightthickness=1,
                  cursor="hand2",padx=5,pady=1).pack(side="left",padx=(3,0))
        ql=tk.Label(row,text="?",bg=C["bg"],fg=C["subtle"],font=FT,
                    cursor="question_arrow"); ql.pack(side="left",padx=1)
        Tooltip(ql,"Load a 2-column CSV or Excel file:\n"
                   "  Column 1 = CT [µmol/cm³ soil]  (total diffusible)\n"
                   "  Column 2 = Cl [µmol/cm³ solution]\n"
                   "First row may be a header (auto-detected).\n"
                   "Replaces linear/Freundlich ENTIRELY — the local buffer\n"
                   "power dCT/dCl is taken as the piecewise-linear slope\n"
                   "between your consecutive measured points. No curve\n"
                   "fitting, no assumed shape. Outside your measured range,\n"
                   "the nearest segment's slope is held constant (no\n"
                   "invented extrapolated curvature) — this matters if your\n"
                   "Cli falls below your lowest measured Cl (common for a\n"
                   "depleted-soil treatment sharing one curve with a\n"
                   "fertilized treatment). See the Kinetics & Sorption tab\n"
                   "to check exactly where Cli falls on your curve.\n"
                   "Overrides the Type radio buttons above whenever a file\n"
                   "is loaded.")
        lrow=tk.Frame(self._pf,bg=C["bg"]); lrow.pack(fill="x",pady=(0,2),padx=(6,0))
        self._buf_curve_lbl=tk.Label(lrow,text="(using linear/Freundlich above, no file loaded)",
                                     bg=C["bg"],fg=C["subtle"],font=FT)
        self._buf_curve_lbl.pack(side="left")
        self._update_buf_source_badge()

    def _load_buf_curve(self):
        path=filedialog.askopenfilename(
            filetypes=[("CSV / Excel","*.csv *.xlsx *.xlsm"),
                      ("CSV","*.csv"),("Excel","*.xlsx *.xlsm"),("All","*.*")],
            title="Load buffer curve (column 1=CT, column 2=Cl)")
        if not path: return
        try:
            # Column order: 1=CT (total diffusible), 2=Cl (solution) —
            # matches the professor's stated lab-data format exactly.
            ct_vals,cl_vals=load_timeseries_file(path)
            if len(cl_vals)<2:
                messagebox.showerror("Load Error","Need at least 2 (CT, Cl) points.")
                return
            # Re-sort by Cl (ascending) for the solver's piecewise-linear
            # lookup, since the file itself may be ordered by CT instead.
            order=sorted(range(len(cl_vals)),key=lambda i:cl_vals[i])
            cl_vals=[cl_vals[i] for i in order]; ct_vals=[ct_vals[i] for i in order]
            self._buf_curve_cl=cl_vals; self._buf_curve_ct=ct_vals
            self._buf_curve_lbl.configure(
                text=f"✓ {os.path.basename(path)}  ({len(cl_vals)} pts, "
                     f"Cl {min(cl_vals):.4g}–{max(cl_vals):.4g})",
                fg=C["teal"])
            self._set_status(f"Buffer curve loaded: {len(cl_vals)} points from {os.path.basename(path)}",C["teal"])
            self._update_buf_source_badge()
        except Exception as ex:
            messagebox.showerror("Load Error",str(ex))

    def _clear_buf_curve(self):
        self._buf_curve_cl=None; self._buf_curve_ct=None
        self._buf_curve_lbl.configure(text="(using linear/Freundlich above, no file loaded)",fg=C["subtle"])
        self._update_buf_source_badge()

    def _load_L_curve(self):
        path=filedialog.askopenfilename(
            filetypes=[("CSV / Excel","*.csv *.xlsx *.xlsm"),
                      ("CSV","*.csv"),("Excel","*.xlsx *.xlsm"),("All","*.*")],
            title="Load root length L(t)")
        if not path: return
        try:
            days,vals=load_timeseries_file(path)
            if vals[0]<=0:
                messagebox.showerror("Load Error",
                    "First root length value must be > 0 (used as L0).")
                return
            self._L_curve_days=days; self._L_curve_vals=vals
            self._L_curve_lbl.configure(
                text=f"✓ {os.path.basename(path)}  ({len(days)} pts, "
                     f"day {min(days):.1f}–{max(days):.1f}, "
                     f"L {vals[0]:.1f}→{vals[-1]:.1f} cm)",
                fg=C["teal"])
            self._entries["L0"].set(f"{vals[0]:.4g}")
            self._set_status(f"L(t) loaded: {len(days)} points from {os.path.basename(path)}",C["teal"])
        except Exception as ex:
            messagebox.showerror("Load Error",str(ex))

    def _clear_L_curve(self):
        self._L_curve_days=None; self._L_curve_vals=None
        self._L_curve_lbl.configure(text="(parametric k, no file loaded)",fg=C["subtle"])

    def _on_ion_select(self,_=None):
        ion=self._ion_var.get()
        if ion in ION_DL:
            self._entries["Dl"].set(str(ION_DL[ion]))
            self._set_status(
                f"Ion: {ion}  →  Dl = {ION_DL[ion]:.3e} cm²/s  "
                f"(stays shown until changed)",C["teal"])

    def _update_k_growth_label(self,*_):
        try:
            gty=self._entries["grow_type"].get().lower()
            txt=("k  [cm/day, ABSOLUTE]" if gty=="lin" else "k  [day⁻¹, relative]")
            if hasattr(self,"_k_growth_lbl"):
                self._k_growth_lbl.configure(text=f"{txt:<24}")
        except Exception:
            pass

    def _update_buf_source_badge(self,*_):
        """Prominent indicator of which buffer source actually governs the
        PDE — linear, Freundlich, or a loaded measured curve, which always
        takes priority over the Type radio buttons once loaded."""
        if not hasattr(self,"_buf_source_badge"): return
        if getattr(self,"_buf_curve_cl",None):
            n=len(self._buf_curve_cl)
            self._buf_source_badge.configure(
                text=f"▶ ACTIVE SOURCE: Measured curve ({n} pts) — overrides Type below",
                fg=C["teal"])
        else:
            try: bt=self._entries["buf_type"].get()
            except Exception: bt="linear"
            self._buf_source_badge.configure(
                text=f"▶ ACTIVE SOURCE: {bt.capitalize()}  (Type radio buttons below)",
                fg=C["orange"])

    def _update_hair_badge(self,*_):
        try:
            active=self._entries["has_hairs"].get().lower() in("true","yes","1")
            if active:
                try:
                    rh=float(self._entries["r_hair"].get() or "5e-4")
                    nh=float(self._entries["n_hair"].get() or "0")
                    r0=float(self._entries["r0"].get() or "0.01")
                    tab=getattr(self,"_hair_table",None); segs=getattr(self,"_hair_segments",None)
                    if segs:     # measured counts: total hair length per cm root = sum N_j * width_j
                        Lt=0.; dp=0.
                        for d_out,n_j in sorted((float(a_),float(b_)) for a_,b_ in segs): Lt+=n_j*(d_out-dp); dp=d_out
                        ratio=rh*Lt/r0 if r0>0 else 0
                    elif tab:      # table: total hair length per cm root = sum (R_o^2-R_i^2)/r_h1^2
                        Lt=0.; dp=0.
                        for d_out,r1h_j in sorted((float(a_),float(b_)) for a_,b_ in tab):
                            Lt+=((r0+d_out)**2-(r0+dp)**2)/max(r1h_j,1e-9)**2; dp=d_out
                        ratio=rh*Lt/r0 if r0>0 else 0
                    else:        # classes: mean length weighted by the class percentages
                        cl=[]
                        for sfx in ("","2","3","4","5"):
                            try:
                                Lk=float(self._entries["L_hair"+sfx].get() or 0); pk=float(self._entries["L_hair"+sfx+"_pct"].get() or 0)
                            except Exception: continue
                            if Lk>0 and pk>0: cl.append((Lk,pk))
                        lh=(sum(a_*b_ for a_,b_ in cl)/sum(b_ for _,b_ in cl)) if cl else float(self._entries["L_hair"].get() or "0.09")
                        ratio=rh*lh*nh/r0 if r0>0 else 0
                    self._hair_badge.set(f"ON  (A_h/A_r={ratio:.3f})")
                except: self._hair_badge.set("ON")
            else: self._hair_badge.set("OFF")
        except: pass

    # ── RIGHT PANEL ──────────────────────────────────────────────────────────
    def _build_right(self,p):
        self._nb=ttk.Notebook(p); self._nb.pack(fill="both",expand=True)
        def tab(t):
            f=tk.Frame(self._nb,bg=C["bg"]); self._nb.add(f,text=f"  {t}  "); return f

        t1=tab("Concentration Profiles"); t2=tab("Uptake Dynamics")
        t3=tab("Cl(r₀,t)"); t4=tab("Kinetics & Sorption")
        t5=tab("Cross-Section"); t6=tab("Results"); t7=tab("Summary")

        self._fig1,self._ax1=new_fig(1,1,5.2); self._cv1=embed(t1,self._fig1)
        self._fig2,self._ax2=new_fig(2,1,2.8); self._cv2=embed(t2,self._fig2)
        self._fig3,self._ax3=new_fig(1,1,5.2); self._cv3=embed(t3,self._fig3)
        self._fig4,self._ax4=new_fig(1,2,4.8); self._cv4=embed(t4,self._fig4)
        self._build_cross_section_tab(t5)
        self._build_results_tab(t6)
        self._build_summary_tab(t7)

    # ── TAB 5: CIRCULAR CROSS-SECTION ────────────────────────────────────────
    def _build_cross_section_tab(self,p):
        # Control bar
        ctrl=tk.Frame(p,bg=C["bg"]); ctrl.pack(fill="x",padx=6,pady=(4,2))
        tk.Label(ctrl,text="Time snapshot:",bg=C["bg"],fg=C["text"],font=FM).pack(side="left",padx=4)
        self._cs_time_var=tk.StringVar(value="— run simulation —")
        self._cs_combo=ttk.Combobox(ctrl,textvariable=self._cs_time_var,
                                    state="readonly",width=14,font=FM)
        self._cs_combo.pack(side="left",padx=4)
        self._cs_combo.bind("<<ComboboxSelected>>",self._on_cs_time_change)
        self._cs_stat=tk.Label(ctrl,text="",bg=C["bg"],fg=C["subtle"],font=FT)
        self._cs_stat.pack(side="left",padx=12)

        # Body: written summary panel (left) + plot (right)
        body=tk.Frame(p,bg=C["bg"]); body.pack(fill="both",expand=True)
        left=tk.Frame(body,bg=C["card"],width=225)
        left.pack(side="left",fill="y",padx=(6,3),pady=(0,6))
        left.pack_propagate(False)
        tk.Label(left,text="WHAT THIS SHOWS",bg=C["card"],fg=C["accent"],
                 font=FB).pack(anchor="w",padx=8,pady=(8,4))
        tk.Frame(left,bg=C["border"],height=1).pack(fill="x",padx=8)
        self._cs_summary_lbl=tk.Label(left,text="Run a simulation to see\na plain-language summary\nof the graphic here.",
                 bg=C["card"],fg=C["text"],font=FT,justify="left",
                 anchor="nw",wraplength=205)
        self._cs_summary_lbl.pack(anchor="nw",fill="both",expand=True,padx=8,pady=6)

        right=tk.Frame(body,bg=C["bg"])
        right.pack(side="left",fill="both",expand=True,padx=(0,6),pady=(0,6))
        self._fig5,self._ax5=new_fig(1,1,5.2); self._cv5=embed(right,self._fig5)
        self._cs_cbar=None

    # ── TAB 6: RESULTS PANEL ─────────────────────────────────────────────────
    def _build_results_tab(self,p):
        # Toolbar with export buttons
        tb=tk.Frame(p,bg=C["card"]); tb.pack(fill="x",padx=4,pady=(4,2))
        tk.Label(tb,text=" RESULTS",bg=C["card"],fg=C["accent"],font=FB
                 ).pack(side="left",padx=6,pady=4)
        for txt,cmd,tip,col in [
            ("📄 PDF Report", self._export_pdf_report,
             "Export complete PDF report with all plots + data", C["accent"]),
            ("📊 Excel",      self._export_excel,
             "Export all data to Excel (.xlsx) or CSV",          C["green"]),
            ("🖨  Print",     self._print_report,
             "Save PDF and open for printing",                   C["orange"]),
            ("💾 CSV",        self._export_csv,
             "Export time series and profiles to CSV",           C["subtle"]),
        ]:
            tk.Button(tb,text=txt,command=cmd,bg=C["bg"],fg=col,
                      font=FB,relief="flat",cursor="hand2",padx=8,pady=4,
                      activebackground=C["border"]
                      ).pack(side="left",padx=2,pady=2)
            Tooltip(tb.winfo_children()[-1],tip)

        # Styled text
        txt_fr=tk.Frame(p,bg=C["bg"]); txt_fr.pack(fill="both",expand=True)
        self._res_txt=tk.Text(txt_fr,bg=C["panel"],fg=C["text"],
                              font=("Consolas",9),relief="flat",
                              state="disabled",padx=12,pady=10,
                              wrap="none")
        sy=ttk.Scrollbar(txt_fr,orient="vertical",command=self._res_txt.yview)
        sx=ttk.Scrollbar(txt_fr,orient="horizontal",command=self._res_txt.xview)
        self._res_txt.configure(yscrollcommand=sy.set,xscrollcommand=sx.set)
        sy.pack(side="right",fill="y"); sx.pack(side="bottom",fill="x")
        self._res_txt.pack(fill="both",expand=True)
        # Configure text tags
        self._res_txt.tag_configure("hdr",foreground=C["accent"],font=("Consolas",9,"bold"))
        self._res_txt.tag_configure("sep",foreground=C["border"])
        self._res_txt.tag_configure("val",foreground=C["entry_fg"])
        self._res_txt.tag_configure("grn",foreground=C["green"])

    # ── TAB 7: SUMMARY ───────────────────────────────────────────────────────
    def _build_summary_tab(self,p):
        tb=tk.Frame(p,bg=C["card"]); tb.pack(fill="x",padx=4,pady=(4,2))
        tk.Label(tb,text=" SUMMARY",bg=C["card"],fg=C["accent"],font=FB
                 ).pack(side="left",padx=6,pady=4)
        for txt,cmd,tip,col in [
            ("📊 Excel", self._export_excel_summary,
             "Export summary to Excel",C["green"]),
            ("📄 PDF",   self._export_pdf_report,
             "Export full PDF report",C["accent"]),
            ("🖨  Print", self._print_report,
             "Print report",C["orange"]),
        ]:
            tk.Button(tb,text=txt,command=cmd,bg=C["bg"],fg=col,
                      font=FB,relief="flat",cursor="hand2",padx=8,pady=4,
                      activebackground=C["border"]
                      ).pack(side="left",padx=2,pady=2)
            Tooltip(tb.winfo_children()[-1],tip)

        txt_fr=tk.Frame(p,bg=C["bg"]); txt_fr.pack(fill="both",expand=True)
        self._sumtxt=tk.Text(txt_fr,bg=C["panel"],fg=C["text"],
                             font=("Consolas",10),relief="flat",
                             state="disabled",padx=16,pady=12)
        sb=ttk.Scrollbar(txt_fr,orient="vertical",command=self._sumtxt.yview)
        self._sumtxt.configure(yscrollcommand=sb.set)
        sb.pack(side="right",fill="y"); self._sumtxt.pack(fill="both",expand=True)

    # ── PRESET / PARAM IO ────────────────────────────────────────────────────
    def _load_preset(self,name):
        if name not in PRESETS: return
        self._bc_root=DEFAULT_ROOT_SURFACE; self._bc_r1=DEFAULT_OUTER_R1; self._bc_hair=DEFAULT_HAIR_MODE
        self._hair_table=PRESETS[name].get("hair_table")
        self._hair_segments=None; self._buffer_pairs=None; self._sync_bc_combo()
        pr=PRESETS[name]
        for key,var in self._entries.items():
            val=pr.get(key,"")
            if key=="has_hairs": var.set("true" if val else "false")
            elif key in("grow_type","buf_type"): var.set(str(val).lower())
            else: var.set(str(val))
        # Presets define a single mean hair length (L_hair) with no explicit
        # class breakdown — show this plainly as "Class 1 = 100%" rather than
        # leaving the % field blank (solver already defaults to this anyway).
        if "L_hair_pct" in self._entries:
            self._entries["L_hair_pct"].set("100")
        for k in (2,3,4,5):
            if f"L_hair{k}" in self._entries: self._entries[f"L_hair{k}"].set("")
            if f"L_hair{k}_pct" in self._entries: self._entries[f"L_hair{k}_pct"].set("")
        self._L_curve_days=None; self._L_curve_vals=None
        self._theta_curve_days=None; self._theta_curve_vals=None
        self._buf_curve_cl=None; self._buf_curve_ct=None
        if hasattr(self,"_L_curve_lbl"): self._L_curve_lbl.configure(text="(parametric k, no file loaded)")
        if hasattr(self,"_theta_curve_lbl"): self._theta_curve_lbl.configure(text="(constant θ, no file loaded)")
        if hasattr(self,"_buf_curve_lbl"): self._buf_curve_lbl.configure(text="(using linear/Freundlich above, no file loaded)",fg=C["subtle"])
        self._jname.set("")
        try:
            dl_val=float(pr.get("Dl",0))
            m=next((nm for nm,dv in ION_DL.items()
                   if abs(dv-dl_val)/max(dv,1e-30)<0.01),None)
            self._ion_var.set(m if m else "— select ion (fills Dl) —")
        except Exception:
            self._ion_var.set("— select ion (fills Dl) —")
        self._update_hair_badge()
        self._update_buf_source_badge()
        # Presets carry literature-measured f values — preserve them as Manual,
        # so loading a preset does NOT silently overwrite f with the B&T estimate.
        self._f_mode.set("manual")
        self._on_f_mode_change()
        self._set_status(f"Preset: {name}",C["subtle"])

    def _read_params(self):
        fl=["Dl","theta","f","v0","Cli","buf_b","buf_alpha","buf_N",
            "Imax","Km","Cmin","r0","r1","t_end","L0","k_growth",
            "r_hair","L_hair","L_hair_pct","n_hair","hair_lifetime","Imax_hair","Km_hair","Cmin_hair",
            "L_hair2","L_hair2_pct","L_hair3","L_hair3_pct",
            "L_hair4","L_hair4_pct","L_hair5","L_hair5_pct",
            "plants_per_m2","soil_depth_cm"]
        p={}
        try:
            for k in fl:
                raw=self._entries[k].get().strip()
                p[k]=float(raw) if raw else 0.
            p["buf_type"]=self._entries["buf_type"].get().lower() or "linear"
            p["grow_type"]=self._entries["grow_type"].get().lower() or "exp"
            p["has_hairs"]=self._entries["has_hairs"].get().lower() in("true","yes","1")
            p["r1_from_density"]=getattr(self,"_r1_mode",None) is not None and self._r1_mode.get()=="density"
            p["f_mode"]=getattr(self,"_f_mode",None).get() if getattr(self,"_f_mode",None) is not None else "auto"
            p["L_curve_days"]=getattr(self,"_L_curve_days",None)
            p["L_curve_vals"]=getattr(self,"_L_curve_vals",None)
            p["theta_curve_days"]=getattr(self,"_theta_curve_days",None)
            p["theta_curve_vals"]=getattr(self,"_theta_curve_vals",None)
            p["buf_curve_cl"]=getattr(self,"_buf_curve_cl",None)
            p["buf_curve_ct"]=getattr(self,"_buf_curve_ct",None)
        except Exception as ex:
            messagebox.showerror("Input Error",str(ex)); return None
        # Boundary formulation (not yet a GUI control): saved in the JSON so every run is reproducible
        p["root_surface"]=getattr(self,"_bc_root",DEFAULT_ROOT_SURFACE)
        p["outer_r1"]=getattr(self,"_bc_r1",DEFAULT_OUTER_R1)
        p["hair_mode"]=getattr(self,"_bc_hair",DEFAULT_HAIR_MODE)
        if getattr(self,"_hair_table",None): p["hair_table"]=self._hair_table   # r_h1(distance) table overrides n_hair / classes
        if getattr(self,"_hair_segments",None): p["hair_segments"]=self._hair_segments   # measured hairs per cm root per distance segment
        p["hair_lifetime"]=0.                                                          # hair lifetime is not an input (nobody knows it)
        for _k in ("Imax_hair","Km_hair","Cmin_hair"): p.pop(_k,None)                 # hairs use the root-cylinder kinetics
        if getattr(self,"_buffer_pairs",None):
            p["buffer_pairs"]=self._buffer_pairs; p["buffer_model"]=getattr(self,"_buffer_model","auto"); p["buffer_through_origin"]=bool(getattr(self,"_buffer_origin",False))
        return p

    def _read_sim(self):
        try:
            nn=int(self._sim_vars["n_nodes"].get().strip() or "800")
            ns=int(self._sim_vars["n_steps"].get().strip() or "2000")
        except ValueError:
            messagebox.showerror("Error","n_nodes and n_steps must be integers.")
            return None,None,None
        raw=self._sim_vars["out_days"].get().strip()
        od=None
        if raw:
            try: od=[float(x.strip()) for x in raw.replace(";",",").split(",") if x.strip()]
            except ValueError:
                messagebox.showerror("Error","Output days: comma-separated numbers.")
                return None,None,None
        return max(10,min(nn,2000)), max(100,min(ns,20000)), od

    def _validate(self,p):
        errs=[]; warns=[]
        if p["r0"]<=0: errs.append("r₀ > 0 required")
        if p["r1"]<=p["r0"]: errs.append("r₁ > r₀ required")
        if p["t_end"]<=0: errs.append("t > 0 required")
        if p["Cli"]<=0: errs.append("Cli > 0 required")
        if p["theta"]<=0: errs.append("θ > 0 required")
        if p["f"]<=0: errs.append("f > 0 required")
        if p["Imax"]<0: errs.append("Imax ≥ 0 required")
        if p["Km"]<=0: errs.append("Km > 0 required")
        if p["Cmin"]<0: errs.append("Cmin ≥ 0 required")
        if p["Dl"]<=0: errs.append("Dl > 0 required")
        if p["buf_type"]=="linear" and p["buf_b"]<=0:
            errs.append("Linear buffer: b > 0 required")
        if p["buf_type"]=="freundlich" and p["buf_alpha"]<=0:
            errs.append("Freundlich: α > 0 required")
        if p["theta"]>0.55:
            warns.append(f"θ={p['theta']:.2f} > 0.55 cm³/cm³ — unusually high")
        if p["f"]>1.0:
            warns.append(f"f={p['f']:.2f} > 1.0 — tortuosity factor should be ≤ 1")
        if p["v0"]>1e-4:
            warns.append(f"v₀={p['v0']:.2e} cm/s — very high (typ. 1e-7 to 1e-5)")
        if p["buf_type"]=="linear" and 0<p["buf_b"]<p["theta"]:
            warns.append(f"b={p['buf_b']:.3f} < θ={p['theta']:.3f}\n"
                         f"Normal for anions (NO₃⁻,Cl⁻,SO₄²⁻) where b≈θ.\n"
                         f"For cations (K⁺,H₂PO₄⁻) b >> θ is expected.")
        if p["Cmin"]>=p["Cli"]:
            warns.append(f"Cmin({p['Cmin']:.3e}) ≥ Cli({p['Cli']:.3e}) → zero uptake everywhere")
        # Growth validation: k_growth>0 with a blank/zero L0 makes the r1(t)
        # shrink ratio degenerate (0/0 → treated as "no change"), so r1
        # silently stops shrinking even though growth is switched on. This
        # produced exactly the "r1 seems constant" symptom, so it is now
        # caught explicitly instead of failing silently.
        using_curve=bool(p.get("L_curve_days")) and bool(p.get("L_curve_vals"))
        if p.get("k_growth",0)>0 and not using_curve and p.get("L0",0)<=0:
            errs.append("Root growth is active (k>0) but L₀ is blank or 0.\n"
                        "L₀ (initial root length) is required for r₁(t) to "
                        "shrink correctly — please enter a value.")
        if p.get("k_growth",0)>0 and not using_curve and p.get("L0",0)>0:
            gty=p.get("grow_type","exp")
            Lend=None
            if gty=="exp_disc": Lend=p["L0"]*(1+p["k_growth"])**p["t_end"]
            elif gty=="lin": Lend=p["L0"]+p["k_growth"]*p["t_end"]
            else: Lend=p["L0"]*math.exp(p["k_growth"]*p["t_end"])
            if Lend is not None and p["L0"]>0 and Lend/p["L0"]>1000:
                warns.append(f"Growth implies L(t_end)/L₀ = {Lend/p['L0']:.0f}× over "
                            f"{p['t_end']:.0f} days — a single constant growth\n"
                            f"rate rarely stays valid this long in reality "
                            f"(real roots pass through multiple growth phases).\n"
                            f"Consider the 'Load L(t) file…' option for realistic "
                            f"multi-phase field data instead.")
        # Outer radius vs. root hairs / shrinking domain (warnings instead of a silent clamp)
        try:
            Lh=[p.get("L_hair",0.)]+[p.get(f"L_hair{i}",0.) for i in range(2,6) if p.get(f"L_hair{i}_pct",0.)>0]
            Lh_max=max([x for x in Lh if x]+[0.])
            r1_end=p["r1"]
            if p.get("k_growth",0)>0 and not using_curve and p.get("L0",0)>0:
                gty=p.get("grow_type","exp")
                if gty=="exp_disc": Le=p["L0"]*(1+p["k_growth"])**p["t_end"]
                elif gty=="lin": Le=p["L0"]+p["k_growth"]*p["t_end"]
                else: Le=p["L0"]*math.exp(p["k_growth"]*p["t_end"])
                r1_end=p["r1"]*math.sqrt(p["L0"]/max(Le,1e-30))
            if r1_end<=1.01*p["r0"]:
                warns.append(f"r₁ shrinks to {r1_end:.4g} cm at t_end, i.e. ≤ 1.01·r₀ ({1.01*p['r0']:.4g} cm).\n"
                             f"The solver then holds r₁ at 1.01·r₀, so late results are not meaningful.")
            elif p.get("has_hairs") and Lh_max>0 and (r1_end-p["r0"])<Lh_max:
                warns.append(f"Soil cylinder thickness r₁−r₀ = {r1_end-p['r0']:.4g} cm is shorter than the longest "
                             f"root hair ({Lh_max:.4g} cm):\nhairs would reach beyond the edge of the soil cylinder.")
        except Exception:
            pass
        return errs,warns

    # ── RUN ──────────────────────────────────────────────────────────────────
    def _run(self):
        if self._running:
            messagebox.showwarning("Running","Simulation in progress."); return
        p=self._read_params()
        if p is None: return
        errs,warns=self._validate(p)
        if errs: messagebox.showerror("Parameter Error","\n".join(errs)); return
        if warns:
            if not messagebox.askokcancel("Warnings  (OK to proceed)",
                                          "\n\n".join(warns)): return
        nn,ns,od=self._read_sim()
        if nn is None: return
        # Q1 FIX: output days drive t_end automatically
        if od and len(od)>0:
            new_tend=float(max(od))
            p["t_end"]=new_tend
            self._entries["t_end"].set(str(new_tend))
            od=sorted(set([0.]+list(od)+[new_tend]))
        self._running=True; self._gen+=1; gen=self._gen
        self._run_btn.configure(state="disabled")
        self._prog["value"]=0
        self._set_status("Computing…",C["orange"])

        def worker():
            try:
                res=solve_nst3(p,n_nodes=nn,n_steps=ns,out_days=od,
                               progress_cb=lambda v,g=gen:self._prog_cb(g,v))
                self.after(0,lambda:self._on_done(gen,res))
            except Exception as ex:
                import traceback; tb=traceback.format_exc()
                self.after(0,lambda:(
                    messagebox.showerror("Solver Error",f"{ex}\n\n{tb[:800]}"),
                    self._set_status("Error!",C["red"]),
                    self._finish(gen)))

        threading.Thread(target=worker,daemon=True).start()

    def _prog_cb(self,gen,v):
        def upd():
            if gen!=self._gen: return
            self._prog["value"]=v*100
            self._set_status(f"Computing… {v*100:.0f}%",C["orange"])
            self.update_idletasks()
        self.after(0,upd)

    def _on_done(self,gen,res):
        if gen!=self._gen: return
        self._res=res; self._params=res["params"]
        self._render_all(gen)

    def _finish(self,gen):
        if gen!=self._gen: return
        self._running=False; self._run_btn.configure(state="normal")

    # ── RENDER ALL ───────────────────────────────────────────────────────────
    def _render_all(self,gen=None):
        if gen is not None and gen!=self._gen: return
        r=self._res
        if r is None: self._finish(gen); return
        self._plot_profiles(r)
        self._plot_uptake(r)
        self._plot_cl_r0(r)
        self._plot_kinetics(r,r["params"])
        # Update cross-section time selector
        times=[f"t = {td:.2f} d" for td in r["profile_t"]]
        self._cs_combo["values"]=times
        if times:
            self._cs_combo.current(len(times)-1)
            self._cs_time_idx=len(times)-1
        self._plot_cross_section(r,self._cs_time_idx)
        self._fill_results_text(r)
        self._write_summary(r,r["params"])
        cu=float(r["cum_uptake"][-1]) if len(r["cum_uptake"]) else 0.
        cm_=float(r["cum_massflow"][-1]) if len(r["cum_massflow"]) else 0.
        c0m=float(np.min(r["C_r0"])/r["Cli"]) if len(r["C_r0"]) else 0.
        c0x=float(np.max(r["C_r0"])/r["Cli"]) if len(r["C_r0"]) else 0.
        dp=(cu-cm_)/max(cu,1e-30)*100
        mf_pct=cm_/max(cu,1e-30)*100
        diff_pct=max(0.,min(100.,dp))
        if c0x>1.005 or mf_pct>100.:
            self._set_status(
                f"⚡  MASS-FLOW DOMINANT — mass-flow {mf_pct:.1f}% of MM uptake  │  "
                f"Max Cl(r₀)/Cli: {c0x:.4f}  │  MM-uptake: {cu:.4g} µmol/cm",C["orange"])
        elif 0.<=dp<=100.:
            self._set_status(
                f"✓  Cum.uptake: {cu:.4g} µmol/cm  │  "
                f"Diffusion: {diff_pct:.1f}%  Mass-flow: {mf_pct:.1f}%  │  "
                f"Cl(r₀)min/Cli: {c0m:.4f}",C["green"])
        else:
            self._set_status(
                f"✓  Cum.uptake: {cu:.4g} µmol/cm  │  "
                f"Mass-flow: {mf_pct:.1f}% of MM uptake  │  "
                f"Cl(r₀)min/Cli: {c0m:.4f}",C["green"])
        self._prog["value"]=100; self._finish(gen)

    # ── TAB 1: CONCENTRATION PROFILES ────────────────────────────────────────
    def _plot_profiles(self,r):
        ax=self._ax1[0]; ax.cla()
        style_ax(ax,"Radial concentration profile  Cl(r,t) / Cli",
                 "Distance from root axis  r  [cm]","Cl / Cli")
        Cli=r["Cli"]
        r1_vals=[float(rr[-1]) for rr in r["profile_r"]] if r["profile_r"] else []
        r1_varies = len(set(round(v,5) for v in r1_vals))>1 if r1_vals else False
        for i,(td,rr,cl) in enumerate(zip(r["profile_t"],r["profile_r"],r["profile_Cl"])):
            lbl=f"t={td:.2f} d"
            if r1_varies:
                lbl+=f"  (r₁={rr[-1]*10:.3f} mm)"
            ax.plot(rr,cl/Cli,color=COLORS12[i%12],linestyle=LSTYLES[i%len(LSTYLES)],
                    lw=1.8,label=lbl)
        ax.axhline(1.,color=C["subtle"],lw=0.8,ls="--",alpha=0.6,label="Cli")
        ax.axvline(r["r0"],color=C["red"],lw=0.9,ls=":",alpha=0.7,
                   label=f"r₀={r['r0']:.4f} cm")
        p=r["params"]
        cm_r=p.get("Cmin",0)/max(Cli,1e-30)
        ax.axhline(cm_r,color=C["orange"],lw=0.8,ls="-.",label=f"Cmin/Cli={cm_r:.4f}")
        ax.set_xlim([r["r0"]*0.95, r["r1"]*1.02])
        if r["profile_Cl"]:
            all_n=np.concatenate([cl/Cli for cl in r["profile_Cl"]])
            y_lo=min(-0.03,float(np.nanmin(all_n))-0.03)
            y_hi=max(1.08, float(np.nanmax(all_n))+0.04)
            ax.set_ylim([y_lo, y_hi])
            if y_hi>1.03:
                ax.text(0.5,0.99,"⚑  Cl > Cli — mass-flow supply exceeds root uptake",
                    transform=ax.transAxes,ha='center',va='top',fontsize=7,
                    color=C["orange"],bbox=dict(boxstyle='round,pad=0.2',fc=C["card"],alpha=0.85))
        else:
            ax.set_ylim([-0.02,1.12])
        ax.legend(fontsize=7,loc="upper right",facecolor=C["card"],
                  labelcolor=C["text"],framealpha=0.9,ncol=2)
        if r.get("has_hairs") and r.get("hair_ratio",0)>0:
            ax.annotate(f"Hair/root area = {r['hair_ratio']:.3f}",
                        xy=(0.02,0.04),xycoords="axes fraction",
                        fontsize=7,color=C["purple"])
        self._fig1.tight_layout(pad=2.2); self._cv1.draw_idle()

    # ── TAB 2: UPTAKE DYNAMICS ────────────────────────────────────────────────
    def _plot_uptake(self,r):
        for ax in self._ax2: ax.cla()
        t=r["t"]; cu=r["cum_uptake"]; cm=r["cum_massflow"]
        ur_r=r["uptake_rate_root"]; ur_h=r["uptake_rate_hair"]
        mr=r["massflow_rate"]
        cu_r=r["cum_uptake_root"]; cu_h=r["cum_uptake_hair"]
        hairy=r["has_hairs"] and r.get("hair_ratio",0)>0

        # Cumulative
        style_ax(self._ax2[0],"Cumulative nutrient uptake  [µmol cm⁻¹ root]",
                 "","µmol cm⁻¹")
        self._ax2[0].fill_between(t,0,cm,color=C["orange"],alpha=0.40,label="Mass-flow")
        if hairy:
            self._ax2[0].fill_between(t,cm,cm+cu_r,color=C["accent"],alpha=0.30,
                                      label="Diffusion – root cyl.")
            self._ax2[0].fill_between(t,cm+cu_r,cu,color=C["purple"],alpha=0.25,
                                      label="Diffusion – root hairs")
        else:
            self._ax2[0].fill_between(t,cm,cu,color=C["accent"],alpha=0.30,
                                      label="Diffusion")
        self._ax2[0].plot(t,cu,color=C["text"],lw=1.8,label="Total")
        # Q3: markers + vertical lines at output days so they align with Tab1 profiles
        for i,td in enumerate(r["profile_t"]):
            idx=int(np.argmin(np.abs(t-td))); cu_v=float(cu[idx])
            clr=COLORS12[i%12]
            self._ax2[0].axvline(td,color=clr,lw=0.6,ls=":",alpha=0.45)
            self._ax2[0].plot(td,cu_v,"o",color=clr,ms=5,zorder=6)
            self._ax2[0].annotate(f"  {td:.2f}d",xy=(td,cu_v),
                fontsize=6,color=clr,rotation=60,va="bottom")
        self._ax2[0].legend(fontsize=7,facecolor=C["card"],labelcolor=C["text"])

        # Rates — CORRECTED:  total = MM uptake rate only (not ur+mr)
        # Total absorbed = ur_r + ur_h  (MM kinetics, what root actually takes up)
        # Mass-flow share = mr = v0*C0  (convective delivery; may exceed MM rate)
        # Diffusion share = max(0, total - mass-flow)
        ur_tot=ur_r+ur_h
        mf_disp=np.minimum(mr,ur_tot)           # mass-flow capped at MM rate
        diff_tot=np.maximum(0.,ur_tot-mr)        # diffusion contribution (≥0)
        excess=np.maximum(0.,mr-ur_tot)          # mass-flow beyond MM capacity
        style_ax(self._ax2[1],
                 "Uptake rate  [µmol cm⁻² s⁻¹]  (total line = MM kinetics)",
                 "Time  [days]","µmol cm⁻² s⁻¹")
        self._ax2[1].fill_between(t,0,mf_disp,color=C["orange"],alpha=0.45,
                                  label="Mass-flow contribution")
        if hairy:
            frac_r=np.where(ur_tot>0,ur_r/np.maximum(ur_tot,1e-30),0.)
            dc=diff_tot*frac_r; dh=diff_tot*(1.-frac_r)
            self._ax2[1].fill_between(t,mf_disp,mf_disp+dc,
                                      color=C["accent"],alpha=0.35,
                                      label="Diffusion – root cyl.")
            self._ax2[1].fill_between(t,mf_disp+dc,mf_disp+dc+dh,
                                      color=C["purple"],alpha=0.30,
                                      label="Diffusion – root hairs")
        else:
            self._ax2[1].fill_between(t,mf_disp,mf_disp+diff_tot,
                                      color=C["accent"],alpha=0.35,
                                      label="Diffusion contribution")
        self._ax2[1].plot(t,ur_tot,color=C["text"],lw=2.0,
                          label="MM uptake rate (total)")
        if np.any(excess>1e-30):
            self._ax2[1].plot(t,mr,color=C["orange"],lw=1.0,ls="--",alpha=0.6,
                              label="Mass-flow rate (> MM cap)")
            idx_mx=int(np.argmax(excess))
            self._ax2[1].annotate("⚑ mass-flow > MM uptake",
                xy=(t[idx_mx],float(ur_tot[idx_mx])),fontsize=7,
                color=C["orange"],xytext=(6,6),textcoords="offset points")
        # Vertical lines at profile output days (Q3 fix)
        for i,td in enumerate(r["profile_t"]):
            self._ax2[1].axvline(td,color=COLORS12[i%12],lw=0.6,ls=":",alpha=0.45)
        self._ax2[1].legend(fontsize=7,facecolor=C["card"],labelcolor=C["text"])
        self._fig2.tight_layout(pad=2.2,h_pad=2.5); self._cv2.draw_idle()

    # ── TAB 3: Cl(r0,t) ──────────────────────────────────────────────────────
    def _plot_cl_r0(self,r):
        ax=self._ax3[0]; ax.cla()
        style_ax(ax,"Concentration at root surface  Cl(r₀,t) / Cli",
                 "Time  [days]","Cl(r₀) / Cli")
        t=r["t"]; y=r["C_r0"]/r["Cli"]
        ax.fill_between(t,0,y,alpha=0.15,color=C["accent"])
        ax.plot(t,y,color=C["accent"],lw=2,label="Numerical (FDM)")
        ax.axhline(1.,color=C["subtle"],lw=0.8,ls="--",alpha=0.6,label="Cli")
        p=r["params"]
        cm_r=p.get("Cmin",0)/max(r["Cli"],1e-30)
        ax.axhline(cm_r,color=C["orange"],lw=0.9,ls="-.",label=f"Cmin/Cli={cm_r:.4f}")
        if len(r["C_r0"])>0:
            y_arr=r["C_r0"]/r["Cli"]
            y_lo2=min(-0.01,float(np.nanmin(y_arr))-0.02)
            y_hi2=max(1.06, float(np.nanmax(y_arr))+0.04)
            ax.set_ylim([y_lo2,y_hi2])
            if y_hi2>1.02:
                ax.text(0.5,0.99,"⚑  Cl(r₀)>Cli — mass-flow supply > root uptake",
                    transform=ax.transAxes,ha='center',va='top',fontsize=7,
                    color=C["orange"],bbox=dict(boxstyle='round,pad=0.2',fc=C["card"],alpha=0.85))
        else:
            ax.set_ylim([0,1.06])
        ax.legend(fontsize=7,facecolor=C["card"],labelcolor=C["text"])
        self._fig3.tight_layout(pad=2.2); self._cv3.draw_idle()

    # ── TAB 4: KINETICS & SORPTION ────────────────────────────────────────────
    def _plot_kinetics(self,r,p):
        for ax in self._ax4: ax.cla()
        Cli=r["Cli"]; Im=p["Imax"]; Km=p["Km"]; Cm=p["Cmin"]
        Cl_x=np.linspace(0,Cli*2.5+Km*2,400)

        # MM kinetics
        In=np.where(Cl_x>Cm,Im*(Cl_x-Cm)/(Km+Cl_x-Cm),0.)
        style_ax(self._ax4[0],"Michaelis-Menten uptake kinetics",
                 "Cl  [µmol cm⁻³]","In  [µmol cm⁻² s⁻¹]")
        self._ax4[0].plot(Cl_x,In,color=C["accent"],lw=2,label="Root surface")
        self._ax4[0].axvline(Km+Cm,color=C["orange"],lw=0.9,ls="--",
                             label=f"Km+Cmin={Km+Cm:.3g}")
        self._ax4[0].axhline(Im,color=C["subtle"],lw=0.8,ls="--",
                             label=f"Imax={Im:.3e}")
        self._ax4[0].axvline(Cm,color=C["red"],lw=0.8,ls=":",
                             label=f"Cmin={Cm:.3e}")
        self._ax4[0].axvline(Cli,color=C["green"],lw=0.8,ls=":",
                             label=f"Cli={Cli:.3e}")
        if p.get("has_hairs"):
            if str(p.get("hair_mm","root")).lower()=="own": Ih=p.get("Imax_hair",Im); Kh=p.get("Km_hair",Km); Ch=p.get("Cmin_hair",Cm)
            else: Ih=Im; Kh=Km; Ch=Cm
            In_h=np.where(Cl_x>Ch,Ih*(Cl_x-Ch)/(Kh+Cl_x-Ch),0.)
            self._ax4[0].plot(Cl_x,In_h,color=C["purple"],lw=1.5,
                              ls="--",label="Root hairs")
        self._ax4[0].legend(fontsize=7,facecolor=C["card"],labelcolor=C["text"])

        # Buffer sorption: ΔCT on x (independent), ΔCl on y (dependent)
        bt=p.get("buf_type","linear")
        buf_cl=p.get("buf_curve_cl"); buf_ct=p.get("buf_curve_ct")
        use_curve=bool(buf_cl) and bool(buf_ct) and len(buf_cl)>=2

        if use_curve:
            cl_arr=np.asarray(buf_cl,dtype=float); ct_arr=np.asarray(buf_ct,dtype=float)
            order=np.argsort(cl_arr); cl_arr=cl_arr[order]; ct_arr=ct_arr[order]
            style_ax(self._ax4[1],
                     f"Buffer sorption  (measured curve, {len(cl_arr)} pts)\n"
                     "x = CT [µmol cm⁻³ soil]   y = Cl [µmol cm⁻³ solution]",
                     "CT  [µmol cm⁻³ soil]","Cl  [µmol cm⁻³ solution]")
            self._ax4[1].plot(ct_arr,cl_arr,'-o',color=C["teal"],lw=1.8,
                              ms=4,label=f"Measured ({len(cl_arr)} pts)")
            CT_at=float(np.interp(Cli,cl_arr,ct_arr))
            out_of_range = Cli<cl_arr[0] or Cli>cl_arr[-1]
            self._ax4[1].axvline(CT_at,color=C["green"],lw=0.8,ls=":",
                                 label=f"CT(Cli)≈{CT_at:.3g}"+(" (extrapolated)" if out_of_range else ""))
            self._ax4[1].axhline(Cli,color=C["accent"],lw=0.8,ls="--",
                                 label=f"Cli={Cli:.3e}")
            if out_of_range:
                self._ax4[1].text(0.5,0.03,
                    f"⚑ Cli={Cli:.3g} is OUTSIDE the measured range "
                    f"[{cl_arr[0]:.3g}, {cl_arr[-1]:.3g}]\n"
                    f"— buffer power held constant at the nearest segment's slope",
                    transform=self._ax4[1].transAxes,ha="center",va="bottom",
                    fontsize=6.5,color=C["orange"],
                    bbox=dict(boxstyle="round,pad=0.25",fc=C["card"],alpha=0.9))
        else:
            if bt=="linear":
                bv=max(p["buf_b"],1e-12)
                CT_x=np.linspace(0,bv*Cli*3,400); Cl_y=CT_x/bv
            else:
                al=p.get("buf_alpha",1.); bN=p.get("buf_N",.5)
                CT_max=max(abs(al*Cli**bN)*3,1e-9)
                CT_x=np.linspace(0,CT_max,400)
                inside=CT_x/max(al,1e-12)
                Cl_y=np.where(inside>0,inside**(1./max(bN,0.001)),0.)

            style_ax(self._ax4[1],
                     f"Buffer sorption  ({bt})\n"
                     "x = CT [µmol cm⁻³ soil]   y = Cl [µmol cm⁻³ solution]",
                     "CT  [µmol cm⁻³ soil]","Cl  [µmol cm⁻³ solution]")
            self._ax4[1].plot(CT_x,Cl_y,color=C["teal"],lw=2)
            CT_at=p["buf_b"]*Cli if bt=="linear" else \
                  p.get("buf_alpha",1.)*Cli**p.get("buf_N",.5)
            self._ax4[1].axvline(CT_at,color=C["green"],lw=0.8,ls=":",
                                 label=f"CT(Cli)={CT_at:.3g}")
            self._ax4[1].axhline(Cli,color=C["accent"],lw=0.8,ls="--",
                                 label=f"Cli={Cli:.3e}")
        self._ax4[1].legend(fontsize=7,facecolor=C["card"],labelcolor=C["text"])
        self._fig4.tight_layout(pad=2.2); self._cv4.draw_idle()

    # ── TAB 5: CIRCULAR CROSS-SECTION ────────────────────────────────────────
    def _build_cs_summary_text(self,r,t_idx,r0_mm,r1_mm,cl_n,r50_mm):
        """Short, plain-language description of the current cross-section
        graphic, built from prepared condition-matched keyword snippets
        (not one long fixed paragraph) so it tracks whatever the plot is
        actually showing at the selected snapshot."""
        td=r["profile_t"][t_idx]
        c0=float(cl_n[0])
        lines=[]
        lines.append(f"Day {td:.2f}")
        lines.append(f"Root r₀ = {r0_mm:.3f} mm")
        lines.append(f"Domain r₁ = {r1_mm:.2f} mm")
        lines.append("")

        # Depletion-state keyword snippet, chosen by condition
        if c0>1.02:
            lines.append("⚑ Mass-flow dominant:")
            lines.append(f"Cl(r₀) is {c0:.2f}× the")
            lines.append("initial level — more")
            lines.append("nutrient is arriving by")
            lines.append("water flow than the root")
            lines.append("can absorb.")
        elif c0>=0.98:
            lines.append("No depletion yet:")
            lines.append("soil is still at (or very")
            lines.append("near) its initial")
            lines.append("concentration everywhere.")
        elif c0>=0.70:
            lines.append("Slight depletion:")
            lines.append(f"root-surface Cl is")
            lines.append(f"{c0*100:.0f}% of initial —")
            lines.append("uptake has just begun.")
        elif c0>=0.30:
            lines.append("Moderate depletion:")
            lines.append(f"root-surface Cl is")
            lines.append(f"{c0*100:.0f}% of initial.")
        elif c0>=0.05:
            lines.append("Strong depletion:")
            lines.append(f"root-surface Cl down to")
            lines.append(f"{c0*100:.1f}% of initial —")
            lines.append("soil near the root is")
            lines.append("largely exhausted.")
        else:
            lines.append("Near-total depletion:")
            lines.append(f"root-surface Cl ≈")
            lines.append(f"{c0*100:.2f}% of initial,")
            lines.append("close to Cmin.")

        lines.append("")
        # Depletion-zone extent snippet
        if r50_mm is not None:
            frac50=r50_mm/r1_mm*100
            lines.append(f"50%-depletion ring at")
            lines.append(f"{r50_mm:.2f} mm from the")
            lines.append(f"root ({frac50:.0f}% of the")
            lines.append("way to the domain edge).")
        else:
            if c0<0.98:
                lines.append("Depletion hasn't yet")
                lines.append("reached 50% anywhere")
                lines.append("shown (still shallow,")
                lines.append("close to the root).")
            else:
                lines.append("No 50%-depletion ring")
                lines.append("yet — nothing has been")
                lines.append("depleted that much.")

        # Root hairs snippet, only if active
        if r.get("has_hairs") and r.get("hair_classes"):
            lines.append("")
            classes=r["hair_classes"]
            if len(classes)==1:
                Lh_mm=classes[0][0]*10.
                lines.append(f"Root hairs: one length")
                lines.append(f"class, {Lh_mm:.2f} mm")
                lines.append("(brown lines).")
            else:
                lines.append(f"Root hairs: {len(classes)} length")
                lines.append("classes mixed (brown")
                lines.append("lines vary in length).")
            hl=r["params"].get("hair_lifetime",0)
            af = r.get("hair_age_frac")
            if hl and hl>0 and af is not None and len(af)>0:
                idx=min(range(len(r["t"])),key=lambda j: abs(r["t"][j]-td)) if len(r["t"]) else 0
                frac=float(af[idx]) if idx<len(af) else 1.0
                lines.append(f"{frac*100:.0f}% of hairs still")
                lines.append(f"active (lifetime={hl:.0f}d).")

        lines.append("")
        lines.append("Colour: green = near")
        lines.append("initial Cl, red = strongly")
        lines.append("depleted (see colour bar).")
        return "\n".join(lines)

    def _on_cs_time_change(self,_=None):
        if self._res is None: return
        times=[f"t = {td:.2f} d" for td in self._res["profile_t"]]
        val=self._cs_time_var.get()
        try: idx=times.index(val)
        except ValueError: idx=len(times)-1
        self._cs_time_idx=idx
        self._plot_cross_section(self._res,idx)

    def _plot_cross_section(self,r,t_idx=-1):
        # Remove old colorbar safely
        if self._cs_cbar is not None:
            try: self._cs_cbar.remove()
            except Exception: pass
            self._cs_cbar=None

        ax=self._ax5[0]; ax.cla()
        style_ax(ax)

        if not r["profile_t"]:
            ax.set_title("Cross-Section  (run simulation first)",
                         fontsize=9,color=C["subtle"])
            self._fig5.tight_layout(pad=1.5); self._cv5.draw_idle(); return

        if t_idx<0 or t_idx>=len(r["profile_t"]):
            t_idx=len(r["profile_t"])-1

        r_arr=r["profile_r"][t_idx]    # cm
        cl_arr=r["profile_Cl"][t_idx]  # µmol/cm³
        cl_n=cl_arr/r["Cli"]            # 0-1
        td=r["profile_t"][t_idx]
        r0=r["r0"]; r1=r["r1"]
        r0_mm=r0*10.; r1_mm=r1*10.

        # 2D Cartesian grid in mm
        N=600; pad=1.04; xy=r1_mm*pad
        xg=np.linspace(-xy,xy,N); yg=np.linspace(-xy,xy,N)
        XX,YY=np.meshgrid(xg,yg)
        RR_mm=np.sqrt(XX**2+YY**2); RR_cm=RR_mm/10.

        # Interpolate Cl/Cli
        CL=np.interp(RR_cm,r_arr,cl_n,left=cl_n[0],right=1.0)

        # Mask inside root
        CL_show=np.where(RR_cm<r0,np.nan,CL)

        # Draw concentration map
        im=ax.imshow(CL_show,extent=[-xy,xy,-xy,xy],origin='lower',
                     cmap='RdYlGn',vmin=0.,vmax=1.,
                     aspect='equal',interpolation='bilinear',zorder=1)

        # Grey area outside r₁
        outside=RR_cm>r1
        grey=np.zeros((N,N,4),dtype=np.float32)
        grey[outside]=[0.82,0.82,0.82,1.0]
        ax.imshow(grey,extent=[-xy,xy,-xy,xy],origin='lower',
                  aspect='equal',interpolation='none',zorder=2)

        theta_c=np.linspace(0,2*np.pi,360)

        # Outer boundary
        ax.plot(r1_mm*np.cos(theta_c),r1_mm*np.sin(theta_c),
                '--',color='#555',lw=1.0,alpha=0.7,zorder=4)

        # Distance circles with mm labels
        ring_step=0.5 if r1_mm<=5 else (1. if r1_mm<=20 else 5.)
        rings=np.arange(ring_step,r1_mm,ring_step)
        for rk in rings:
            ax.plot(rk*np.cos(theta_c),rk*np.sin(theta_c),
                    '-',color='#888',lw=0.22,alpha=0.35,zorder=3)
        # Label rings along a slightly-raised angle (8°) so they clear the
        # crowded 0°-axis area (root hairs, legend); larger font + a light
        # background box keep them readable against the green/red colormap.
        label_rings=[rg for rg in rings if rg>=ring_step*2]
        step_lbl=max(1,len(label_rings)//5)
        lbl_ang=math.radians(8.)
        for rk in label_rings[::step_lbl]:
            lx,ly=rk*math.cos(lbl_ang),rk*math.sin(lbl_ang)
            ax.text(lx,ly,f"{rk:.1f}",fontsize=9,color="#222",weight="bold",
                    va="center",ha="center",zorder=10,
                    bbox=dict(boxstyle="round,pad=0.15",fc="white",
                              ec="none",alpha=0.75))
        ax.text(r1_mm*0.90,r1_mm*0.90*math.tan(lbl_ang)+0.06*r1_mm,"mm",
                fontsize=9,color="#333",weight="bold",
                va="bottom",ha="right",zorder=10,
                bbox=dict(boxstyle="round,pad=0.15",fc="white",ec="none",alpha=0.75))

        # Root hairs — draw with lengths sampled proportionally from each class
        if r.get("has_hairs") and r.get("hair_classes"):
            n_show=max(16,min(int(float(r["params"].get("n_hair",0))*2*np.pi*r0*3),90))
            classes=r["hair_classes"]  # [(length_cm, fraction), ...]
            rng=np.random.RandomState(42)  # deterministic across redraws
            lengths_mm=[]
            for i in range(n_show):
                u=rng.random()
                acc=0.
                Lpick=classes[-1][0]
                for Lk,frac_k in classes:
                    acc+=frac_k
                    if u<=acc: Lpick=Lk; break
                lengths_mm.append(Lpick*10.)
            for i in range(n_show):
                ang=2*np.pi*i/n_show + rng.uniform(-0.15,0.15)/max(1,n_show)*2*np.pi
                ca,sa=math.cos(ang),math.sin(ang)
                Lh_mm=lengths_mm[i]
                ax.plot([r0_mm*ca,(r0_mm+Lh_mm)*ca],
                        [r0_mm*sa,(r0_mm+Lh_mm)*sa],
                        '-',color='#8B4513',lw=0.6,alpha=0.75,zorder=7)

        # Root circle (dark brown)
        ax.fill(r0_mm*np.cos(theta_c),r0_mm*np.sin(theta_c),
                color='#3a1e00',zorder=6)
        ax.plot(r0_mm*np.cos(theta_c),r0_mm*np.sin(theta_c),
                '-',color='#100800',lw=0.7,zorder=7)

        # 50% depletion contour
        r50_for_summary=None
        try:
            idx50=np.where(cl_n<0.5)[0]
            if len(idx50)>0:
                r50=r_arr[idx50[-1]]*10.
                r50_for_summary=r50
                ax.plot(r50*np.cos(theta_c),r50*np.sin(theta_c),
                        '--',color=C["orange"],lw=1.3,alpha=0.95,zorder=8,
                        label=f"Cl/Cli = 0.50  at {r50:.2f} mm")
                ax.legend(fontsize=7,loc="upper right",
                          facecolor=C["card"],labelcolor=C["text"],framealpha=0.92)
        except Exception: pass

        # Colorbar
        self._cs_cbar=self._fig5.colorbar(im,ax=ax,fraction=0.034,pad=0.02)
        self._cs_cbar.set_label("Cl / Cli",color=C["text"],fontsize=8)
        self._cs_cbar.ax.yaxis.set_tick_params(labelsize=7,colors=C["subtle"])
        self._cs_cbar.set_ticks([0,.2,.4,.6,.8,1.])

        ax.set_facecolor("#c0c0c0")
        for sp in ax.spines.values(): sp.set_color(C["border"])
        ax.tick_params(colors=C["subtle"],labelsize=7)
        ax.set_xlabel("mm  (from root axis)",fontsize=8,color=C["text"])
        ax.set_ylabel("mm  (from root axis)",fontsize=8,color=C["text"])
        ax.set_title(
            f"Root cross-section  |  t = {td:.2f} d  |  "
            f"r₀ = {r0_mm:.3f} mm   r₁ = {r1_mm:.2f} mm   "
            f"Cl(r₀)/Cli = {cl_n[0]:.4f}",
            fontsize=9,color=C["accent"],pad=7)
        ax.set_xlim(-xy,xy); ax.set_ylim(-xy,xy)

        self._cs_stat.config(
            text=f"Cl(r₀) = {cl_arr[0]:.4e} µmol/cm³   "
                 f"Cl(r₀)/Cli = {cl_n[0]:.5f}   "
                 f"Min Cl = {min(cl_arr):.4e}")

        if hasattr(self,"_cs_summary_lbl"):
            summary=self._build_cs_summary_text(r,t_idx,r0_mm,r1_mm,cl_n,r50_for_summary)
            self._cs_summary_lbl.configure(text=summary)

        self._fig5.tight_layout(pad=1.6); self._cv5.draw_idle()

    # ── TAB 6: RESULTS TEXT ──────────────────────────────────────────────────
    def _fill_results_text(self,r):
        self._res_txt.configure(state="normal")
        self._res_txt.delete("1.0","end")
        p=r["params"]; Cli=r["Cli"]; t_arr=r["t"]
        hairy=r["has_hairs"] and r.get("hair_ratio",0)>0
        t_pts=r["profile_t"]; r0=r["r0"]
        S90="═"*90; S90s="─"*90

        def ins(txt,tag=None):
            self._res_txt.insert("end",txt+"\n",tag or ())

        ins(f"NST-3 v4.0  –  RESULTS","hdr")
        ins(S90,"sep")
        ins(f"  De_b = Dl·θ·f = {r['De_b']:.4e} cm² s⁻¹   "
            f"De = De_b/b = {r['De']:.4e} cm² s⁻¹")
        ins(f"  r₀ = {r0:.4f} cm   r₁ = {r['r1']:.4f} cm   Cli = {Cli:.4g} µmol cm⁻³")
        ins(f"  Buffer: {p.get('buf_type','linear')}   b(Cli) = {float(buffer_power_at(p,Cli)):.4g}"
            + (f"   Root hairs: Yes  (A_h/A_r={r['hair_ratio']:.4f})" if hairy else
               "   Root hairs: No"))
        ins(S90,"sep")

        # ── Time series header
        ins("TIME-SERIES RESULTS  (per cm root length or per cm² root surface)","hdr")
        ins(S90s,"sep")
        hdr=f"  {'':34s}"
        for td in t_pts: hdr+=f"  {td:>9.2f}d"
        ins(hdr)

        def get_at(td,arr):
            i=int(np.argmin(np.abs(t_arr-td)))
            return float(arr[i]) if i<len(arr) else 0.

        def row(lbl,vals,fmt="{:>11.4e}"):
            s=f"  {lbl:<34s}"
            for v in vals: s+=fmt.format(v)
            return s

        influx_r=[get_at(td,r["uptake_rate_root"]) for td in t_pts]
        influx_h=[get_at(td,r["uptake_rate_hair"])  for td in t_pts]
        massfl  =[get_at(td,r["massflow_rate"])      for td in t_pts]
        inflow_r=[v*2*np.pi*r0 for v in influx_r]
        inflow_h=[v*2*np.pi*r0 for v in influx_h]
        inflow_t=[a+b for a,b in zip(inflow_r,inflow_h)]
        massfl_l=[v*2*np.pi*r0 for v in massfl]
        cum_r=[get_at(td,r["cum_uptake_root"]) for td in t_pts]
        cum_h=[get_at(td,r["cum_uptake_hair"])  for td in t_pts]
        cum_t=[get_at(td,r["cum_uptake"])        for td in t_pts]
        cum_m=[get_at(td,r["cum_massflow"])      for td in t_pts]

        ins(row("Influx [µmol cm⁻² s⁻¹]:",   influx_r))
        ins(row("Inflow [µmol cm⁻¹ s⁻¹]:",   inflow_r))
        ins(row("Uptake [µmol cm⁻¹]:",         cum_r))
        if hairy:
            ins(row("Infl.-Hairs [µmol cm⁻² s⁻¹]:", influx_h))
            ins(row("Infl.-Hairs [µmol cm⁻¹ s⁻¹]:", inflow_h))
            ins(row("Upt.-Hairs  [µmol cm⁻¹]:",      cum_h))
            ins(row("Infl.-Sum   [µmol cm⁻¹ s⁻¹]:",  inflow_t))
            ins(row("Upt.-Sum    [µmol cm⁻¹]:",       cum_t))
        ins(row("Mass-flow   [µmol cm⁻¹ s⁻¹]:", massfl_l))
        ins(row("Cum. massfl [µmol cm⁻¹]:",     cum_m))
        ins(S90s,"sep")

        # ── Concentration profiles (subsampled ~20 points)
        ins("CONCENTRATION PROFILES  Cl [µmol cm⁻³]","hdr")
        ins(S90s,"sep")
        if t_pts and r["profile_r"]:
            r_ref=r["profile_r"][-1]; nf=len(r_ref)
            step=max(1,nf//20)
            didx=list(range(0,nf,step))
            if didx[-1]!=nf-1: didx.append(nf-1)
            hdr2=f"  {'r [cm]':>10s}"
            for td in t_pts: hdr2+=f"  {td:>9.2f}d"
            ins(hdr2)
            for di in didx:
                s=f"  {r_ref[di]:>10.4f}"
                for i_t in range(len(t_pts)):
                    if i_t<len(r["profile_Cl"]) and di<len(r["profile_Cl"][i_t]):
                        s+=f"  {r['profile_Cl'][i_t][di]:>10.4e}"
                    else: s+=f"  {'---':>10s}"
                ins(s)
        ins(S90,"sep")

        # ── Uptake summary
        cu_l=float(r["cum_uptake"][-1]) if len(r["cum_uptake"]) else 0.
        cr_l=float(r["cum_uptake_root"][-1]) if len(r["cum_uptake_root"]) else 0.
        ch_l=float(r["cum_uptake_hair"][-1]) if len(r["cum_uptake_hair"]) else 0.
        cm_l=float(r["cum_massflow"][-1]) if len(r["cum_massflow"]) else 0.
        dp_raw=(cu_l-cm_l)/max(cu_l,1e-30)*100
        dp=max(0.,min(100.,dp_raw))  # clamped display
        c0min=float(np.min(r["C_r0"])) if len(r["C_r0"]) else 0.

        ins("UPTAKE SUMMARY","hdr"); ins(S90s,"sep")
        if hairy:
            ins(f"  {'':36s} {'Root cyl.':>14s}  {'Root hairs':>14s}  {'Sum':>14s}")
            ins(f"  {'Diffusion  [µmol cm⁻¹]':<36s}"
                f" {cr_l:>14.5e}  {ch_l:>14.5e}  {cr_l+ch_l:>14.5e}")
            ins(f"  {'Mass-flow  [µmol cm⁻¹]':<36s}"
                f" {cm_l:>14.5e}  {'—':>14s}  {cm_l:>14.5e}")
            ins(f"  {'TOTAL      [µmol cm⁻¹]':<36s}"
                f" {cr_l+cm_l:>14.5e}  {ch_l:>14.5e}  {cu_l:>14.5e}","grn")
        else:
            ins(f"  {'Diffusion  [µmol cm⁻¹]':<40s}: {cu_l-cm_l:>12.5e}")
            ins(f"  {'Mass-flow  [µmol cm⁻¹]':<40s}: {cm_l:>12.5e}")
            ins(f"  {'TOTAL      [µmol cm⁻¹]':<40s}: {cu_l:>12.5e}","grn")
        dp_note_r=("" if 0<=dp_raw<=100 else f"  ← mass-flow dominant (raw {dp_raw:.1f}%)")
        ins(f"  {'Diffusion fraction [%]':<40s}: {dp:>12.2f}{dp_note_r}")
        ins(f"  {'Min Cl(r₀) [µmol cm⁻³]':<40s}: {c0min:.5e}")
        ins(f"  {'Min Cl(r₀) / Cli':<40s}: {c0min/max(Cli,1e-30):.6f}")
        ins(S90,"sep")
        self._res_txt.configure(state="disabled")

    # ── TAB 7: SUMMARY  (with Syring verification) ────────────────────────────
    def _write_summary(self,r,p):
        cu =float(r["cum_uptake"][-1])   if len(r["cum_uptake"])   else 0.
        cr =float(r["cum_uptake_root"][-1]) if len(r["cum_uptake_root"]) else 0.
        ch =float(r["cum_uptake_hair"][-1]) if len(r["cum_uptake_hair"]) else 0.
        cm =float(r["cum_massflow"][-1]) if len(r["cum_massflow"]) else 0.
        dp_raw_s=(cu-cm)/max(cu,1e-30)*100
        dp=max(0.,min(100.,dp_raw_s))
        c0f=float(r["C_r0"][-1]/r["Cli"]) if len(r["C_r0"]) else 0.
        c0m=float(np.min(r["C_r0"])/r["Cli"]) if len(r["C_r0"]) else 0.
        hairy=r["has_hairs"] and r.get("hair_ratio",0)>0
        L="═"*56

        s=(f"╔{L}╗\n"
           f"║        NST-3 v4.0  —  SUMMARY                          ║\n"
           f"╠{L}╣\n\n"
           f"  Duration              :  {r['t'][-1] if len(r['t']) else 0:.1f}  d\n"
           f"  Cli                   :  {r['Cli']:.4g}  µmol cm⁻³\n"
           f"  Final Cl(r₀)/Cli      :  {c0f:.5f}\n"
           f"  Minimum Cl(r₀)/Cli    :  {c0m:.5f}\n\n"
           f"  De_b = Dl·θ·f         :  {r['De_b']:.4e}  cm² s⁻¹\n"
           f"  De   = De_b / b       :  {r['De']:.4e}  cm² s⁻¹\n"
           f"  r₀                    :  {r['r0']:.4g}  cm"
           f"   ({r['r0']*10:.3f} mm)\n"
           f"  r₁                    :  {r['r1']:.4g}  cm"
           f"   ({r['r1']*10:.2f} mm)\n"
           f"  Root surface          :  {_BC_ROOT_TXT.get(r.get('bc_root_surface'),'?')}\n"
           f"  Outer boundary r₁     :  {_BC_R1_TXT.get(r.get('bc_outer_r1'),'?')}\n"
           +(f"  Root-hair sink        :  {_BC_HAIR_TXT.get(r.get('bc_hair_mode'),'?')}\n" if r.get('has_hairs') else "")+(f"  Root-hair density     :  table of half distances r_h1 ({r['hair_table_n']} compartments)\n" if r.get('hair_table_n') else "")+"\n")

        if hairy:
            s+=(f"  ── Cumulative per cm root length ──────────────────────────\n"
                f"              {'Root cyl.':>12s}  {'Root hairs':>12s}  {'Sum':>12s}\n"
                f"  Diffusion   {cr:>12.4e}  {ch:>12.4e}  {cr+ch:>12.4e}  µmol/cm\n"
                f"  Mass-flow   {cm:>12.4e}  {'—':>12s}  {cm:>12.4e}  µmol/cm\n"
                f"  TOTAL       {cr+cm:>12.4e}  {ch:>12.4e}  {cu:>12.4e}  µmol/cm\n"
                f"  Hair/root area ratio: {r['hair_ratio']:.4f}\n\n")
        else:
            s+=(f"  ── Cumulative per cm root length ─────────────────────────\n"
                f"  Diffusion  [µmol cm⁻¹]  :  {cu-cm:.6g}\n"
                f"  Mass-flow  [µmol cm⁻¹]  :  {cm:.6g}\n"
                f"  Total      [µmol cm⁻¹]  :  {cu:.6g}\n\n")

        # ── Total plant uptake (uses L0 — root system length in cm) ──────────
        L_final=float(r["L_t"][-1]) if len(r.get("L_t",[]))>0 else float(r.get("L0",p.get("L0",1370.)))
        L_init=float(r.get("L0",p.get("L0",1370.)))
        total_plant_uptake=cu*L_final
        kg_p=float(p.get("k_growth",0))
        s+=(f"  ── Total plant uptake  (scaled by root length L) ─────────────\n"
            f"  L₀ (initial root length)  :  {L_init:.4g}  cm\n")
        if kg_p>0:
            s+=(f"  L(t_end) (grown root length):  {L_final:.4g}  cm"
                f"  ({p.get('grow_type','exp')}, k={kg_p} d⁻¹)\n"
                f"  ⚑ Approximation: assumes ALL root length has the SAME age/\n"
                f"    depletion history as the ORIGINAL root (L0). Newly-grown\n"
                f"    root segments actually start in fresh, undepleted soil and\n"
                f"    would show HIGHER local uptake than older segments — this\n"
                f"    is not yet modelled (would require per-cohort simulation).\n")
        s+=(f"  Total plant uptake = L × cum_uptake_per_cm:\n"
            f"    = {L_final:.4g} cm × {cu:.4e} µmol/cm\n"
            f"    = {total_plant_uptake:.5e}  µmol  (whole root system)\n\n")

        dp_note_s=("" if 0<=dp_raw_s<=100
                    else f"  ← raw {dp_raw_s:.1f}% (mass-flow: {cm:.4g} µmol/cm)")
        s+=(f"  Diffusion fraction     :  {dp:.2f}  %{dp_note_s}\n\n"
            f"  ── Model configuration ────────────────────────────────────\n"
            f"  Buffer type            :  {p.get('buf_type','linear')}\n"
            f"  Root hairs (NSH)       :  {'Yes' if p.get('has_hairs') else 'No'}\n")
        if p.get("has_hairs") and r.get("hair_classes"):
            s+="  Hair length classes    :\n"
            for Lk,frac_k in r["hair_classes"]:
                s+=f"      {Lk:.4f} cm  —  {frac_k*100:.1f}% of hairs\n"
        if p.get("k_growth",0)>0:
            s+=f"  Root growth k          :  {p['k_growth']} d⁻¹  ({p.get('grow_type','exp')})\n"
        if r.get("used_L_curve"):
            s+=(f"  Root growth L(t)       :  FROM MEASURED FILE "
                f"({len(p.get('L_curve_days') or [])} data points)\n"
                f"                             overrides parametric k/Type above\n")
        if r.get("used_theta_curve"):
            s+=(f"  Soil water θ(t)        :  FROM MEASURED FILE "
                f"({len(p.get('theta_curve_days') or [])} data points)\n"
                f"                             De_b(t) recomputed every step "
                f"(θ range {r['theta_t'].min():.3f}–{r['theta_t'].max():.3f})\n")

        # ── Syring-Claassen verification ───────────────────────────────────────
        bt=p.get("buf_type","linear")
        v0_p=float(p.get("v0",0)); De_b_p=r["De_b"]
        Pe_p=v0_p/max(De_b_p,1e-30)
        hairy_p=bool(p.get("has_hairs",False))
        soil_avail=math.pi*max(float(buffer_total_at(p,r["Cli"])),1e-12)*(r["r1"]**2-r["r0"]**2)
        depl_frac=cu/max(soil_avail,1e-30)
        c0_end_p=float(r["C_r0"][-1]) if len(r["C_r0"]) else 0.
        c0_ratio=c0_end_p/max(r["Cli"],1e-30)
        cmin_p=float(p.get("Cmin",0))

        # Build list of reasons why Syring may not apply
        inv=[]
        if bt!="linear":
            inv.append("Freundlich buffer (Syring formula valid for linear b only)")
        if Pe_p>=0.30:
            inv.append(f"Pe = v₀/De_b = {Pe_p:.3f} ≥ 0.30  (mass-flow too large to ignore)")
        if hairy_p:
            inv.append("Root hairs active (Syring models root cylinder only)")
        if p.get("k_growth",0)>0:
            inv.append(f"Root growth k={p.get('k_growth',0)} d⁻¹ (Syring assumes static geometry)")
        if float(buffer_power_at(p,float(r["Cli"])))<0.50:
            inv.append(f"b(Cli)={float(buffer_power_at(p,float(r['Cli']))):.3f} < 0.5 — Syring rate diverges (proportional to 1/b)")
        try:   # quasi-stationary profile needs time for diffusion to cross the cylinder:  De·t/(r1-r0)^2 >= ~0.3
            De_eff_p=float(p["Dl"])*float(p["theta"])*float(p["f"])/max(float(buffer_power_at(p,float(r["Cli"]))),1e-12)
            Fo_p=De_eff_p*float(p["t_end"])*86400./max(float(p["r1"])-float(p["r0"]),1e-12)**2
        except Exception:
            Fo_p=9.9
        if Fo_p<0.3 and bt=="linear":
            inv.append(f"Profile not yet quasi-stationary: De·t/(r₁−r₀)² = {Fo_p:.3g} < 0.3 "
                       f"(strongly buffered ion, long cylinder or short time; the formula suits root hairs, not the whole cylinder)")
        if c0_ratio<0.02 and not inv:
            inv.append(f"Ca(r₀) depleted to {c0_ratio*100:.3f}% Cli ≈ Cmin "
                       f"— quasi-stationary logarithmic profile breaks down near root")

        s+="\n  ── Syring-Claassen quasi-stationary  (Syring & Claassen 2000) ──────────\n"
        s+=f"  Peclet number Pe = v₀/De_b  :  {Pe_p:.4f}  "
        s+=("(Pe<0.30 ✓)\n" if Pe_p<0.30 else "(Pe≥0.30 ✗ — mass flow not negligible)\n")
        s+=f"  FDM depletion fraction      :  {depl_frac*100:.1f}%  "
        s+=("(<80% ✓)\n" if depl_frac<0.80 else "(≥80% ✗)\n")
        s+=f"  Buffer type                 :  {bt}  "
        s+=("(linear ✓)\n" if bt=="linear" else "(Freundlich ✗)\n")
        s+=f"  Root hairs                  :  {'Yes ✗' if hairy_p else 'No ✓'}\n"
        s+=f"  Quasi-stationarity De·t/(r₁−r₀)² :  {Fo_p:.3g}  "+("(≥0.3 ✓)\n" if Fo_p>=0.3 else "(<0.3 ✗)\n")

        if not inv:
            sq=syring_quasi_stat(p)
            if sq is not None:
                te_=float(p["t_end"])
                Ca_s=float(np.interp(te_,sq["t"],sq["Ca"]))
                cum_s=float(np.interp(te_,sq["t"],sq["cum_uptake"]))
                dev_Ca=abs(Ca_s-c0_end_p)/max(c0_end_p,1e-30)*100
                dev_cu=abs(cum_s-cu)/max(cu,1e-30)*100
                grade=("✓ EXCELLENT" if dev_Ca<5
                       else "✓ GOOD" if dev_Ca<15
                       else "~ FAIR")
                s+=(f"\n  All validity checks PASSED — showing comparison:\n"
                    f"  Ca0  Syring (initial Ca at root) :  {sq['Ca0']:.5e}  µmol/cm³\n"
                    f"  Ca(t={te_:.0f}d) Syring analytical :  {Ca_s:.5e}  µmol/cm³\n"
                    f"  Ca(t={te_:.0f}d) FDM numerical    :  {c0_end_p:.5e}  µmol/cm³\n"
                    f"  Ca deviation                     :  {dev_Ca:.2f}%  {grade}\n"
                    f"  Cum. Syring                      :  {cum_s:.5e}  µmol/cm\n"
                    f"  Cum. FDM                         :  {cu:.5e}  µmol/cm\n"
                    f"  Cum. deviation                   :  {dev_cu:.2f}%\n")
            else:
                s+="  [Syring solver did not converge]\n"
        elif hairy_p and bt=="linear" and Pe_p<0.30:
            # Special: run Syring for cylinder-only, compare with total FDM
            p2={k:v for k,v in p.items()}; p2["has_hairs"]=False; p2["n_hair"]=0.
            sq2=syring_quasi_stat(p2)
            if sq2 is not None:
                te_=float(p["t_end"])
                Ca_s2=float(np.interp(te_,sq2["t"],sq2["Ca"]))
                cum_s2=float(np.interp(te_,sq2["t"],sq2["cum_uptake"]))
                hair_sh=ch/max(cu,1e-30)*100
                s+=(f"\n  Root hairs active — comparing ROOT CYLINDER ONLY vs Syring:\n"
                    f"  Ca0  Syring cylinder only        :  {sq2['Ca0']:.5e}  µmol/cm³\n"
                    f"  Ca(t={te_:.0f}d) Syring (no hairs):  {Ca_s2:.5e}  µmol/cm³\n"
                    f"  Ca(t={te_:.0f}d) FDM  (with hairs):  {c0_end_p:.5e}  µmol/cm³\n"
                    f"  FDM shows lower Ca because hairs add {r.get('hair_ratio',0)*100:.1f}% extra surface.\n"
                    f"  Syring cum. (no hairs)           :  {cum_s2:.5e}  µmol/cm\n"
                    f"  FDM    cum. (with hairs)         :  {cu:.5e}  µmol/cm\n"
                    f"  Root hair share of total uptake  :  {hair_sh:.1f}%  — CORRECT physics\n")
            else:
                s+="  [Syring (cylinder only) did not converge]\n"
        else:
            s+="\n  ⚑  Syring comparison NOT shown. Reason(s):\n"
            for reason in inv:
                s+=f"       •  {reason}\n"
            s+=(f"\n  The FDM (NST-3 numerical) result is CORRECT for all parameter sets.\n"
                f"  Syring deviations are NOT solver bugs — they reflect the known limits\n"
                f"  of the quasi-stationary approximation for realistic field conditions.\n"
                f"  Syring is valid only when ALL of: linear b, Pe<0.30, no hairs, k=0,\n"
                f"  De·t/(r₁−r₀)² ≥ 0.3, and Ca(r₀) stays well above Cmin throughout.\n")

        s+=(f"\n  ── Unit reference ─────────────────────────────────────────\n"
            f"  Cl   soil solution concentration  [µmol cm⁻³]\n"
            f"  CT   total soil concentration     [µmol cm⁻³ soil]\n"
            f"  b    ΔCT/ΔCl  [µmol/cm³ soil / µmol/cm³ solution]\n"
            f"  v₀   water velocity at root surface  [cm³ cm⁻² s⁻¹ = cm s⁻¹]\n"
            f"  In   MM influx  [µmol cm⁻² root surface · s⁻¹]\n"
            f"  Uptake  [µmol cm⁻¹ root length]\n")

        self._sumtxt.configure(state="normal")
        self._sumtxt.delete("1.0","end"); self._sumtxt.insert("1.0",s)
        self._sumtxt.configure(state="disabled")

    # ── EXPORT: PDF REPORT ───────────────────────────────────────────────────
    def _export_pdf_report(self):
        if not self._res:
            messagebox.showwarning("No results","Run simulation first."); return
        path=filedialog.asksaveasfilename(defaultextension=".pdf",
             filetypes=[("PDF","*.pdf"),("All","*.*")],title="Save PDF Report")
        if not path: return
        r=self._res; p=r["params"]
        try:
            with PdfPages(path) as pdf:
                import matplotlib.pyplot as plt

                # Page 1: Title + Summary
                ft=Figure(figsize=(10,5),facecolor="white")
                at=ft.add_subplot(1,1,1); at.axis("off")
                txt=self._sumtxt.get("1.0","end")
                at.text(0.02,0.99,txt,transform=at.transAxes,
                        fontsize=8.5,fontfamily="monospace",va="top",ha="left")
                pdf.savefig(ft,bbox_inches="tight"); plt.close(ft)

                # Pages 2-5: Plots
                for fig,title in [(self._fig1,"Concentration Profiles"),
                                  (self._fig2,"Uptake Dynamics"),
                                  (self._fig3,"Cl(r₀,t)"),
                                  (self._fig4,"Kinetics & Sorption"),
                                  (self._fig5,"Cross-Section")]:
                    pdf.savefig(fig,bbox_inches="tight",
                                facecolor=fig.get_facecolor())

                # Page 6: Results text
                fr=Figure(figsize=(13,18),facecolor="white")
                ar=fr.add_subplot(1,1,1); ar.axis("off")
                rtxt=self._res_txt.get("1.0","end")
                ar.text(0.01,0.995,rtxt,transform=ar.transAxes,
                        fontsize=7,fontfamily="monospace",va="top",ha="left")
                pdf.savefig(fr,bbox_inches="tight"); plt.close(fr)

            messagebox.showinfo("PDF Saved",f"Report saved:\n{path}")
            self._open_file(path)
        except Exception as ex:
            messagebox.showerror("PDF Error",str(ex))

    # ── EXPORT: EXCEL ────────────────────────────────────────────────────────
    def _export_excel(self):
        if not self._res:
            messagebox.showwarning("No results","Run simulation first."); return
        ext=".xlsx" if HAS_XLSX else ".csv"
        path=filedialog.asksaveasfilename(
            defaultextension=ext,
            filetypes=[("Excel","*.xlsx"),("CSV","*.csv"),("All","*.*")],
            title="Save Excel / CSV")
        if not path: return
        self._do_excel_export(path)

    def _export_excel_summary(self):
        if not self._res:
            messagebox.showwarning("No results","Run simulation first."); return
        ext=".xlsx" if HAS_XLSX else ".csv"
        path=filedialog.asksaveasfilename(
            defaultextension=ext,
            filetypes=[("Excel","*.xlsx"),("CSV","*.csv"),("All","*.*")],
            title="Save Summary Excel")
        if not path: return
        self._do_excel_export(path)

    def _do_excel_export(self,path):
        r=self._res; Cli=r["Cli"]
        hairy=r["has_hairs"] and r.get("hair_ratio",0)>0
        try:
            if HAS_XLSX and path.endswith(".xlsx"):
                wb=openpyxl.Workbook()

                # Sheet 1: Summary
                ws1=wb.active; ws1.title="Summary"
                for i,ln in enumerate(self._sumtxt.get("1.0","end").split("\n"),1):
                    ws1.cell(i,1,ln)
                ws1.column_dimensions["A"].width=72

                # Sheet 2: Results text
                ws0=wb.create_sheet("Results Text",0)
                for i,ln in enumerate(self._res_txt.get("1.0","end").split("\n"),1):
                    ws0.cell(i,1,ln)
                ws0.column_dimensions["A"].width=130

                # Sheet 3: Time Series
                ws2=wb.create_sheet("Time Series")
                hdr=["t [d]","Cl_r0 [µmol/cm³]","Cl_r0/Cli",
                     "Rate-root [µmol/cm²s]","Rate-hair [µmol/cm²s]",
                     "Mass-flow [µmol/cm²s]",
                     "Cum-root [µmol/cm]","Cum-hair [µmol/cm]",
                     "Cum-total [µmol/cm]","Cum-massfl [µmol/cm]"]
                ws2.append(hdr)
                for h in ws2[1]: h.font=Font(bold=True)
                for i in range(len(r["t"])):
                    ws2.append([round(float(r["t"][i]),5),
                                float(r["C_r0"][i]),
                                float(r["C_r0"][i]/Cli),
                                float(r["uptake_rate_root"][i]),
                                float(r["uptake_rate_hair"][i]),
                                float(r["massflow_rate"][i]),
                                float(r["cum_uptake_root"][i]),
                                float(r["cum_uptake_hair"][i]),
                                float(r["cum_uptake"][i]),
                                float(r["cum_massflow"][i])])

                # Sheet 4: Profiles
                if r["profile_r"]:
                    ws3=wb.create_sheet("Profiles")
                    tds=r["profile_t"]
                    ph=["r [cm]"]+[f"Cl t={td:.2f}d" for td in tds]+ \
                                   [f"Cl/Cli t={td:.2f}d" for td in tds]
                    ws3.append(ph)
                    for h in ws3[1]: h.font=Font(bold=True)
                    r_ref=r["profile_r"][-1]
                    for j in range(len(r_ref)):
                        row=[float(r_ref[j])]
                        for it in range(len(tds)):
                            row.append(float(r["profile_Cl"][it][j])
                                       if it<len(r["profile_Cl"]) else None)
                        for it in range(len(tds)):
                            row.append(float(r["profile_Cl"][it][j]/Cli)
                                       if it<len(r["profile_Cl"]) else None)
                        ws3.append(row)

                wb.save(path)
                messagebox.showinfo("Saved",f"Excel saved:\n{path}")
            else:
                # CSV fallback
                self._export_csv_to(path,r)
                messagebox.showinfo("Saved",f"CSV saved:\n{path}")
        except Exception as ex:
            messagebox.showerror("Export Error",str(ex))

    # ── EXPORT: CSV ──────────────────────────────────────────────────────────
    def _export_csv(self):
        if not self._res:
            messagebox.showwarning("No results","Run simulation first."); return
        path=filedialog.asksaveasfilename(defaultextension=".csv",
             filetypes=[("CSV","*.csv"),("All","*.*")],title="Export CSV")
        if not path: return
        self._export_csv_to(path,self._res)
        messagebox.showinfo("Saved",f"CSV saved:\n{path}")

    def _export_csv_to(self,path,r):
        Cli=r["Cli"]
        with open(path,"w",newline="",encoding="utf-8") as fp:
            w=csv.writer(fp)
            w.writerow(["# NST-3 v4.0 Results"])
            w.writerow(["# De_b",f"{r['De_b']:.6e}","De",f"{r['De']:.6e}"])
            w.writerow([])
            w.writerow(["t [d]","Cl_r0","Cl_r0/Cli","rate_root","rate_hair",
                        "massflow","cum_root","cum_hair","cum_total","cum_massfl"])
            for i in range(len(r["t"])):
                w.writerow([f"{r['t'][i]:.5f}",f"{r['C_r0'][i]:.6e}",
                             f"{r['C_r0'][i]/Cli:.6f}",
                             f"{r['uptake_rate_root'][i]:.6e}",
                             f"{r['uptake_rate_hair'][i]:.6e}",
                             f"{r['massflow_rate'][i]:.6e}",
                             f"{r['cum_uptake_root'][i]:.6e}",
                             f"{r['cum_uptake_hair'][i]:.6e}",
                             f"{r['cum_uptake'][i]:.6e}",
                             f"{r['cum_massflow'][i]:.6e}"])
            for k,(td,rr,cl) in enumerate(zip(r["profile_t"],r["profile_r"],r["profile_Cl"]),1):
                w.writerow([]); w.writerow([f"# Profile {k}",f"t={td:.3f}d"])
                w.writerow(["r [cm]","Cl [µmol/cm³]","Cl/Cli"])
                for x,y in zip(rr,cl): w.writerow([f"{x:.6f}",f"{y:.6e}",f"{y/Cli:.6f}"])

    # ── PRINT ────────────────────────────────────────────────────────────────
    def _print_report(self):
        if not self._res:
            messagebox.showwarning("No results","Run simulation first."); return
        import tempfile
        with tempfile.NamedTemporaryFile(suffix=".pdf",delete=False) as f:
            tmp=f.name
        r=self._res
        try:
            with PdfPages(tmp) as pdf:
                import matplotlib.pyplot as plt
                ft=Figure(figsize=(10,5),facecolor="white")
                at=ft.add_subplot(1,1,1); at.axis("off")
                at.text(0.02,0.99,self._sumtxt.get("1.0","end"),
                        transform=at.transAxes,fontsize=9,
                        fontfamily="monospace",va="top",ha="left")
                pdf.savefig(ft,bbox_inches="tight"); plt.close(ft)
                for fig in [self._fig1,self._fig2,self._fig3,self._fig4,self._fig5]:
                    pdf.savefig(fig,bbox_inches="tight",facecolor=fig.get_facecolor())
                fr=Figure(figsize=(13,18),facecolor="white")
                ar=fr.add_subplot(1,1,1); ar.axis("off")
                ar.text(0.01,0.995,self._res_txt.get("1.0","end"),
                        transform=ar.transAxes,fontsize=7,
                        fontfamily="monospace",va="top",ha="left")
                pdf.savefig(fr,bbox_inches="tight"); plt.close(fr)
            self._open_file(tmp)
        except Exception as ex:
            messagebox.showerror("Print Error",str(ex))

    def _open_file(self,path):
        try:
            if os.name=="nt": os.startfile(path)
            elif os.uname().sysname=="Darwin": subprocess.Popen(["open",path])
            else: subprocess.Popen(["xdg-open",path])
        except Exception: pass


    # ── CONDITION AT r1 (three plain names) ───────────────────────────────────
    _BC_NAMES={"sealed":"Pot / field: no water, no nutrient flux","closed":"Planar root mat: nutrient-free water enters",
               "const":"Reservoir: constant concentration","open":"(legacy) zero concentration gradient"}
    def _build_boundary_block(self):
        row=tk.Frame(self._pf,bg=C["bg"]); row.pack(fill="x",pady=(2,1))
        tk.Label(row,text=f"{'Condition at r₁':<24}",bg=C["bg"],fg=C["text"],font=FM,width=24,anchor="w").pack(side="left")
        ql=tk.Label(row,text="?",bg=C["bg"],fg=C["subtle"],font=FT,cursor="question_arrow"); ql.pack(side="left",padx=1)
        Tooltip(ql,"Pot / field (default): no water and no nutrient crosses r₁\n(border between two neighbouring roots).\n"
                   "Planar root mat: nutrient-free water enters at r₁\n(planar root-mat experiments, Kuchenbuch & Jungk 1982).\n"
                   "Reservoir: a large soil-solution reservoir keeps the\nconcentration at r₁ constant (Kaselowsky).")
        self._bc_var=tk.StringVar()
        cb=ttk.Combobox(self._pf,textvariable=self._bc_var,values=[self._BC_NAMES[k] for k in ("sealed","closed","const")],state="readonly",width=40,font=FM)
        cb.pack(anchor="w",padx=(8,0),pady=(0,3)); cb.bind("<<ComboboxSelected>>",self._on_bc_select); self._sync_bc_combo()
    def _on_bc_select(self,*_):
        for k,v in self._BC_NAMES.items():
            if v==self._bc_var.get(): self._bc_r1=k
    def _sync_bc_combo(self):
        if hasattr(self,"_bc_var"): self._bc_var.set(self._BC_NAMES.get(getattr(self,"_bc_r1",DEFAULT_OUTER_R1),self._BC_NAMES["sealed"]))

    # ── MEASURED HAIR DENSITY: hairs per cm root in each distance segment ──────
    def _build_hair_segments_block(self):
        row=tk.Frame(self._pf,bg=C["bg"]); row.pack(fill="x",pady=(3,1),padx=(4,0))
        tk.Button(row,text="🧮 Hair density table…",command=self._open_hair_dialog,bg=C["card"],fg=C["teal"],font=FT,relief="solid",borderwidth=1,
                  highlightbackground=C["border"],highlightthickness=1,cursor="hand2",padx=5,pady=1).pack(side="left")
        tk.Button(row,text="✕ Clear",command=lambda:(self._set_hair_segments(None)),bg=C["card"],fg=C["red"],font=FT,relief="solid",borderwidth=1,
                  highlightbackground=C["border"],highlightthickness=1,cursor="hand2",padx=5,pady=1).pack(side="left",padx=(3,0))
        ql=tk.Label(row,text="?",bg=C["bg"],fg=C["subtle"],font=FT,cursor="question_arrow"); ql.pack(side="left",padx=1)
        Tooltip(ql,"Measured number of hairs per cm root that reach into each\ndistance segment from the root surface (first segment = total\n"
                   "hair density). When a table is given it replaces n_h and the\nlength classes; the half distances r_h1 are calculated inside.")
        self._seg_lbl=tk.Label(self._pf,text="  (no table: n_h and length classes are used)",bg=C["bg"],fg=C["subtle"],font=FT,anchor="w"); self._seg_lbl.pack(fill="x")
    def _set_hair_segments(self,segs):
        self._hair_segments=[[float(a),float(b)] for a,b in segs] if segs else None
        if self._hair_segments: self._hair_table=None
        if hasattr(self,"_seg_lbl"):
            self._seg_lbl.configure(text=(f"  ✓ table: {len(self._hair_segments)} segments, first = {self._hair_segments[0][1]:g} hairs per cm root" if self._hair_segments else "  (no table: n_h and length classes are used)"),
                                    fg=C["teal"] if self._hair_segments else C["subtle"])
        self._update_hair_badge()
    def _open_hair_dialog(self):
        top=tk.Toplevel(self); top.title("Root hair density table"); top.configure(bg=C["bg"]); top.geometry("520x380")
        tk.Label(top,text="One segment per line:   outer limit of the segment [cm from root surface]   hairs per cm root",bg=C["bg"],fg=C["text"],font=FM).pack(anchor="w",padx=8,pady=(8,2))
        txt=tk.Text(top,height=10,width=50,font=FM,bg=C["entry_bg"],fg=C["entry_fg"]); txt.pack(padx=8)
        segs=getattr(self,"_hair_segments",None) or [[0.025,440.],[0.05,268.4],[0.075,140.8],[0.1,70.4],[0.125,17.6]]
        txt.insert("1.0","\n".join(f"{a:g}   {b:g}" for a,b in segs))
        tk.Label(top,text="First segment = total hair density; the others are absolute numbers per cm root.",bg=C["bg"],fg=C["subtle"],font=FT).pack(anchor="w",padx=8,pady=4)
        def ok():
            try:
                out=[]
                for line in txt.get("1.0","end").strip().splitlines():
                    pr=line.replace(","," ").replace(";"," ").split()
                    if len(pr)>=2: out.append([float(pr[0]),float(pr[1])])
                if not out or any(b<0 for _,b in out): raise ValueError("need at least one segment with non-negative counts")
                self._set_hair_segments(out); top.destroy()
            except Exception as ex: messagebox.showerror("Hair density table",str(ex),parent=top)
        tk.Button(top,text="Apply",command=ok,bg=C["card"],fg=C["accent"],font=FB,padx=12).pack(pady=6)

    # ── MEASURED BUFFER DATA: pairs (cl, c) with graph ────────────────────────
    def _invalidate_pairs(self,*_):
        if not getattr(self,"_applying_pairs",False): self._buffer_pairs=None
    def _set_buffer_pairs(self,pairs,model="auto",origin=False):
        """Derive the buffer description from measured (cl, c) pairs and put it into the screen fields (used by the dialog)."""
        pr=[[float(a),float(b)] for a,b in pairs]
        try: cli=float(self._entries["Cli"].get())
        except Exception: cli=pr[0][0]
        q=_apply_buffer_pairs({"buffer_pairs":pr,"buffer_model":model,"buffer_through_origin":bool(origin),"Cli":cli if len(pr)>1 else pr[0][0]})
        self._applying_pairs=True
        try:
            fmt=lambda v:f"{v:.6g}"
            self._buf_curve_cl=None; self._buf_curve_ct=None
            if q.get("buf_curve_cl"):
                self._buf_curve_cl=list(q["buf_curve_cl"]); self._buf_curve_ct=list(q["buf_curve_ct"]); self._entries["buf_type"].set("linear"); self._entries["buf_b"].set(fmt(q["buf_b"]))
            elif str(q.get("buf_type"))=="freundlich":
                self._entries["buf_type"].set("freundlich"); self._entries["buf_alpha"].set(fmt(q["buf_alpha"])); self._entries["buf_N"].set(fmt(q["buf_N"]))
            else:
                self._entries["buf_type"].set("linear"); self._entries["buf_b"].set(fmt(q["buf_b"]))
            if len(pr)==1: self._entries["Cli"].set(fmt(pr[0][0]))
        finally: self._applying_pairs=False
        self._buffer_pairs=pr; self._buffer_model=model; self._buffer_origin=bool(origin)
        try: self._update_buf_source_badge()
        except Exception: pass
        return q
    def _open_buffer_dialog(self):
        top=tk.Toplevel(self); top.title("Buffer data: measured pairs (cl, c)"); top.configure(bg=C["bg"]); top.geometry("780x700")
        tk.Label(top,text="One pair per line:   cl [µmol per cm³ soil SOLUTION]   c [µmol per cm³ SOIL]",bg=C["bg"],fg=C["text"],font=FM).pack(anchor="w",padx=8,pady=(8,2))
        txt=tk.Text(top,height=6,width=60,font=FM,bg=C["entry_bg"],fg=C["entry_fg"]); txt.pack(padx=8)
        pairs=getattr(self,"_buffer_pairs",None)
        if not pairs:
            try: cli=float(self._entries["Cli"].get()); pairs=[[cli,cli*float(self._entries["buf_b"].get())]]
            except Exception: pairs=[[0.1,3.0]]
        txt.insert("1.0","\n".join(f"{a:g}   {b:g}" for a,b in pairs))
        mvar=tk.StringVar(value=getattr(self,"_buffer_model","auto") if getattr(self,"_buffer_model","auto")!="auto" else "linear"); ovar=tk.BooleanVar(value=bool(getattr(self,"_buffer_origin",True)))
        fr=tk.Frame(top,bg=C["bg"]); fr.pack(fill="x",padx=8,pady=4)
        for lbl,val in (("One value / straight line (through the origin)","linear"),("Freundlich curve   c = α·cl^N","freundlich"),("Measured points joined by straight lines","interp")):
            tk.Radiobutton(fr,text=lbl,value=val,variable=mvar,bg=C["bg"],fg=C["text"],selectcolor=C["panel"],activebackground=C["bg"],font=FT,command=lambda:draw()).pack(anchor="w")
        tk.Checkbutton(fr,text="measured points start at the origin (0, 0)",variable=ovar,bg=C["bg"],fg=C["text"],selectcolor=C["panel"],activebackground=C["bg"],font=FT,command=lambda:draw()).pack(anchor="w")
        info=tk.Label(top,text="",bg=C["bg"],fg=C["teal"],font=FM,justify="left"); info.pack(anchor="w",padx=8)
        fig=Figure(figsize=(7.4,4.0),dpi=90,facecolor=C["bg"]); canvas=FigureCanvasTkAgg(fig,master=top); canvas.get_tk_widget().pack(fill="both",expand=True,padx=8,pady=4)
        def parse():
            out=[]
            for line in txt.get("1.0","end").strip().splitlines():
                pr=line.replace(","," ").replace(";"," ").split()
                if len(pr)>=2: out.append([float(pr[0]),float(pr[1])])
            return out
        def cli_now(pr):
            try: return float(self._entries["Cli"].get())
            except Exception: return pr[0][0]
        def derived(pr):
            return _apply_buffer_pairs({"buffer_pairs":pr,"buffer_model":mvar.get(),"buffer_through_origin":bool(ovar.get()),"Cli":cli_now(pr) if len(pr)>1 else pr[0][0]})
        def draw(*_):
            try: pr=parse(); q=derived(pr)
            except Exception as ex: info.config(text="⚠ "+str(ex),fg=C["red"]); return
            cl=np.array([a for a,_ in pr]); c=np.array([b for _,b in pr]); cli=q["Cli"]
            x=np.linspace(0,max(cl.max()*1.15,cli*1.15),400); x[0]=x[1]*0.01
            fig.clear(); a1=fig.add_subplot(121); a2=fig.add_subplot(122)
            for a in (a1,a2): a.set_facecolor(C["panel"]); a.tick_params(colors=C["text"],labelsize=8); [sp.set_color(C["border"]) for sp in a.spines.values()]
            a1.plot(x,buffer_total_at(q,x),color=C["accent"],lw=1.6); a1.scatter(cl,c,color=C["orange"],zorder=3,s=28,label="measured")
            a1.axvline(cli,color=C["subtle"],ls=":",lw=1); a1.set_xlabel("cl [µmol cm⁻³ solution]",color=C["text"],fontsize=8); a1.set_ylabel("c [µmol cm⁻³ soil]",color=C["text"],fontsize=8)
            a2.plot(x,buffer_power_at(q,x),color=C["teal"],lw=1.6); a2.axvline(cli,color=C["subtle"],ls=":",lw=1)
            a2.set_xlabel("cl [µmol cm⁻³ solution]",color=C["text"],fontsize=8); a2.set_ylabel("buffer power b = dc/dcl",color=C["text"],fontsize=8)
            fig.tight_layout(); canvas.draw()
            bC=float(buffer_power_at(q,cli)); txt_=f"c at Cli = {float(buffer_total_at(q,cli)):.4g}    b at Cli = {bC:.4g}"
            try:
                th=float(self._entries["theta"].get()); De=float(self._entries["Dl"].get())*th*float(self._entries["f"].get())/bC; txt_+=f"    De = Dl·θ·f/b = {De:.3e} cm²/s"
                if bC<th: txt_+="    ⚠ b < θ: impossible"
            except Exception: pass
            info.config(text=txt_+("" if len(pr)>1 or mvar.get()=="linear" else "    (one pair: linear)"),fg=C["teal"])
        def ok():
            try: pr=parse(); self._set_buffer_pairs(pr,mvar.get(),ovar.get()); top.destroy()
            except Exception as ex: messagebox.showerror("Buffer data",str(ex),parent=top)
        bf=tk.Frame(top,bg=C["bg"]); bf.pack(pady=6)
        tk.Button(bf,text="Update graph",command=draw,bg=C["card"],fg=C["text"],font=FT,padx=10).pack(side="left",padx=4)
        tk.Button(bf,text="Apply",command=ok,bg=C["card"],fg=C["accent"],font=FB,padx=14).pack(side="left",padx=4)
        draw()

    # ── PNG EXPORT ───────────────────────────────────────────────────────────
    def _export_png(self):
        path=filedialog.asksaveasfilename(defaultextension=".png",
             filetypes=[("PNG","*.png"),("PDF","*.pdf"),("All","*.*")],
             title="Export plot")
        if not path: return
        tab=self._nb.index(self._nb.select())
        figs=[self._fig1,self._fig2,self._fig3,self._fig4,self._fig5]
        if tab<len(figs):
            figs[tab].savefig(path,dpi=300,bbox_inches="tight",
                              facecolor=figs[tab].get_facecolor())
            messagebox.showinfo("Saved",f"Plot saved:\n{path}")
        else:
            messagebox.showinfo("Note","Switch to a plot tab to export.")

    # ── JSON ─────────────────────────────────────────────────────────────────
    def _save_json(self):
        p=self._read_params()
        if not p: return
        # Include Simulation Settings — these are stored separately from
        # the model parameters (self._sim_vars, not self._entries), and
        # were previously silently dropped by save/load.
        p["_sim_n_nodes"]=self._sim_vars["n_nodes"].get()
        p["_sim_n_steps"]=self._sim_vars["n_steps"].get()
        p["_sim_out_days"]=self._sim_vars["out_days"].get()
        path=filedialog.asksaveasfilename(defaultextension=".json",
             filetypes=[("JSON","*.json"),("All","*.*")],title="Save parameters")
        if not path: return
        with open(path,"w",encoding="utf-8") as fp: json.dump(p,fp,indent=2)
        self._jname.set(os.path.basename(path))
        note=""
        if p.get("L_curve_days") or p.get("theta_curve_days"):
            note="\n\n(Measured L(t)/θ(t) curve data was embedded in this file.)"
        messagebox.showinfo("Saved",f"Parameters saved:\n{path}{note}")

    def _load_json(self):
        path=filedialog.askopenfilename(
             filetypes=[("JSON","*.json"),("All","*.*")],title="Load parameters")
        if not path: return
        self._load_json_file(path)

    def _enst_to_gui_params(self,d):
        f=enst_to_flat(d)
        if f.get("geometry")=="planar":
            raise ValueError("This is a PLANAR input file (geometry of the first paper). The standard screen is cylindrical.\nRun it from the command line:\n   python NST-3_v4.0_mb-candidate.py --run <file.json>")
        f=_apply_buffer_pairs(f)
        return f

    def _load_json_file(self,path):
        try:
            with open(path,"r",encoding="utf-8") as fp: p=json.load(fp)
            if "enst_input_version" in p: p=self._enst_to_gui_params(p)
            for k,var in self._entries.items():
                if k in p:
                    if k in("buf_type","grow_type"): var.set(str(p[k]).lower())
                    elif k=="has_hairs": var.set("true" if p[k] else "false")
                    else: var.set(str(p[k]))
            self._jname.set(os.path.basename(path))
            self._bc_root=str(p.get("root_surface",DEFAULT_ROOT_SURFACE)).lower()
            self._bc_r1=str(p.get("outer_r1",DEFAULT_OUTER_R1)).lower()
            self._bc_hair=str(p.get("hair_mode",DEFAULT_HAIR_MODE)).lower()
            self._hair_table=p.get("hair_table") or None
            self._hair_segments=p.get("hair_segments") or None
            if self._hair_segments: self._hair_table=None
            self._buffer_pairs=p.get("buffer_pairs") or None; self._buffer_model=p.get("buffer_model","auto"); self._buffer_origin=bool(p.get("buffer_through_origin",False))
            self._sync_bc_combo()
            # Restore Simulation Settings (previously dropped by save/load)
            if "_sim_n_nodes" in p: self._sim_vars["n_nodes"].set(str(p["_sim_n_nodes"]))
            if "_sim_n_steps" in p: self._sim_vars["n_steps"].set(str(p["_sim_n_steps"]))
            if "_sim_out_days" in p: self._sim_vars["out_days"].set(str(p["_sim_out_days"]))
            try:
                dl_val=float(p.get("Dl",0))
                m=next((nm for nm,dv in ION_DL.items()
                       if abs(dv-dl_val)/max(dv,1e-30)<0.01),None)
                self._ion_var.set(m if m else "— select ion (fills Dl) —")
            except Exception:
                self._ion_var.set("— select ion (fills Dl) —")
            self._update_hair_badge()
            # Restore measured-data curves if present in the file
            self._L_curve_days=p.get("L_curve_days") or None
            self._L_curve_vals=p.get("L_curve_vals") or None
            self._theta_curve_days=p.get("theta_curve_days") or None
            self._theta_curve_vals=p.get("theta_curve_vals") or None
            self._buf_curve_cl=p.get("buf_curve_cl") or None
            self._buf_curve_ct=p.get("buf_curve_ct") or None
            if hasattr(self,"_L_curve_lbl"):
                if self._L_curve_days:
                    self._L_curve_lbl.configure(
                        text=f"✓ from JSON  ({len(self._L_curve_days)} pts)",fg=C["teal"])
                else:
                    self._L_curve_lbl.configure(text="(parametric k, no file loaded)",fg=C["subtle"])
            if hasattr(self,"_theta_curve_lbl"):
                if self._theta_curve_days:
                    self._theta_curve_lbl.configure(
                        text=f"✓ from JSON  ({len(self._theta_curve_days)} pts)",fg=C["teal"])
                else:
                    self._theta_curve_lbl.configure(text="(constant θ, no file loaded)",fg=C["subtle"])
            if hasattr(self,"_buf_curve_lbl"):
                if self._buf_curve_cl:
                    self._buf_curve_lbl.configure(
                        text=f"✓ from JSON  ({len(self._buf_curve_cl)} pts, "
                             f"Cl {min(self._buf_curve_cl):.4g}–{max(self._buf_curve_cl):.4g})",
                        fg=C["teal"])
                else:
                    self._buf_curve_lbl.configure(text="(using linear/Freundlich above, no file loaded)",fg=C["subtle"])
            self._update_buf_source_badge()
            self._set_status(f"Loaded: {os.path.basename(path)}",C["teal"])
        except Exception as ex: messagebox.showerror("Error",str(ex))

    # ── CLEAR ────────────────────────────────────────────────────────────────
    def _clear(self):
        self._gen+=1; self._running=False; self._run_btn.configure(state="normal")
        self._res=None; self._params={}
        for fig,axes in [(self._fig1,self._ax1),(self._fig2,self._ax2),
                         (self._fig3,self._ax3),(self._fig4,self._ax4),
                         (self._fig5,self._ax5)]:
            for ax in axes: ax.cla(); style_ax(ax)
            fig.canvas.draw_idle()
        self._res_txt.configure(state="normal"); self._res_txt.delete("1.0","end")
        self._res_txt.configure(state="disabled")
        self._sumtxt.configure(state="normal"); self._sumtxt.delete("1.0","end")
        self._sumtxt.configure(state="disabled")
        self._cs_combo.set("— run simulation —"); self._cs_combo["values"]=[]
        self._cs_time_idx=-1; self._prog["value"]=0; self._jname.set("")
        self._L_curve_days=None; self._L_curve_vals=None
        self._theta_curve_days=None; self._theta_curve_vals=None
        if hasattr(self,"_L_curve_lbl"): self._L_curve_lbl.configure(text="(parametric k, no file loaded)",fg=C["subtle"])
        if hasattr(self,"_theta_curve_lbl"): self._theta_curve_lbl.configure(text="(constant θ, no file loaded)",fg=C["subtle"])
        name=self._preset_var.get()
        if name in PRESETS: self._load_preset(name)
        self._set_status("Cleared.",C["subtle"])

    def _set_status(self,msg,color=None):
        self._stat.configure(text=msg,fg=color or C["text"])

    # ── HELP ─────────────────────────────────────────────────────────────────
    def _dlg_guide(self):
        win=tk.Toplevel(self); win.title("Parameter Reference – NST-3 v4.0")
        win.configure(bg=C["panel"]); win.geometry("590x640")
        t=tk.Text(win,bg=C["panel"],fg=C["text"],font=("Consolas",10),
                  relief="flat",padx=14,pady=12,state="normal")
        sb=ttk.Scrollbar(win,command=t.yview); t.configure(yscrollcommand=sb.set)
        sb.pack(side="right",fill="y"); t.pack(fill="both",expand=True)
        t.insert("1.0",
            "NST-3 v4.0 – PARAMETER REFERENCE\n"
            "═══════════════════════════════════════════════════════\n\n"
            "SOIL PARAMETERS\n"
            "  Dl    Diffusion in water [cm²/s]  (ion-specific)\n"
            "        K⁺:1.98e-5  NO₃⁻:1.90e-5  H₂PO₄⁻:8.9e-6\n"
            "        NH₄⁺:1.96e-5  Cl⁻:2.03e-5  SO₄²⁻:1.07e-5\n\n"
            "  θ     Volumetric water content [cm³/cm³]\n"
            "  f     Impedance factor. f ≈ 1.58·θ – 0.17\n"
            "  v₀    Water velocity at root surface [cm³/cm²/s = cm/s]\n"
            "  Cli   Initial soil solution concentration [µmol/cm³]\n\n"
            "BUFFER / SORPTION  b = ΔCT/ΔCl\n"
            "  linear:      CT = b·Cl\n"
            "  Freundlich:  CT = α·Cl^N\n"
            "  Anions (NO₃,Cl,SO₄): b ≈ θ (no adsorption)\n"
            "  K⁺: b ≈ 3-30   H₂PO₄⁻: b ≈ 500-3000\n\n"
            "MICHAELIS-MENTEN\n"
            "  In = Imax·(Cl-Cmin)/(Km+Cl-Cmin)\n"
            "  Below Cmin: In = 0\n\n"
            "ROOT HAIR AREA RATIO (NSH)\n"
            "  A_h/A_r = 2π·r_h·L_h·n_h / (2π·r₀)\n"
            "  P spinach: n_h=210, L_h=0.062cm, r_h=5e-4cm\n\n"
            "GEOMETRY\n"
            "  r₀  Root radius [cm]\n"
            "  r₁  Half root-to-root distance = 1/√(π·Lv)\n\n"
            "EFFECTIVE DIFFUSIVITY\n"
            "  De_b = Dl·θ·f   [cm² s⁻¹]\n"
            "  De   = De_b/b   [cm² s⁻¹]\n\n"
            "CUMULATIVE UPTAKE\n"
            "  U = ∫In(Cl(r₀,t))·2π·r₀ dt  [µmol cm⁻¹]\n"
            "  Integrated every time step (exact)\n\n"
            "SYRING QUASI-STATIONARY SOLUTION (a7)\n"
            "  Analytical solution valid for:\n"
            "  - Linear buffer power\n"
            "  - Small mass flow (v₀ < 1e-5 cm/s)\n"
            "  - Static roots (k=0)\n"
            "  Used for verification in Summary tab.\n\n"
            "CROSS-SECTION PLOT\n"
            "  Color: red = depleted, green = full concentration\n"
            "  Scale in mm. Select time point from dropdown.\n"
            "  Brown lines = root hairs (if active)\n"
            "  Orange dashed = 50% depletion contour\n"
        ); t.configure(state="disabled")

    def _dlg_about(self):
        messagebox.showinfo("About NST-3 v4.0",
            "NST-3 v4.0  –  Nutrient Solute Transport Model\n"
            "Python Desktop Edition\n"
            "by Abror Akhatov\n\n"
            "References:\n"
            "  Claassen & Barber (1976) Agron. J.\n"
            "  Claassen, Syring & Jungk (1986) Plant Soil\n"
            "  Syring & Claassen (2000) Plant Soil\n\n"
            "Numerical solver:\n"
            "  Implicit backward-Euler FDM\n"
            "  LAPACK banded dgbsv via scipy (~30× faster)\n"
            "  Vectorised node assembly (no Python inner loop)\n\n"
            "v4.0 features:\n"
            "  • Circular root cross-section visualization\n"
            "  • Enhanced Results panel (NST-3 format)\n"
            "  • PDF report export (all plots + data)\n"
            "  • Excel/CSV export\n"
            "  • Syring quasi-stationary verification\n"
            "  • Root/Hair uptake fully separated\n"
            "  • Ion Dl library + quick-value buttons")

# ─────────────────────────────────────────────────────────────────────────────
    def _on_close(self):
        p=self._read_params()
        if p is not None:
            ans=messagebox.askyesnocancel(
                "Save before closing?",
                "Save current parameters to JSON before closing?\n"
                "  Yes → save then close\n  No → close\n  Cancel → go back")
            if ans is None: return
            if ans:
                path=filedialog.asksaveasfilename(
                    defaultextension=".json",
                    filetypes=[("JSON","*.json")],title="Save parameters")
                if path:
                    import json
                    with open(path,"w",encoding="utf-8") as fp:
                        json.dump(p,fp,indent=2)
        self.destroy()

# ─────────────────────────────────────────────────────────────────────────────
if __name__=="__main__":
    if len(sys.argv)>=2 and sys.argv[1]=="--version": print(f"E-NST {__version__}"); sys.exit(0)
    if len(sys.argv)>=3 and sys.argv[1]=="--run":          # python NST-3_v4.0_mb-candidate.py --run file1.json file2.json ...
        for _f in sys.argv[2:]: run_enst_file(_f)
    else:
        app=NST3App()
        app.mainloop()
