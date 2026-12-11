"""E-NST 1.0, paper 1: run the packages P1, P2, P3, P5, P6 (input files in inputs_paper1/) and evaluate every run.
Usage:   python scripts/run_paper1_packages.py            (all packages)
         python scripts/run_paper1_packages.py P1_main P2_start_hairs
The script is resumable: every finished run is cached in results_paper1/partial/<package>/<run>.json; it stops after ~265 s and is started again.
Outputs: results_paper1/<package>/series/<run>_timeseries.csv, _profiles.csv, _massbalance.txt (written by E-NST itself) and results_paper1/<package>_summary.csv.
Nothing in the input files is changed. Uptake is per cm2 of PLANE (planar runs); 'per vessel' = x 13.85 cm2.
Measured plant uptake enters only as the increment 4 -> 7 DAP (low -1.3, untreated 13.4, high 65.2 umol per vessel)."""
import sys, os, json, math, time, csv, re, glob, importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
spec=importlib.util.spec_from_file_location("enst",os.path.join(ROOT,"src","E-NST_1.0.py")); enst=importlib.util.module_from_spec(spec); sys.modules["enst"]=enst; spec.loader.exec_module(enst)
RHO=1.35; AREA=13.85; XMAX=10.0; CUTS=(0.31,0.9); SPLIT_MM=10.75
MEAS_INC={"low":-1.3,"untreated":13.4,"high":65.2}      # umol per vessel, 4 -> 7 DAP, seed-K corrected (Kuchenbuch 1983)
PACKAGES=["P1_main","P2_start_hairs","P3_surface_hairs","P5_soil_sensitivity","P6_closure_kinetics"]
OUT=os.path.join(ROOT,"results_paper1")
_trap=np.trapezoid if hasattr(np,"trapezoid") else np.trapz
def load_meas(level,pool,day):
    """Measured profile (distance_mm, dC in umol per 100 g); columns read BY NAME (day-4 files: distance_mm, Kexch_umol_100g, dC_umol_100g)."""
    f=os.path.join(ROOT,"data",f"{level}_{pool}_d{day}.csv")
    if not os.path.exists(f): return None
    with open(f,newline="") as fp: rd=list(csv.reader(fp))
    head=[h.strip() for h in rd[0]]; ix=head.index("distance_mm"); iy=head.index("dC_umol_100g")
    a=np.array([[float(r[ix]),float(r[iy])] for r in rd[1:] if r and r[0].strip()]); o=np.argsort(a[:,0]); return a[o,0],a[o,1]
def measures(level,pool,day,x_mm,dC_mod,cut):
    """dC ratio, depleted-amount ratio, difference of the mean depletion distance, ME, nRMSE = RMSE / largest measured dC (points between cut and 10 mm; model interpolated)."""
    m=load_meas(level,pool,day)
    if m is None: return {}
    xm,ym=m; sel=(xm>=cut)&(xm<=XMAX); xm,ym=xm[sel],ym[sel]; yp=np.interp(xm,x_mm,dC_mod); conv=RHO/1000.
    A=lambda y: float(_trap(y,xm))*conv; cen=lambda y: float(_trap(xm*y,xm)/_trap(y,xm)); rmse=math.sqrt(float(np.mean((yp-ym)**2)))
    return dict(n_points=int(len(xm)),dCmax_meas=float(ym.max()),dCmax_model=float(yp.max()),dC_ratio=float(yp.max()/ym.max()),amount_meas=A(ym),amount_model=A(yp),amount_ratio=A(yp)/A(ym),
                mean_depletion_distance_meas=cen(ym),mean_depletion_distance_model=cen(yp),mean_depletion_distance_diff=cen(yp)-cen(ym),mean_error=float(np.mean(yp-ym)),nRMSE=rmse/float(ym.max()))
def parse_name(stem):
    lev=re.search(r"(?:^|_)(low|untreated|high)(?:_|$)",stem).group(1); pool="revmod" if stem.startswith("revmod") else ("HCl" if "_HCl" in stem else "NH4OAc")
    form=next((f for f in ("measured_points","one_value","freundlich2pt","freundlich") if f in stem),"freundlich"); return lev,pool,form
def release_split(x_cm,dc_cm3):
    """Soil release (umol per cm2 plane) between 0 and 10.75 mm and between 10.75 mm and the end of the slab; dc = c_i - c(x) per cm3 soil.
    Same cell volumes as mass_balance() of E-NST (faces at the node midpoints, last node = outer boundary), so that the two parts add up to the uptake; the cell that contains 10.75 mm is split in proportion."""
    xs=np.asarray(x_cm,float); ys=np.asarray(dc_cm3,float); rf=0.5*(xs[:-1]+xs[1:]); f=np.r_[xs[0],rf]; m=ys[:-1]*np.diff(f); cum=np.r_[0.,np.cumsum(m)]
    c1=float(np.interp(SPLIT_MM/10.,f,cum)); return c1,float(cum[-1]-c1)
def evaluate(path,pkg):
    stem=os.path.splitext(os.path.basename(path))[0]; d=json.load(open(path,encoding="utf-8")); p0=enst.enst_to_flat(d); lev,pool,form=parse_name(stem)
    sd=os.path.join(OUT,pkg,"series"); os.makedirs(sd,exist_ok=True)
    r=enst.run_enst_file(path,sd,quiet=True); p=enst._apply_buffer_pairs(dict(p0)); t=np.asarray(r["t"]); st=float(p["start_DAP"])
    at=lambda k,day: float(np.interp(day-st,t,np.asarray(r[k])))
    mbf=os.path.join(sd,stem+"_massbalance.txt"); mbl=open(mbf).read().strip() if os.path.exists(mbf) else ""
    mberr=float(re.search(r"error\s+(-?[\d.eE+-]+)\s*%",mbl).group(1)) if mbl else float("nan")
    row=dict(package=pkg,run=stem,soil=lev,pool=pool,form=form,start_DAP=st,a_Ar_Ap=float(p.get("root_surface_per_plane_a",1.0)),Imax_given=float(r["imax_given"]),Imax_eff=float(r["imax_effective"]),
             Km=float(p["Km"]),Cmin=float(p["Cmin"]),v0=float(p["v0"]),theta=float(p["theta"]),r0=float(p["r0"]),AhAr=float(r["hair_ratio"]),boundary=str(p.get("outer_r1")),
             nodes=int(p.get("_sim_n_nodes",800)),steps=int(r.get("n_steps_used",0)),mass_balance_error_pct=mberr,mass_balance_line=mbl)
    u4=at("cum_uptake",4.0) if st<4.0 else float("nan"); u7=at("cum_uptake",7.0); ur7=at("cum_uptake_root",7.0); uh7=at("cum_uptake_hair",7.0)
    inc=u7-u4; meas=MEAS_INC[lev]
    row.update(uptake_4DAP_per_vessel=u4*AREA,uptake_7DAP_per_vessel=u7*AREA,uptake_root_7_per_vessel=ur7*AREA,uptake_hair_7_per_vessel=uh7*AREA,increment_4_7_model_per_vessel=inc*AREA,
               increment_4_7_measured_per_vessel=meas,increment_4_7_diff_per_vessel=inc*AREA-meas,increment_4_7_ratio=(inc*AREA/meas if meas>1 else float("nan")),Cl_root_7=at("C_r0",7.0),Cli=float(p["Cli"]))
    root0=0.; ci=float(enst.buffer_total_at(p,p["Cli"])); profs={}
    for k,td in enumerate(r["profile_t"]):
        day=round(float(td)+st,6)
        if day<3.99: continue
        x=np.asarray(r["profile_r"][k])-root0; Cl=np.asarray(r["profile_Cl"][k]); dc=ci-np.asarray(enst.buffer_total_at(p,Cl)); dC100=dc*100./RHO
        profs[day]=(x,dc,dC100); a1,a2=release_split(x,dc)
        for dd in (4.0,7.0):
            if abs(day-dd)<1e-6:
                row[f"release_0_10.75mm_{dd:g}DAP_per_vessel"]=a1*AREA; row[f"release_10.75_18mm_{dd:g}DAP_per_vessel"]=a2*AREA; row[f"release_sum_{dd:g}DAP_per_vessel"]=(a1+a2)*AREA
                row[f"release_sum_over_uptake_{dd:g}DAP"]=(a1+a2)/(u4 if dd==4.0 else u7) if (u4 if dd==4.0 else u7)>0 else float("nan")
        for dd in (4.0,7.0):
            if abs(day-dd)<1e-6 and (dd==7.0 or pool=="NH4OAc"):
                for cut in CUTS:
                    for kk,v in measures(lev,pool,f"{dd:g}",x*10.,dC100,cut).items(): row[f"{kk}@d{dd:g}@{cut}"]=v
    row["inflow_r1"]=float(np.asarray(r.get("inflow_r1",0.0)).ravel()[-1]) if r.get("inflow_r1") is not None else 0.0
    return row,profs
def run_package(pkg,t0,budget=265.):
    files=sorted(glob.glob(os.path.join(ROOT,"inputs_paper1",pkg,"*.json"))); pc=os.path.join(OUT,"partial",pkg); os.makedirs(pc,exist_ok=True); rows=[]; done=True
    for i,f in enumerate(files):
        stem=os.path.splitext(os.path.basename(f))[0]; cf=os.path.join(pc,stem+".json")
        if os.path.exists(cf): rows.append(json.load(open(cf))); continue
        if time.time()-t0>budget: done=False; continue
        row,_=evaluate(f,pkg); json.dump(row,open(cf,"w")); rows.append(row); print(f"[{pkg} {i+1}/{len(files)}] {stem}  inc {row['increment_4_7_model_per_vessel']:.3g}  mb {row['mass_balance_error_pct']:.4f}%  ({time.time()-t0:.0f}s)",flush=True)
    if done:
        keys=list(dict.fromkeys(k for r in rows for k in r))
        with open(os.path.join(OUT,pkg+"_summary.csv"),"w",newline="",encoding="utf-8") as fp:
            w=csv.DictWriter(fp,fieldnames=keys); w.writeheader(); [w.writerow(r) for r in rows]
        print("package finished:",pkg,len(rows),"runs",flush=True)
    return done
def main():
    pk=sys.argv[1:] or PACKAGES; t0=time.time(); os.makedirs(OUT,exist_ok=True)
    for pkg in pk:
        if not run_package(pkg,t0): print("time budget reached; start the script again to continue"); return
    print("all requested packages finished in",round(time.time()-t0),"s")
if __name__=="__main__": main()
