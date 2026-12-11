"""E-NST 1.0, paper 1, second round (10 Dec 2026): P4b (single-pair reverse modelling at 60 h and profile runs at 48 and 60 h) and P7 (single cylindrical root).
P3b (Hofbauer hairs, 6 runs) is run with scripts/run_paper1_packages.py P3b_hofbauer.
Usage: python scripts/run_paper1_round2.py   (resumable; ~265 s per call)"""
import sys, os, json, csv, time, math, re
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import run_paper1_packages as rp
import run_paper1_P4_revmod as p4
enst=rp.enst; ROOT=rp.ROOT; OUT=rp.OUT; T0=time.time()
VESSEL_PER_CM_ROOT=3.1*13.85/(2*math.pi*0.0073)      # = 936.07 cm root per vessel
C_NH4={"untreated":6.9795,"high":18.4275}; C_HCL=p4.CHCL
def ext_fit(variant,soil):
    """C of the own pair (form one_value), range theta*c_l ... 5 x C-HCl, tolerance 1 % of the measured increment, started once from each bound"""
    g=lambda C: p4.inc_of(soil,"one_value",C if soil=="untreated" else 0,C if soil=="high" else 0,variant)
    return p4.search(g,p4.THETA*p4.CLI[soil],5*C_HCL[soil],p4.TARGET[soil],p4.TOL_FRAC*p4.TARGET[soil])
def p4b():
    fits={}; ff=os.path.join(OUT,"P4b_fits.json")
    if os.path.exists(ff): fits=json.load(open(ff))
    for variant in ("start2.5","start2"):                 # 60 h (new fits) and 48 h (check of the values given by Rolf: 13.08 and 32.42)
        for soil in ("untreated","high"):
            k=f"{variant}|{soil}"
            if k not in fits: fits[k]=ext_fit(variant,soil); json.dump(fits,open(ff,"w"),indent=1,default=float); print("fit",k,fits[k].get("C"),f"{time.time()-T0:.0f}s",flush=True)
    return fits
def p4b_runs(fits):
    pk="P4b_revmod"; ind=os.path.join(ROOT,"inputs_paper1",pk); os.makedirs(ind,exist_ok=True); rows=[]
    # start 48 h: C of Rolf (13.08, 32.42) are used as given; they are compared with our fit in the sheet
    C={("start2","untreated"):13.08,("start2","high"):32.42,("start2.5","untreated"):fits["start2.5|untreated"]["C"],("start2.5","high"):fits["start2.5|high"]["C"]}
    for variant in ("start2","start2.5"):
        for soil in ("untreated","high"):
            Cu=C[(variant,"untreated")] if soil=="untreated" else 0.; Ch=C[(variant,"high")] if soil=="high" else 0.
            d=p4.make_input(soil,"one_value",Cu,Ch,variant); name=f"revmod_{soil}_one_value_{variant}"; d["run_name"]=name
            fn=os.path.join(ind,name+".json"); json.dump(d,open(fn,"w"),indent=1)
            row,_=rp.evaluate(fn,pk); row["C_used"]=C[(variant,soil)]; row["C_over_C_NH4OAc"]=row["C_used"]/C_NH4[soil]; row["C_over_C_HCl"]=row["C_used"]/C_HCL[soil]; rows.append(row)
    return rows
def fit_table(fits):
    rows=[]
    for k,v in fits.items():
        variant,soil=k.split("|"); rows.append(dict(start={"start2":"48 h (2 DAP)","start2.5":"60 h (2.5 DAP)"}[variant],soil=soil,target_increment_per_vessel=p4.TARGET[soil],solved=v.get("solved"),C_fitted=v.get("C"),C_from_lower_start=v.get("C_from_lower"),C_from_upper_start=v.get("C_from_upper"),unique_within_1pct=v.get("unique"),
        increment_at_C=v.get("inc_at_C"),increment_at_lower_bound=v.get("inc_lo"),increment_at_upper_bound=v.get("inc_hi"),C_NH4OAc=C_NH4[soil],C_HCl=C_HCL[soil],C_over_C_NH4OAc=(v["C"]/C_NH4[soil] if v.get("C") else None),C_over_C_HCl=(v["C"]/C_HCL[soil] if v.get("C") else None)))
    return rows
# ---------------- P7 ----------------
_trap=np.trapezoid if hasattr(np,"trapezoid") else np.trapz
def prof_csv(path,day):
    d=[];Cl=[];dc=[]
    for r in csv.DictReader(open(path)):
        if abs(float(r["DAP"])-day)<1e-6: d.append(float(r["distance_from_root_surface_cm"])); Cl.append(float(r["Cl_umol_per_cm3"])); dc.append(float(r["change_of_c_umol_per_cm3_soil"]))
    return np.array(d),np.array(Cl),np.array(dc)
def depletion_measures(d_cm,dc,weight,norm,cut=0.031,top=1.0):
    """dc per cm3 soil; weight = 1 (planar) or r0+d (cylinder, r in cm); amount per cm2 of ROOT SURFACE between cut and top (cm) = int dc*weight dd / norm; mean depletion distance (dC-weighted, plain distance); dC max beyond the cut (umol per 100 g)"""
    g=np.linspace(cut,top,4000); y=np.interp(g,d_cm,dc); w=weight(g)
    return dict(amount_per_cm2_root_surface=float(_trap(y*w,g))/norm,mean_depletion_distance_mm=float(_trap(g*y,g)/_trap(y,g))*10.,dCmax_umol_100g=float(y.max()*100/rp.RHO),dC_at_cut_umol_100g=float(y[0]*100/rp.RHO))
def p7():
    pk="P7_cylinder_A"; sd=os.path.join(OUT,pk,"series"); os.makedirs(sd,exist_ok=True); rows=[]
    P1={r["run"]:r for r in csv.DictReader(open(os.path.join(OUT,"P1_main_summary.csv")))}
    pc=os.path.join(OUT,"partial",pk); os.makedirs(pc,exist_ok=True)
    for f in sorted(os.listdir(os.path.join(ROOT,"inputs_paper1",pk))):
        if not f.endswith(".json"): continue
        stem=f[:-5]; cf=os.path.join(pc,stem+".json")
        if os.path.exists(cf): rows.append(json.load(open(cf))); continue
        if time.time()-T0>265: print("time budget reached; start again"); return None
        path=os.path.join(ROOT,"inputs_paper1",pk,f); d=json.load(open(path,encoding="utf-8")); p=enst._apply_buffer_pairs(enst.enst_to_flat(d))
        m=re.match(r"cylA_(low|untreated|high)_(NH4OAc|HCl)_(one_value|measured_points|freundlich)_start3",stem); soil,pool,form=m.groups(); p1name=f"main_{soil}_{pool}_{form}_a3.1_start3"; b=P1[p1name]
        r=enst.run_enst_file(path,sd,quiet=True); st=float(p["start_DAP"]); t=np.asarray(r["t"]); at=lambda k,day: float(np.interp(day-st,t,np.asarray(r[k])))
        mbl=open(os.path.join(sd,stem+"_massbalance.txt")).read().strip(); mbe=float(re.search(r"error\s+(-?[\d.eE+-]+)\s*%",mbl).group(1))
        V=VESSEL_PER_CM_ROOT; u4=at("cum_uptake",4)*V; u7=at("cum_uptake",7)*V; inc=u7-u4; hair7=at("cum_uptake_hair",7)*V
        pf=os.path.join(sd,stem+"_profiles.csv"); dist,Cl,dc=prof_csv(pf,7.0); ci=float(p["Cli"]); r0=float(p["r0"])
        cyl=depletion_measures(dist,dc,lambda g: r0+g,r0)                                          # per cm2 of root surface (cylinder: int dc (r0+d) dd / r0)
        d1,Cl1,dc1=prof_csv(os.path.join(OUT,"P1_main","series",p1name+"_profiles.csv"),7.0); pl=depletion_measures(d1,dc1,lambda g: np.ones_like(g),3.1)   # planar: per cm2 of plane / A_r/A_p
        mfi=float(r["cum_massflow"][-1]); cu=float(r["cum_uptake"][-1])
        row=dict(package=pk,run=stem,soil=soil,pool=pool,form=form,matching_P1_run=p1name,start_DAP=st,r0=r0,r1=float(p["r1"]),v0=float(p["v0"]),Imax_given=float(r["imax_given"]),Imax_eff=float(r["imax_effective"]),AhAr=float(r["hair_ratio"]),Km=float(p["Km"]),Cmin=float(p["Cmin"]),boundary=str(p.get("outer_r1")),nodes=int(p.get("_sim_n_nodes",800)),steps=int(r.get("n_steps_used",0)),
            mass_balance_error_pct=mbe,mass_balance_line=mbl,uptake_4DAP_per_vessel=u4,uptake_7DAP_per_vessel=u7,increment_4_7_per_vessel=inc,increment_4_7_P1_per_vessel=float(b["increment_4_7_model_per_vessel"]),increment_4_7_measured_per_vessel=rp.MEAS_INC[soil],
            increment_ratio_P7_over_P1=inc/float(b["increment_4_7_model_per_vessel"]),increment_diff_P7_minus_P1=inc-float(b["increment_4_7_model_per_vessel"]),
            hair_share_7DAP_P7=hair7/u7,hair_share_7DAP_P1=float(b["uptake_hair_7_per_vessel"])/float(b["uptake_7DAP_per_vessel"]),
            massflow_share_7DAP_P7_pct=100*mfi/cu,
            Cl_r1_over_Cli_minus1_7DAP=float(Cl[-1]/ci-1.),
            **{f"P7_{k}":v for k,v in cyl.items()},**{f"P1_{k}":v for k,v in pl.items()})
        row["amount_ratio_P7_over_P1"]=row["P7_amount_per_cm2_root_surface"]/row["P1_amount_per_cm2_root_surface"]; row["mean_distance_diff_P7_minus_P1_mm"]=row["P7_mean_depletion_distance_mm"]-row["P1_mean_depletion_distance_mm"]
        json.dump(row,open(cf,"w")); rows.append(row); print("P7",stem,round(inc,2),f"{time.time()-T0:.0f}s",flush=True)
    return rows
def massflow_check():
    """planar P1 runs: reported cum_massflow (v0 C0 A_r/A_p) against the share it should have (reported / A_r/A_p); uptake and mass balance are not affected"""
    rows=[]
    for f in sorted(os.listdir(os.path.join(ROOT,"inputs_paper1","P1_main"))):
        d=json.load(open(os.path.join(ROOT,"inputs_paper1","P1_main",f),encoding="utf-8")); p=enst._apply_buffer_pairs(enst.enst_to_flat(d)); a=float(p.get("root_surface_per_plane_a",1.0))
        r=enst.solve_nst3(dict(p),n_nodes=800,n_steps=2000,out_days=[0.,1.,4.]); cm=float(r["cum_massflow"][-1]); cu=float(r["cum_uptake"][-1])
        t=np.asarray(r["t"])*86400.; ref=float(_trap(float(p["v0"])*np.asarray(r["C_r0"]),t))
        rows.append(dict(run=f[:-5],A_r_over_A_p=a,reported_cum_massflow_per_cm2_plane=cm,independent_v0_int_C0_dt=ref,ratio_reported_over_independent=cm/ref,share_reported_pct=100*cm/cu,share_corrected_pct=100*cm/a/cu))
    return rows
def write_csv(path,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r)); 
    with open(path,"w",newline="",encoding="utf-8") as fp:
        w=csv.DictWriter(fp,fieldnames=keys); w.writeheader(); [w.writerow(r) for r in rows]
def main():
    fits=p4b()
    if not os.path.exists(os.path.join(OUT,"P4b_revmod_summary.csv")):
        rows=p4b_runs(fits); write_csv(os.path.join(OUT,"P4b_revmod_summary.csv"),rows); write_csv(os.path.join(OUT,"P4b_fits_table.csv"),fit_table(fits)); print("P4b done",flush=True)
    rows=p7()
    if rows is None: return
    write_csv(os.path.join(OUT,"P7_cylinder_A_summary.csv"),rows)
    if not os.path.exists(os.path.join(OUT,"massflow_check_planar.csv")): write_csv(os.path.join(OUT,"massflow_check_planar.csv"),massflow_check())
    print("round 2 finished in",round(time.time()-T0),"s")
if __name__=="__main__": main()
