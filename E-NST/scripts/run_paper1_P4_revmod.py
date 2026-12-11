"""E-NST 1.0, paper 1, package P4: reverse modelling (C-RevMod).
Question: which total concentration C at the untreated and the high level makes the simulated uptake increment 4 -> 7 DAP equal to the measured one (13.4 and 65.2 umol per vessel)?
Rules of the package (README_packages): low is not fitted, its C is fixed at the HCl pair (0.112, 21.06). Single pair: untreated and high separately (own pair, form one_value).
Segmented (measured_points) and Freundlich: untreated and high are fitted together (low pair fixed), the curve must rise with c_l.
Search range for C: from C at the next lower level to 5 x C-HCl of the same level. Tolerance 1 % of the measured increment. The search is started once from each bound (two Illinois searches, one from each end).
If no C in the range reproduces the increment, this is reported together with the increment at the upper bound.
Then the three soils are run with the fitted pairs (9 runs revmod_{soil}_{form}); refits (single pair only; a = 1.6, a = 1, no hairs, start 2 DAP).
Usage: python scripts/run_paper1_P4_revmod.py     (resumable, ~265 s per call; every evaluation is cached in results_paper1/partial/P4_evals.json)"""
import sys, os, json, time, copy, csv, importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
sys.path.insert(0,HERE)
import run_paper1_packages as rp
enst=rp.enst
OUT=rp.OUT; AREA=rp.AREA; TARGET={"untreated":13.4,"high":65.2}; TOL_FRAC=0.01
CLI={"low":0.112,"untreated":0.62,"high":5.44}; CHCL={"low":21.06,"untreated":25.11,"high":38.745}; C_LOW=CHCL["low"]
BUDGET=265.; T0=time.time()
CACHE_F=os.path.join(OUT,"partial","P4_evals.json"); os.makedirs(os.path.dirname(CACHE_F),exist_ok=True)
CACHE=json.load(open(CACHE_F)) if os.path.exists(CACHE_F) else {}
class OutOfTime(Exception): pass
def template(soil):
    return json.load(open(os.path.join(ROOT,"inputs_paper1","P1_main",f"main_{soil}_HCl_one_value_a3.1_start3.json"),encoding="utf-8"))
def make_input(soil,form,Cu,Ch,variant="main"):
    d=template(soil); C={"low":C_LOW,"untreated":Cu,"high":Ch}
    if form=="one_value": buf={"model":"one_value","through_origin":True,"pairs":[{"cl":CLI[soil],"c":C[soil]}]}
    else:
        pairs=[{"cl":CLI[k],"c":C[k]} for k in ("low","untreated","high")]
        buf={"model":form,"through_origin":form=="measured_points","pairs":pairs}
    d["soil_transport"]["buffer"]=buf; run=d["run"]
    if variant=="a1.6": run["surface_ratio_Ar_Ap"]=1.6
    elif variant=="a1": run["surface_ratio_Ar_Ap"]=1.0
    elif variant=="nohairs": d["root_morphology"]["root_hairs"]["include"]=False
    elif variant=="start2": run["start_DAP"]=2.0
    elif variant=="start2.5": run["start_DAP"]=2.5
    d["run_name"]=f"revmod_{soil}_{form}"+("" if variant=="main" else "_"+variant); return d
def increment(d):
    """simulated uptake increment 4 -> 7 DAP, umol per vessel (solver called directly; same call as run_enst_file)"""
    p=enst._apply_buffer_pairs(enst.enst_to_flat(d)); st=float(p["start_DAP"])
    od=[float(x) for x in str(p.get("_sim_out_days","")).replace(";",",").split(",") if x.strip()]
    r=enst.solve_nst3(dict(p),n_nodes=int(p.get("_sim_n_nodes",800)),n_steps=int(p.get("_sim_n_steps",2000)),out_days=([0.]+od) if od else None)
    t=np.asarray(r["t"]); u=np.asarray(r["cum_uptake"]); return float((np.interp(7-st,t,u)-np.interp(4-st,t,u))*AREA)
def inc_of(soil,form,Cu,Ch,variant):
    key=f"{variant}|{form}|{soil}|{Cu:.6f}|{Ch:.6f}" if form!="one_value" else f"{variant}|one_value|{soil}|{Cu if soil=='untreated' else Ch:.6f}"
    if key in CACHE: return CACHE[key]
    if time.time()-T0>BUDGET: raise OutOfTime()
    v=increment(make_input(soil,form,Cu,Ch,variant)); CACHE[key]=v; json.dump(CACHE,open(CACHE_F,"w")); return v
def search(g,lo,hi,target,tol):
    """Illinois (regula falsi) search for g(C)=target; start='lo' or 'hi'; g monotone increasing assumed (checked at the bounds). Returns dict."""
    glo,ghi=g(lo),g(hi); res=dict(inc_lo=glo,inc_hi=ghi)
    if not (glo-tol<=target<=ghi+tol) :
        res.update(solved=False,reason=("target above the increment at the upper bound" if target>ghi else "target below the increment at the lower bound")); return res
    out={}
    for start in ("lo","hi"):
        a,b,fa,fb=(lo,hi,glo-target,ghi-target) if start=="lo" else (hi,lo,ghi-target,glo-target); side=0; n=0; C=a; fc=fa
        while abs(fc)>tol and n<40:
            C=(a*fb-b*fa)/(fb-fa) if abs(fb-fa)>1e-300 else 0.5*(a+b)
            if n>=10: C=0.5*(a+b)
            fc=g(C)-target; n+=1
            if fc*fb>0: b,fb=C,fc; (fa:=fa/2.) if side==-1 else None; side=-1
            else: a,fa=C,fc; (fb:=fb/2.) if side==1 else None; side=1
        out[start]=(C,fc+target,n)
    res.update(solved=True,C_from_lower=out["lo"][0],C_from_upper=out["hi"][0],C=0.5*(out["lo"][0]+out["hi"][0]),inc_at_C=out["lo"][1],iterations_lo=out["lo"][2],iterations_hi=out["hi"][2],
               unique=abs(out["lo"][0]-out["hi"][0])<=0.01*out["lo"][0]); return res
THETA=0.25
def fit(form,variant):
    """returns dict with fitted Cu, Ch and diagnostics (rules of the README: range from C at the next lower level to 5 x C-HCl).
    When the untreated level is not solved, the high search uses C-HCl of the untreated level (25.11) as its lower bound (flagged in 'note').
    For the single pair an additional search outside the specified range is stored under 'extended' (lower bound theta*c_l, i.e. b >= theta): supplementary, not a package result."""
    info={}
    if form=="one_value":
        g_u=lambda C: inc_of("untreated","one_value",C,0,variant); g_h=lambda C: inc_of("high","one_value",0,C,variant)
        r_u=search(g_u,C_LOW,5*CHCL["untreated"],TARGET["untreated"],TOL_FRAC*TARGET["untreated"]); info["untreated"]=r_u
        Cu=r_u.get("C"); lo_h=Cu if Cu is not None else CHCL["untreated"]
        r_h=search(g_h,lo_h,5*CHCL["high"],TARGET["high"],TOL_FRAC*TARGET["high"]); 
        if Cu is None: r_h["note"]="lower bound = C-HCl of the untreated level (untreated not solved)"
        info["high"]=r_h
        for soil,g in (("untreated",g_u),("high",g_h)):
            if not info[soil]["solved"]: info[soil]["extended"]=search(g,THETA*CLI[soil],5*CHCL[soil],TARGET[soil],TOL_FRAC*TARGET[soil])
        return info
    Cu,Ch=CHCL["untreated"],CHCL["high"]; hist=[]
    r_u=search(lambda C: inc_of("untreated",form,C,Ch,variant),C_LOW,5*CHCL["untreated"],TARGET["untreated"],TOL_FRAC*TARGET["untreated"]); info["untreated"]=r_u
    if not r_u["solved"]:
        r_h=search(lambda C: inc_of("high",form,CHCL["untreated"],C,variant),CHCL["untreated"],5*CHCL["high"],TARGET["high"],TOL_FRAC*TARGET["high"]); r_h["note"]="untreated not solved: untreated pair fixed at C-HCl (25.11), lower bound of high = 25.11"; info["high"]=r_h; return info
    for cyc in range(4):
        r_u=search(lambda C: inc_of("untreated",form,C,Ch,variant),C_LOW,5*CHCL["untreated"],TARGET["untreated"],TOL_FRAC*TARGET["untreated"])
        if not r_u["solved"]: info["untreated"]=r_u; info["high"]=dict(solved=False,reason="untreated not solved in the cycle"); return info
        Cu2=r_u["C"]; r_h=search(lambda C: inc_of("high",form,Cu2,C,variant),Cu2,5*CHCL["high"],TARGET["high"],TOL_FRAC*TARGET["high"])
        if not r_h["solved"]: info["untreated"]=r_u; info["high"]=r_h; return info
        Ch2=r_h["C"]; hist.append((Cu2,Ch2)); done=abs(Cu2-Cu)<0.005*Cu and abs(Ch2-Ch)<0.005*Ch; Cu,Ch=Cu2,Ch2; info["untreated"]=r_u; info["high"]=r_h
        if done: break
    info["cycles"]=len(hist); info["history"]=hist; return info
def main():
    fits_f=os.path.join(OUT,"P4_fits.json"); fits=json.load(open(fits_f)) if os.path.exists(fits_f) else {}
    plan=[("main","one_value"),("main","measured_points"),("main","freundlich"),("a1.6","one_value"),("a1","one_value"),("nohairs","one_value"),("start2","one_value")]
    try:
        for variant,form in plan:
            k=f"{variant}|{form}"
            if k in fits: continue
            fits[k]=fit(form,variant); json.dump(fits,open(fits_f,"w"),indent=1,default=float); print("fit done",k,{s:(fits[k][s].get("C"),fits[k][s].get("solved")) for s in ("untreated","high")},f"({time.time()-T0:.0f}s)",flush=True)
    except OutOfTime:
        print("time budget reached; start again to continue",flush=True); return
    pk="P4_reverse_modelling"; ind=os.path.join(ROOT,"inputs_paper1",pk); os.makedirs(ind,exist_ok=True); rows=[]
    for form in ("one_value","measured_points","freundlich"):
        f=fits[f"main|{form}"]
        for tag,get in (("",lambda s: f[s].get("C") if f[s]["solved"] else None),("_extendedrange",lambda s: (f[s].get("extended") or {}).get("C"))):
            if form!="one_value" and tag: continue
            Cu,Ch=get("untreated"),get("high")
            if Cu is None or Ch is None:
                print("no fitted pair for",form,tag or "(specified range)","-> no runs"); continue
            for soil in ("low","untreated","high"):
                d=make_input(soil,form,Cu,Ch,"main"); d["run_name"]=f"revmod_{soil}_{form}{tag}"; fn=os.path.join(ind,f"revmod_{soil}_{form}{tag}.json"); json.dump(d,open(fn,"w"),indent=1)
                row,_=rp.evaluate(fn,pk); row["C_untreated_fitted"]=Cu; row["C_high_fitted"]=Ch; row["range"]="supplementary: lower bound theta*c_l (outside the specified range)" if tag else "specified"; rows.append(row)
    if rows:
        keys=list(dict.fromkeys(k for r in rows for k in r))
        with open(os.path.join(OUT,pk+"_summary.csv"),"w",newline="",encoding="utf-8") as fp:
            w=csv.DictWriter(fp,fieldnames=keys); w.writeheader(); [w.writerow(r) for r in rows]
    with open(os.path.join(OUT,"P4_fits_table.csv"),"w",newline="",encoding="utf-8") as fp:
        w=csv.writer(fp); w.writerow(["variant","form","soil","range","target_increment_per_vessel","solved","C_fitted","C_from_lower_start","C_from_upper_start","unique_within_1pct","increment_at_C","increment_at_lower_bound","increment_at_upper_bound","C_HCl_pair","C_fitted_over_C_HCl","reason_if_not_solved","note"])
        for k,f in fits.items():
            var,form=k.split("|")
            for soil in ("untreated","high"):
                for rng,s in (("specified",f[soil]),("supplementary theta*c_l..5*C_HCl",f[soil].get("extended"))):
                    if not s: continue
                    w.writerow([var,form,soil,rng,TARGET[soil],s.get("solved"),s.get("C"),s.get("C_from_lower"),s.get("C_from_upper"),s.get("unique"),s.get("inc_at_C"),s.get("inc_lo"),s.get("inc_hi"),CHCL[soil],(s["C"]/CHCL[soil] if s.get("C") else None),s.get("reason"),f[soil].get("note") if rng=="specified" else ""])
    print("P4 finished in",round(time.time()-T0),"s")
if __name__=="__main__": main()
