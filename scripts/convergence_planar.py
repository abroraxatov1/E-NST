"""E-NST 1.0: convergence of the planar paper-1 runs against the number of nodes and time steps (two P1 inputs: nonlinear buffers).
Usage: python scripts/convergence_planar.py     -> results_paper1/convergence_planar.csv (uptake 7 DAP and increment 4->7 DAP per vessel; differences against the finest run)"""
import sys, os, json, csv, time, importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE)
spec=importlib.util.spec_from_file_location("enst",os.path.join(ROOT,"src","E-NST_1.0.py")); enst=importlib.util.module_from_spec(spec); sys.modules["enst"]=enst; spec.loader.exec_module(enst)
CASES=["main_untreated_NH4OAc_freundlich_a3.1_start3","main_high_HCl_measured_points_a3.1_start3"]
GRID=[(400,2000),(800,2000),(1600,2000),(800,500),(800,1000),(800,8000),(1600,8000)]; REF=(1600,8000); A=13.85
rows=[]; t0=time.time()
for c in CASES:
    d=json.load(open(os.path.join(ROOT,"inputs_paper1","P1_main",c+".json"),encoding="utf-8")); p=enst._apply_buffer_pairs(enst.enst_to_flat(d)); st=float(p["start_DAP"]); res={}
    for nn,ns in GRID:
        r=enst.solve_nst3(dict(p),n_nodes=nn,n_steps=ns,out_days=[0.,4.-st,7.-st]); t=np.asarray(r["t"]); u=np.asarray(r["cum_uptake"])
        u4,u7=float(np.interp(4-st,t,u))*A,float(np.interp(7-st,t,u))*A; mb=enst.mass_balance(r,p)["error_pct"]; res[(nn,ns)]=(u7,u7-u4,mb); print(c,nn,ns,round(u7,4),round(time.time()-t0),"s",flush=True)
    for (nn,ns),(u7,inc,mb) in res.items():
        rows.append([c,nn,ns,u7,inc,100*(u7/res[REF][0]-1),100*(inc/res[REF][1]-1),mb])
with open(os.path.join(ROOT,"results_paper1","convergence_planar.csv"),"w",newline="") as fp:
    w=csv.writer(fp); w.writerow(["run","nodes","time_steps","uptake_7DAP_per_vessel","increment_4_7_per_vessel","uptake_7DAP_diff_vs_finest_pct","increment_diff_vs_finest_pct","mass_balance_error_pct"]); w.writerows(rows)
print("written; reference =",REF)
