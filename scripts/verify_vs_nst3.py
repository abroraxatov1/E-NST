"""Verification of E-NST against NST 3.0 (protocol of 25 Nov 2026): runs V1 to V8 with the inputs of the NST 3.0 printouts, no tuning.
Writes results/verification/V1_V8_vs_NST3.xlsx and one profile figure per run. Tolerance fixed before the runs: 5 % for uptake at 4 and 7 d."""
import os, sys, re, math, importlib.util
import numpy as np
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT=os.path.join(ROOT,"results","verification"); os.makedirs(OUT,exist_ok=True)
spec=importlib.util.spec_from_file_location("enst",os.path.join(ROOT,"src","E-NST_1.0.py")); m=importlib.util.module_from_spec(spec); sys.modules["enst"]=m; spec.loader.exec_module(m)
import matplotlib; matplotlib.use("Agg",force=True); import matplotlib.pyplot as plt          # after the program is loaded (it selects TkAgg for the screen)
HT=[[0.025,5.70e-3],[0.05,7.00e-3],[0.075,9.90e-3],[0.1,1.40e-2],[0.125,2.70e-2]]; TOL=0.05; R0=73.; AREA=2*math.pi*R0
# run: (Cli, hairs, Freundlich-b, exponent (None = linear), n of the NST 3.0 run, printout)
RUNS={"V1":(0.112,False,188.,None,80,None),"V2":(0.112,True,188.,None,80,("dep",0)),"V3":(0.620,True,40.5,None,80,("unf",0)),"V4":(0.112,True,62.2,0.5,400,("dep",1)),
      "V5":(0.112,True,40.7,0.3,400,("dep",2)),"V6":(0.620,True,31.89,0.5,80,("unf",1)),"V7":(0.620,True,28.98,0.3,80,("unf",2))}
V1_TARGET=dict(t1=2.41e2,t4=5.68e2,root7=7.73e2,tot7=7.73e2)              # protocol table (the V1 printout itself was not transcribed)
def num(x): return float(x.strip().strip("`").replace(",","."))
def parse_file(path):
    txt=open(path,encoding="utf-8").read(); prof=[]; cur=[]; upt=[]; ucur={}
    for line in txt.split("\n"):
        mm=re.match(r"^\|\s*`?(7[34][.,]\d{3})`?\s*\|(.*)\|\s*$",line)
        if mm: cur.append([num(mm.group(1))]+[num(x) for x in mm.group(2).split("|")]); continue
        if cur: prof.append(np.array(cur)); cur=[]
        mu=re.match(r"^\|\s*(Influx|Inflow|Uptake|Infl\.-Hairs|Upt\.-Hairs|Infl\.-Sum|Upt\.-Sum)\s*\|(.*)\|\s*$",line)
        if mu:
            vals=[num(x) for x in re.findall(r"[-+]?\d[\d.,]*[Ee][-+]?\d+",mu.group(2))][-4:]       # the last four numbers: 0, 1, 4, 7 d (the unit column may stand before or after)
            if len(vals)==4:
                if mu.group(1)=="Influx" and ucur: upt.append(ucur); ucur={}
                ucur[mu.group(1)]=vals
    if cur: prof.append(np.array(cur))
    if ucur: upt.append(ucur)
    uniq=[]
    for u_ in upt:
        if u_.get("Upt.-Sum") and not any(v.get("Upt.-Sum")==u_["Upt.-Sum"] for v in uniq): uniq.append(u_)        # the unfertilized file repeats each table
    return [b_ for b_ in prof if b_.shape[1]==5 and b_.shape[0]>=10],uniq
PROF={}; UPT={}
for key,fn in (("dep","NST3_printouts_depleted_1_2_3.md"),("unf","NST3_printouts_unfertilized_1_2_3.md")): PROF[key],UPT[key]=parse_file(os.path.join(ROOT,"data","nst3",fn))
def params(name,bc="closed"):
    cli,hairs,al,N,n,_=RUNS[name]
    p=dict(Dl=1.98e-5,theta=0.3,f=0.3,v0=2.7e-7,Cli=cli,Imax=1.73e-5,Km=2.63e-2,Cmin=1.1e-3,r0=R0,r1=74.8,t_end=7.,L0=1.,k_growth=0.,grow_type="exp",r_hair=5e-4,hair_lifetime=0.,
           has_hairs=hairs,imax_basis="total_surface",outer_r1=bc,hair_mode="baldwin")
    if hairs: p["hair_table"]=HT
    p.update(buf_type="linear",buf_b=al) if N is None else p.update(buf_type="freundlich",buf_alpha=al,buf_N=N)
    return p
def run(name,nodes,steps=2000,bc="closed"):
    p=params(name,bc); r=m.solve_nst3(dict(p),n_nodes=nodes,n_steps=steps,out_days=[0.,1.,4.,7.]); t=np.asarray(r["t"]); at=lambda k,d: float(np.interp(d,t,np.asarray(r[k])))
    out={f"{c}{d}":at(k,d) for d in (1,4,7) for c,k in (("root","cum_uptake_root"),("hair","cum_uptake_hair"),("tot","cum_uptake"))}; out["Cr0_7"]=at("C_r0",7); out["r"]=r; out["mb"]=m.mass_balance(r,p)["error_pct"]
    gr=np.gradient(np.asarray(r["cum_uptake_root"]),t*86400.); gh=np.gradient(np.asarray(r["cum_uptake_hair"]),t*86400.)           # inflow per cm root [umol cm-1 s-1] from the saved series
    for d in (1,4,7): out[f"inflow_root{d}"]=float(np.interp(d,t,gr)); out[f"inflow_hair{d}"]=float(np.interp(d,t,gh)); out[f"influx_root{d}"]=out[f"inflow_root{d}"]/(2*math.pi*R0)
    out["influx_root0"]=p["Imax"]*(p["Cli"]-p["Cmin"])/(p["Km"]+p["Cli"]-p["Cmin"]); out["inflow_root0"]=out["influx_root0"]*2*math.pi*R0; out["Cr0_1"]=at("C_r0",1); out["Cr0_4"]=at("C_r0",4)
    return out
def target(name):
    if name=="V1": return dict(tot1=V1_TARGET["t1"],tot4=V1_TARGET["t4"],root7=V1_TARGET["root7"],tot7=V1_TARGET["tot7"])
    key,i=RUNS[name][5]; u=UPT[key][i]; g=lambda row,k: u[row][k]       # columns: 0, 1, 4, 7 d
    return dict(tot1=g("Upt.-Sum",1),tot4=g("Upt.-Sum",2),tot7=g("Upt.-Sum",3),root4=g("Uptake",2),root7=g("Uptake",3),hair4=g("Upt.-Hairs",2),hair7=g("Upt.-Hairs",3),
                Cr0_7=PROF[key][i][0,4],influx0=g("Influx",0),influx7=g("Influx",3))
rows=[]; prof_rows=[]; hairrows=[]; infl_rows=[]
for nm in RUNS:
    T=target(nm); n_nst=RUNS[nm][4]; A=run(nm,n_nst); B800=run(nm,800); B=A        # primary: the resolution n of the NST 3.0 run (protocol); 800 nodes only as a check
    def ratio(x,k_e,k_t): return x[k_e]/T[k_t] if T.get(k_t) else float("nan")
    row=dict(run=nm,K_level="depleted" if RUNS[nm][0]<0.2 else "unfertilized",root_hairs="yes" if RUNS[nm][1] else "no",Freundlich_b=RUNS[nm][2],exponent=1.0 if RUNS[nm][3] is None else RUNS[nm][3],n_NST3=n_nst)
    for d,k in ((1,"tot1"),(4,"tot4"),(7,"tot7")): row[f"total_{d}d_NST3"]=T.get(k); row[f"total_{d}d_ENST"]=B[f"tot{d}"]; row[f"total_{d}d_ratio"]=ratio(B,f"tot{d}",k)
    for d in (4,7):
        for part,ke,kt in (("root","root","root"),("hairs","hair","hair")): row[f"{part}_{d}d_NST3"]=T.get(f"{kt}{d}"); row[f"{part}_{d}d_ENST"]=B[f"{ke}{d}"]; row[f"{part}_{d}d_ratio"]=ratio(B,f"{ke}{d}",f"{kt}{d}")
    row["total_7d_ratio_800_nodes"]=ratio(B800,"tot7","tot7"); row["Cl_root_surface_7d_NST3"]=T.get("Cr0_7"); row["Cl_root_surface_7d_ENST"]=B["Cr0_7"]; row["mass_balance_error_pct"]=B["mb"]
    if nm!="V1":
        key,i=RUNS[nm][5]; U=UPT[key][i]
        for di,d in enumerate((0,1,4,7)):
            e=lambda k: A.get(k,float('nan')); infl_rows.append(dict(run=nm,day=d,influx_root_NST3=U['Influx'][di],influx_root_ENST=e(f'influx_root{d}'),influx_ratio=e(f'influx_root{d}')/U['Influx'][di],inflow_root_NST3=U['Inflow'][di],inflow_root_ENST=e(f'inflow_root{d}'),inflow_hairs_NST3=U['Infl.-Hairs'][di],inflow_hairs_ENST=e(f'inflow_hair{d}') if d>0 else float('nan'),Cl_root_surface_ENST=(A['Cr0_%d'%d] if d in (1,4,7) else RUNS[nm][0])))
    chk=[row["total_4d_ratio"],row["total_7d_ratio"]]+[row[k] for k in ("root_4d_ratio","root_7d_ratio","hairs_4d_ratio","hairs_7d_ratio") if row[k]==row[k]]
    row["within_5pct_total"]="yes" if all(abs(x-1)<TOL for x in chk[:2]) else "no"; row["within_5pct_all_parts"]="yes" if all(abs(x-1)<TOL for x in chk) else "no"; rows.append(row)
    if nm!="V1":
        key,i=RUNS[nm][5]; Tp=PROF[key][i]; r=B["r"]; pt=np.asarray(r["profile_t"]); cli=RUNS[nm][0]
        fig,ax=plt.subplots(1,2 if RUNS[nm][3] is not None else 1,figsize=(11 if RUNS[nm][3] is not None else 6,4)); ax=np.atleast_1d(ax)
        for col,day,c in ((2,1.,"#1f77b4"),(3,4.,"#ff7f0e"),(4,7.,"#2ca02c")):
            k=int(np.argmin(abs(pt-day))); x=(np.asarray(r["profile_r"][k])-R0)*10.; Cl=np.asarray(r["profile_Cl"][k]); xn=(Tp[:,0]-R0)*10.
            ax[0].plot(x,Cl/cli,color=c,label=f"E-NST {day:g} d"); ax[0].plot(xn,Tp[:,col]/cli,"o",color=c,ms=4,label=f"NST3 {day:g} d")
            dev=float(np.max(np.abs(np.interp(Tp[:,0],np.asarray(r["profile_r"][k]),Cl)-Tp[:,col])/cli)); prof_rows.append(dict(run=nm,day=day,max_abs_dCl_over_Cli=dev))
            if RUNS[nm][3] is not None:
                al,N=RUNS[nm][2],RUNS[nm][3]; ax[1].plot(x,al*np.maximum(Cl,0)**N,color=c); ax[1].plot(xn,al*Tp[:,col]**N,"o",color=c,ms=4)
        ax[0].set_xlim(0,max(8,(Tp[-1,0]-R0)*10)); ax[0].set_xlabel("distance from root surface [mm]"); ax[0].set_ylabel("Cl / Cli"); ax[0].set_title(f"{nm}: concentration in solution"); ax[0].legend(fontsize=7)
        if RUNS[nm][3] is not None: ax[1].set_xlim(0,max(8,(Tp[-1,0]-R0)*10)); ax[1].set_xlabel("distance from root surface [mm]"); ax[1].set_ylabel("C = b Cl^a  [µmol per cm3 soil]"); ax[1].set_title(f"{nm}: soil concentration")
        fig.tight_layout(); fig.savefig(os.path.join(OUT,f"profiles_{nm}.png"),dpi=120); plt.close(fig)
# hair surface per segment from the r_h1 table (NST 3.0 input) as computed by E-NST
dp=0.; Ltot=0.
for d,r1h in HT:
    N=((R0+d)**2-(R0+dp)**2)/(r1h**2*(d-dp)); hairrows.append(dict(segment_to_cm=d,r_h1_cm=r1h,hairs_per_cm_root=N,hair_length_cm_per_cm_root=N*(d-dp),hair_surface_cm2_per_cm_root=2*math.pi*5e-4*N*(d-dp))); Ltot+=N*(d-dp); dp=d
AhAr=5e-4*Ltot/R0
# V8
v8=[]
for nm in ("V1","V3"):
    p=params(nm); cy=m.solve_nst3(dict(p),n_nodes=800,n_steps=2000,out_days=[0.,7.]); q=dict(p,geometry="planar",r0=0.0073,planar_thickness=1.8,r1=1.8073,root_surface_per_plane_a=1.0)
    pl=m.solve_nst3(dict(q),n_nodes=800,n_steps=2000,out_days=[0.,7.]); T=target(nm)
    v8.append(dict(run=nm,planar_umol_per_cm2=float(pl["cum_uptake"][-1]),cylinder73_umol_per_cm2=float(cy["cum_uptake"][-1])/AREA,ratio_cyl_over_planar=float(cy["cum_uptake"][-1])/AREA/float(pl["cum_uptake"][-1]),NST3_umol_per_cm2=T["tot7"]/AREA,planar_over_NST3=float(pl["cum_uptake"][-1])/(T["tot7"]/AREA)))
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
wb=Workbook(); ws=wb.active; ws.title="Read me"
for i,t in enumerate(["E-NST against NST 3.0: runs V1 to V8 of the protocol of 25 Nov 2026 (verification, no tuning)",
 "Inputs from the NST 3.0 printouts: DL 1.98e-5, theta 0.3, f 0.3, v0 2.7e-7, Imax 1.73e-5 on root and hairs (basis total surface), Km 2.63e-2, Cmin 1.10e-3, hair radius 5e-4, hair r_h1 table 5.70e-3 / 7.00e-3 / 9.90e-3 / 1.40e-2 / 2.70e-2, r0 73, r1 74.8, 7 d, boundary closed (sealed gives the same within 0.1 %), steady-state hair sink, 2000 time steps.",
 "Each run is made with the resolution n of the NST 3.0 run (800 nodes only as a check, column total_7d_ratio_800_nodes). Tolerance fixed in advance: uptake at 4 and 7 d (root cylinder, root hairs, total) within 5 % and Cl profiles in visual agreement. A run outside the tolerance is documented, not adjusted. Uptake in umol per cm root of the 73 cm cylinder (divide by 459 for umol per cm2).",
 "V1: the NST 3.0 printout was not transcribed, only the protocol values (1 d, 4 d, 7 d total; 4 d split not available). Profiles: max |dCl|/Cli between E-NST (interpolated to the NST 3.0 radii) and the NST 3.0 tables."],1):
    ws.cell(i,1,t).font=Font(name="Arial",size=12 if i==1 else 10,bold=(i==1)); ws.cell(i,1).alignment=Alignment(wrap_text=True,vertical="top")
ws.column_dimensions["A"].width=170
def sheet(name,rowsl):
    w=wb.create_sheet(name); keys=list(rowsl[0].keys())
    for j,k in enumerate(keys,1): c=w.cell(1,j,k); c.font=Font(name="Arial",bold=True,color="FFFFFF"); c.fill=PatternFill("solid",fgColor="305496"); c.alignment=Alignment(wrap_text=True)
    for i,r in enumerate(rowsl,2):
        for j,k in enumerate(keys,1): w.cell(i,j,r[k]).font=Font(name="Arial",size=10)
    for j in range(1,len(keys)+1): w.column_dimensions[w.cell(1,j).column_letter].width=15
    w.freeze_panes="B2"
sheet("Uptake and tolerance",rows); sheet("Influx and inflow",infl_rows); sheet("Profiles (max dCl over Cli)",prof_rows); sheet("Hair surface from r_h1 table",hairrows+[dict(segment_to_cm="A_h/A_r",r_h1_cm=AhAr,hairs_per_cm_root="",hair_length_cm_per_cm_root=Ltot,hair_surface_cm2_per_cm_root="")]); sheet("V8 planar",v8)
wp=wb.create_sheet("Protocol table",1)
hdr=["Run","Total 1 d NST3","Total 1 d E-NST","Total 4 d NST3","Total 4 d E-NST","Root 7 d NST3","Root 7 d E-NST","Hairs 7 d NST3","Hairs 7 d E-NST","Total 7 d NST3","Total 7 d E-NST","Total 7 d NST3 [umol cm-2]","Total 7 d E-NST [umol cm-2]","Difference total 4 d [%]","Difference total 7 d [%]"]
for j,t in enumerate(hdr,1): c=wp.cell(1,j,t); c.font=Font(name="Arial",bold=True,color="FFFFFF"); c.fill=PatternFill("solid",fgColor="305496"); c.alignment=Alignment(wrap_text=True)
for i,r in enumerate(rows,2):
    vals=[r["run"],r["total_1d_NST3"],r["total_1d_ENST"],r["total_4d_NST3"],r["total_4d_ENST"],r["root_7d_NST3"],r["root_7d_ENST"],r["hairs_7d_NST3"] if r["hairs_7d_NST3"] else "none",r["hairs_7d_ENST"] if RUNS[r["run"]][1] else "none",
          r["total_7d_NST3"],r["total_7d_ENST"],r["total_7d_NST3"]/AREA,r["total_7d_ENST"]/AREA,(r["total_4d_ratio"]-1)*100,(r["total_7d_ratio"]-1)*100]
    for j,v in enumerate(vals,1): wp.cell(i,j,v).font=Font(name="Arial",size=10)
for j in range(1,len(hdr)+1): wp.column_dimensions[wp.cell(1,j).column_letter].width=14
import json
json.dump(dict(rows=rows,prof=prof_rows,infl=infl_rows,hair=hairrows,AhAr=AhAr,v8=v8),open(os.path.join(OUT,"V_results.json"),"w"),default=float)
wb.save(os.path.join(OUT,"V1_V8_vs_NST3.xlsx"))
print(f"{'run':4s} total 1d/4d/7d ratio      root 7d   hairs 7d  root 4d  hairs 4d | within 5 % total / all parts | Cl(r0) NST3 -> E-NST | mass balance error %")
for r in rows: print(f"{r['run']:4s} {r['total_1d_ratio']:.3f} {r['total_4d_ratio']:.3f} {r['total_7d_ratio']:.3f}      {r['root_7d_ratio']:.3f}   {r['hairs_7d_ratio']:.3f}   {r['root_4d_ratio']:.3f}   {r['hairs_4d_ratio']:.3f} |  {r['within_5pct_total']} / {r['within_5pct_all_parts']} | {r['Cl_root_surface_7d_NST3']} -> {r['Cl_root_surface_7d_ENST']:.3e} | {r['mass_balance_error_pct']:+.5f}")
print("profiles (max |dCl|/Cli):",{(p['run'],p['day']):round(p['max_abs_dCl_over_Cli'],3) for p in prof_rows}); print("A_h/A_r from the NST 3.0 table:",round(AhAr,4)); print("V8:",[{k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()} for r in v8])
