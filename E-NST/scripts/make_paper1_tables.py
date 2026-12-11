"""E-NST 1.0, paper 1: collect the run results (results_paper1/*_summary.csv) into one workbook, the differences to the matching P1 run, and the figures.
Usage: python scripts/make_paper1_tables.py       (after scripts/run_paper1_packages.py and scripts/run_paper1_P4_revmod.py)"""
import os, csv, json, glob
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE); R=os.path.join(ROOT,"results_paper1"); FIG=os.path.join(R,"figures"); os.makedirs(FIG,exist_ok=True)
PK=["P1_main","P2_start_hairs","P3_surface_hairs","P4_reverse_modelling","P5_soil_sensitivity","P6_closure_kinetics"]
def rd(pk):
    f=os.path.join(R,pk+"_summary.csv")
    if not os.path.exists(f): return []
    rows=list(csv.DictReader(open(f,encoding="utf-8")))
    for r in rows:
        for k,v in r.items():
            try: r[k]=float(v) if v not in ("",None) and k not in ("package","run","soil","pool","form","boundary","mass_balance_line","range") else v
            except ValueError: pass
    return rows
DATA={pk:rd(pk) for pk in PK}
base={(r["soil"],r["pool"],r["form"]):r for r in DATA["P1_main"]}
DKEYS=[("increment_4_7_model_per_vessel","diff_increment_4_7"),("uptake_7DAP_per_vessel","diff_uptake_7DAP"),("release_0_10.75mm_7DAP_per_vessel","diff_release_0_10.75mm_7DAP"),("release_10.75_18mm_7DAP_per_vessel","diff_release_10.75_18mm_7DAP"),
       ("nRMSE@d7@0.31","diff_nRMSE_d7_cut0.31"),("dC_ratio@d7@0.31","diff_dC_ratio_d7_cut0.31"),("mean_depletion_distance_diff@d7@0.31","diff_meandist_d7_cut0.31")]
for pk in ("P2_start_hairs","P3_surface_hairs","P5_soil_sensitivity","P6_closure_kinetics"):
    for r in DATA[pk]:
        form="freundlich" if r["form"]=="freundlich2pt" else r["form"]; b=base.get((r["soil"],r["pool"],form))
        for k,dk in DKEYS:
            r[dk]=(r[k]-b[k]) if (b and isinstance(r.get(k),float) and isinstance(b.get(k),float)) else None
        r["compared_with_P1_run"]=b["run"] if b else ""
FIRST=["package","run","soil","pool","form","start_DAP","a_Ar_Ap","Imax_given","Imax_eff","AhAr","Km","Cmin","v0","theta","r0","boundary","nodes","steps",
       "uptake_4DAP_per_vessel","uptake_7DAP_per_vessel","uptake_root_7_per_vessel","uptake_hair_7_per_vessel","increment_4_7_model_per_vessel","increment_4_7_measured_per_vessel","increment_4_7_diff_per_vessel","increment_4_7_ratio",
       "release_0_10.75mm_4DAP_per_vessel","release_10.75_18mm_4DAP_per_vessel","release_sum_4DAP_per_vessel","release_0_10.75mm_7DAP_per_vessel","release_10.75_18mm_7DAP_per_vessel","release_sum_7DAP_per_vessel","release_sum_over_uptake_7DAP",
       "dC_ratio@d7@0.31","amount_ratio@d7@0.31","mean_depletion_distance_diff@d7@0.31","mean_error@d7@0.31","nRMSE@d7@0.31","dC_ratio@d7@0.9","amount_ratio@d7@0.9","mean_depletion_distance_diff@d7@0.9","mean_error@d7@0.9","nRMSE@d7@0.9",
       "dC_ratio@d4@0.31","amount_ratio@d4@0.31","mean_depletion_distance_diff@d4@0.31","mean_error@d4@0.31","nRMSE@d4@0.31","mass_balance_error_pct","mass_balance_line"]
wb=Workbook(); ws=wb.active; ws.title="Read me"
HDR=Font(bold=True,color="FFFFFF"); FILL=PatternFill("solid",fgColor="1F4E78")
lines=["E-NST 1.0, paper 1: results of the run packages P1 to P6 (mother input v9, 4 Dec 2026)","",
 "Code: E-NST 1.0 (src/E-NST_1.0.py, sha256 a66a0d33eae7add3..., frozen 29 Nov 2026). Inputs: inputs_paper1/ (not changed by hand). Scripts: scripts/run_paper1_packages.py, run_paper1_P4_revmod.py, make_paper1_tables.py.",
 "Common inputs: Imax 1.73E-5 umol cm-2 s-1 per root cylinder (E-NST divides by 1 + A_h/A_r in hair runs: Imax_eff 7.76E-6, A_h/A_r 1.23), Km 0.0263, Cmin 0.0011 umol cm-3; D_L 1.98E-5 cm2 s-1; theta 0.25, f from theta (Barraclough and Tinker); v0 4.4E-7 cm s-1;",
 "bulk density 1.35 g cm-3; root radius 0.0073 cm; hairs midpoint classes 354.2/204.6/105.6/44.0/8.8 per cm root, hair radius 0.0005 cm, steady-state hair sink; planar, slab 1.8 cm, A_r/A_p 3.1, boundary 'closed'; start 3 DAP, end 7 DAP, outputs 4 and 7 DAP; 800 nodes, 2000 time steps.",
 "Per-run values of v0, Km, Cmin, Imax, A_r/A_p, start, nodes and steps are in the columns of each sheet (listed because a run set may change them).",
 "Units: uptake and release in umol per VESSEL (= per cm2 of plane x 13.85 cm2). The --run output of E-NST labels planar uptake 'per cm2 root surface'; it is per cm2 of PLANE (label text only; the program is frozen).",
 "Plant uptake criterion: increment 4 -> 7 DAP against the measured increment (low -1.3, untreated 13.4, high 65.2 umol per vessel). The total since sowing is not compared.",
 "Profiles: dC in umol per 100 g (c_i - c)/1.35*100; measures against the measured profile of the same pool, points between the cutoff (0.31 or 0.9 mm) and 10 mm, model interpolated; nRMSE = RMSE / largest measured dC; day 4 only for NH4OAc runs.",
 "Release = soil loss from the simulated profile, 0 to 10.75 mm and 10.75 to 18 mm; the sum equals the simulated uptake (column release_sum_over_uptake_7DAP; reservoir runs differ by the inflow at r1).",
 "Columns diff_* = run minus the matching P1 run (same soil, pool and form; P3, P5, P6: P1 Freundlich).","",
 "Mass balance: largest |error| of all runs in the sheet 'Mass balance'. Check low one_value = measured_points (P1): see sheet 'Checks'.",
 "P4 (reverse modelling): see sheet 'P4 fits'. In the specified search range (C of the next lower level to 5 x C-HCl) the untreated level has NO solution in any form; see the note in the e-mail/README of the archive."]
for i,l in enumerate(lines,1): ws.cell(i,1,l)
ws.cell(1,1).font=Font(bold=True,size=13); ws.column_dimensions["A"].width=200
def sheet(name,rows,first=FIRST,extra=()):
    w=wb.create_sheet(name[:31]); keys=[k for k in first if any(k in r for r in rows)]; keys+= [k for k in extra if any(k in r for r in rows)]
    rest=[k for r in rows for k in r if k not in keys]; keys+=list(dict.fromkeys(rest))
    for j,k in enumerate(keys,1):
        c=w.cell(1,j,k); c.font=HDR; c.fill=FILL; c.alignment=Alignment(wrap_text=True,vertical="top"); w.column_dimensions[get_column_letter(j)].width=14 if k not in("run","mass_balance_line") else 52
    for i,r in enumerate(rows,2):
        for j,k in enumerate(keys,1):
            v=r.get(k); 
            if v is not None and v==v: w.cell(i,j,v)
    w.freeze_panes="C2"; w.row_dimensions[1].height=60; return w
for pk in PK:
    if DATA[pk]: sheet(pk,DATA[pk],extra=[dk for _,dk in DKEYS]+["compared_with_P1_run"])
# P4 fits
f4=os.path.join(R,"P4_fits_table.csv")
if os.path.exists(f4):
    rows=list(csv.reader(open(f4,encoding="utf-8"))); w=wb.create_sheet("P4 fits")
    for i,row in enumerate(rows,1):
        for j,v in enumerate(row,1):
            try: v=float(v)
            except ValueError: pass
            w.cell(i,j,v)
            if i==1: w.cell(i,j).font=HDR; w.cell(i,j).fill=FILL
    for j in range(1,len(rows[0])+1): w.column_dimensions[get_column_letter(j)].width=18
    w.freeze_panes="A2"
# mass balance and checks
allr=[r for pk in PK for r in DATA[pk]]; w=wb.create_sheet("Mass balance"); w.append(["package","run","mass_balance_line","error_pct"]); [w.append([r["package"],r["run"],r["mass_balance_line"],r["mass_balance_error_pct"]]) for r in allr]
w.column_dimensions["B"].width=60; w.column_dimensions["C"].width=110
mx=max(allr,key=lambda r: abs(r["mass_balance_error_pct"])); chk=wb.create_sheet("Checks")
chk.append(["check","result"]); chk.append(["number of runs",len(allr)]); chk.append(["largest |mass-balance error| (%)",abs(mx["mass_balance_error_pct"])]); chk.append(["run with the largest error",mx["run"]])
for soil in ("low",):
    for pool in ("NH4OAc","HCl"):
        a=base[(soil,pool,"one_value")]; b=base[(soil,pool,"measured_points")]
        chk.append([f"P1 low {pool}: increment one_value vs measured_points (must be identical)",f"{a['increment_4_7_model_per_vessel']:.6g} vs {b['increment_4_7_model_per_vessel']:.6g}"])
chk.append(["smallest / largest release_sum_over_uptake_7DAP (non-reservoir runs)",f"{min(r['release_sum_over_uptake_7DAP'] for r in allr if r['boundary']!='const'):.6f} / {max(r['release_sum_over_uptake_7DAP'] for r in allr if r['boundary']!='const'):.6f}"])
chk.column_dimensions["A"].width=90; chk.column_dimensions["B"].width=40
wb.save(os.path.join(R,"E-NST_paper1_run_results.xlsx"))
# ---- figures P1
def prof(pk,run,day):
    f=os.path.join(R,pk,"series",run+"_profiles.csv"); x=[];y=[]
    for r in csv.DictReader(open(f)):
        if abs(float(r["DAP"])-day)<1e-6: x.append(float(r["distance_from_root_surface_cm"])*10.); y.append(float(r["change_of_c_umol_per_cm3_soil"])*100./1.35)
    return np.array(x),np.array(y)
def meas(soil,pool,day):
    f=os.path.join(ROOT,"data",f"{soil}_{pool}_d{day}.csv")
    if not os.path.exists(f): return None
    rows=list(csv.reader(open(f))); h=[c.strip() for c in rows[0]]; ix,iy=h.index("distance_mm"),h.index("dC_umol_100g"); a=np.array([[float(r[ix]),float(r[iy])] for r in rows[1:] if r and r[0].strip()]); return a[:,0],a[:,1]
LAB={"one_value":"one value","measured_points":"segmented","freundlich":"Freundlich"}; COL={"one_value":"#d95f02","measured_points":"#1b9e77","freundlich":"#7570b3"}
for soil in ("low","untreated","high"):
    fig,axs=plt.subplots(1,2,figsize=(11,4.2))
    for ax,pool in zip(axs,("NH4OAc","HCl")):
        m=meas(soil,pool,7)
        if m: ax.plot(m[0],m[1],"ko",ms=3.5,label="measured, 7 DAP")
        for form in ("one_value","measured_points","freundlich"):
            run=f"main_{soil}_{pool}_{form}_a3.1_start3"; x,y=prof("P1_main",run,7.0); ax.plot(x,y,color=COL[form],lw=1.6,ls="-" if not (soil=="low" and form=="measured_points") else "--",label=LAB[form]+(" (= one value)" if soil=="low" and form=="measured_points" else ""))
        ax.set_xlim(0,10); ax.set_xlabel("distance from the root plane (mm)"); ax.set_ylabel("depletion dC (µmol per 100 g soil)"); ax.set_title(f"{soil}, {pool} pool"); ax.grid(alpha=.3)
    axs[0].legend(fontsize=8); fig.tight_layout(); fig.savefig(os.path.join(FIG,f"P1_{soil}_depletion_day7.png"),dpi=150); plt.close(fig)
fig,axs=plt.subplots(1,3,figsize=(13,4))
for ax,soil in zip(axs,("low","untreated","high")):
    m4=meas(soil,"NH4OAc",4); m7=meas(soil,"NH4OAc",7)
    if m4: ax.plot(m4[0],m4[1],"s",color="#888",ms=3.5,label="measured, 4 DAP")
    if m7: ax.plot(m7[0],m7[1],"ko",ms=3.5,label="measured, 7 DAP")
    for day,ls in ((4.0,":"),(7.0,"-")):
        x,y=prof("P1_main",f"main_{soil}_NH4OAc_freundlich_a3.1_start3",day); ax.plot(x,y,color=COL["freundlich"],ls=ls,lw=1.6,label=f"Freundlich, {day:g} DAP")
    ax.set_xlim(0,10); ax.set_title(soil); ax.set_xlabel("distance from the root plane (mm)"); ax.grid(alpha=.3)
axs[0].set_ylabel("depletion dC (µmol per 100 g soil)"); axs[0].legend(fontsize=7); fig.tight_layout(); fig.savefig(os.path.join(FIG,"P1_day4_day7_NH4OAc_freundlich.png"),dpi=150); plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4)); w=0.13; soils=("low","untreated","high")
for pool,off in (("NH4OAc",0),("HCl",3)):
    for k,form in enumerate(("one_value","measured_points","freundlich")):
        ax.bar([i+off*0+ (k+off)*w for i in range(3)],[base[(s,pool,form)]["increment_4_7_model_per_vessel"] for s in soils],w,color=COL[form],alpha=1 if pool=="NH4OAc" else .55,label=f"{LAB[form]}, {pool}")
ax.plot([i+0.3 for i in range(3)],[-1.3,13.4,65.2],"k_",ms=40,mew=2,label="measured"); ax.set_xticks([i+0.3 for i in range(3)]); ax.set_xticklabels(soils); ax.set_ylabel("uptake increment 4→7 DAP (µmol per vessel)"); ax.legend(fontsize=7,ncol=2); ax.grid(alpha=.3,axis="y")
fig.tight_layout(); fig.savefig(os.path.join(FIG,"P1_uptake_increment_4_7.png"),dpi=150); plt.close(fig)
# P5 profile 10-18 mm at 7 DAP (v0 = 0 and main v0)
with open(os.path.join(R,"P5_profiles_10_18mm_7DAP.csv"),"w",newline="") as fp:
    wr=csv.writer(fp); wr.writerow(["case","soil","pool","distance_mm","dC_umol_per_100g"])
    for soil in ("low","untreated","high"):
        for pool in ("NH4OAc","HCl"):
            for case,pk,run in (("v0_zero","P5_soil_sensitivity",f"v0_zero_{soil}_{pool}_freundlich"),("v0_main_4.4e-7 (P1 Freundlich)","P1_main",f"main_{soil}_{pool}_freundlich_a3.1_start3")):
                if not os.path.exists(os.path.join(R,pk,"series",run+"_profiles.csv")): continue
                x,y=prof(pk,run,7.0)
                for xi,yi in zip(x,y):
                    if 10.0<=xi<=18.0: wr.writerow([case,soil,pool,f"{xi:.4f}",f"{yi:.6g}"])
print("tables and figures written:",os.listdir(FIG))
