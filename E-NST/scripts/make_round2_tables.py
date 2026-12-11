"""E-NST 1.0, paper 1, second round: workbook and figures for P4b, P7 and P3b (after scripts/run_paper1_round2.py and run_paper1_packages.py P3b_hofbauer)."""
import os, csv, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.dirname(HERE); R=os.path.join(ROOT,"results_paper1"); FIG=os.path.join(R,"figures_round2"); os.makedirs(FIG,exist_ok=True)
def rd(name):
    rows=list(csv.DictReader(open(os.path.join(R,name),encoding="utf-8")))
    for r in rows:
        for k,v in r.items():
            if v in ("",None): r[k]=None; continue
            try: r[k]=float(v)
            except ValueError: pass
    return rows
P1={r["run"]:r for r in rd("P1_main_summary.csv")}; P3b=rd("P3b_hofbauer_summary.csv"); P4b=rd("P4b_revmod_summary.csv"); P7=rd("P7_cylinder_A_summary.csv"); FITS=rd("P4b_fits_table.csv"); MF=rd("massflow_check_planar.csv")
DK=[("increment_4_7_model_per_vessel","diff_increment_4_7"),("uptake_7DAP_per_vessel","diff_uptake_7DAP"),("uptake_hair_7_per_vessel","diff_uptake_hair_7DAP"),("release_0_10.75mm_7DAP_per_vessel","diff_release_0_10.75mm_7DAP"),("release_10.75_18mm_7DAP_per_vessel","diff_release_10.75_18mm_7DAP"),("nRMSE@d7@0.31","diff_nRMSE_d7_cut0.31"),("dC_ratio@d7@0.31","diff_dC_ratio_d7_cut0.31"),("mean_depletion_distance_diff@d7@0.31","diff_meandist_d7_cut0.31")]
for r in P3b:
    b=P1[f"main_{r['soil']}_{r['pool']}_freundlich_a3.1_start3"]; r["compared_with_P1_run"]=b["run"]
    for k,dk in DK: r[dk]=r[k]-b[k] if isinstance(r.get(k),float) and isinstance(b.get(k),float) else None
# share of the release within 2.5 mm (7 DAP) for the P4b runs and the 72 h runs
def release_within(pkg,run,mm,day=7.0):
    xs=[];dc=[]
    for q in csv.DictReader(open(os.path.join(R,pkg,"series",run+"_profiles.csv"))):
        if abs(float(q["DAP"])-day)<1e-6: xs.append(float(q["distance_from_root_surface_cm"])); dc.append(float(q["change_of_c_umol_per_cm3_soil"]))
    xs=np.array(xs); dc=np.array(dc); f=np.r_[xs[0],0.5*(xs[:-1]+xs[1:])]; cum=np.r_[0.,np.cumsum(dc[:-1]*np.diff(f))]; return float(np.interp(mm/10.,f,cum)/cum[-1])
REF72=[{"run":f"revmod_{s}_one_value_extendedrange","soil":s,"start":"72 h"} for s in ("untreated","high")]
share=[]
for r in P4b: share.append({"run":r["run"],"soil":r["soil"],"start":("60 h" if r["run"].endswith("start2.5") else "48 h"),"share_release_within_2.5mm_at_7DAP":release_within("P4b_revmod",r["run"],2.5)})
for q in REF72: share.append({"run":q["run"],"soil":q["soil"],"start":"72 h","share_release_within_2.5mm_at_7DAP":release_within("P4_reverse_modelling",q["run"],2.5)})
HDR=Font(bold=True,color="FFFFFF"); FILL=PatternFill("solid",fgColor="1F4E78"); wb=Workbook(); ws=wb.active; ws.title="Read me"
L=["E-NST 1.0, paper 1: second round (P4b, P7, P3b), 10 Dec 2026. Code E-NST 1.0 (frozen); no input changed.","",
"P4b: single-pair fits (extended range theta*c_l to 5 x C-HCl, tolerance 1 % of the measured increment, started once from each bound) at start 60 h for untreated and high; 48 h fits repeated as a check (Rolf's values 13.08 and 32.42 were used in the 48 h profile runs). Segmented and Freundlich are not fitted.",
"P7: single cylindrical root (r0 0.0073, r1 = r0 + 1.8 cm, closed), v0 = 4.4E-7/3.1 per cm2 root surface. Per vessel = per cm root x 936.07 cm root (3.1 x 13.85 / (2 pi 0.0073)). Imax ceiling of one vessel in 3 days: 192.5 umol (Imax x root-cylinder surface x 3 d; hairs share the capacity).",
"P7 measures (7 DAP, between 0.31 and 10 mm): mean depletion distance = dC-weighted plain distance; dCmax = largest dC beyond 0.31 mm (umol per 100 g); amount per cm2 ROOT surface: cylinder = integral dc (r0 + d) dd / r0, planar P1 = integral dc dd / A_r/A_p.",
"Hair share = uptake by hairs / total uptake from the start to 7 DAP. Check at r1: (Cl(r1) / Cli - 1) at 7 DAP, largest absolute value over the 18 runs in sheet P7.",
"P3b: Hofbauer (1990) hairs (206.5/56.75/15.5/4.75/1.5/0.25 per cm root in 0.2 mm segments), Freundlich, a 3.1, start 3 DAP; diff_* = run minus matching P1 run.",
"Mass-flow check (planar): reported cum_massflow / independent integral of v0 C0 dt (per cm2 plane) = about A_r/A_p (3.1); the reported mass-flow share is therefore A_r/A_p times too high. Sheet 'Mass-flow check'. Uptake and mass balance are not affected.",
"Units as in the first round: per vessel in umol; profiles dC in umol per 100 g (bulk density 1.35)."]
for i,l in enumerate(L,1): ws.cell(i,1,l)
ws.cell(1,1).font=Font(bold=True,size=13); ws.column_dimensions["A"].width=210
def sheet(name,rows,first):
    w=wb.create_sheet(name[:31]); keys=[k for k in first if any(k in r for r in rows)]; keys+=[k for k in dict.fromkeys(k for r in rows for k in r) if k not in keys]
    for j,k in enumerate(keys,1):
        c=w.cell(1,j,k); c.font=HDR; c.fill=FILL; c.alignment=Alignment(wrap_text=True,vertical="top"); w.column_dimensions[get_column_letter(j)].width=52 if k in("run","mass_balance_line") else 15
    for i,r in enumerate(rows,2):
        for j,k in enumerate(keys,1):
            v=r.get(k)
            if v is not None: w.cell(i,j,v)
    w.freeze_panes="C2"; w.row_dimensions[1].height=60
sheet("P4b fits",FITS,["start","soil","target_increment_per_vessel","solved","C_fitted","C_from_lower_start","C_from_upper_start","unique_within_1pct","increment_at_C","increment_at_lower_bound","increment_at_upper_bound","C_NH4OAc","C_HCl","C_over_C_NH4OAc","C_over_C_HCl"])
sheet("P4b runs",P4b,["run","soil","start_DAP","C_used","C_over_C_NH4OAc","C_over_C_HCl","uptake_4DAP_per_vessel","uptake_7DAP_per_vessel","increment_4_7_model_per_vessel","increment_4_7_measured_per_vessel","release_0_10.75mm_4DAP_per_vessel","release_10.75_18mm_4DAP_per_vessel","release_0_10.75mm_7DAP_per_vessel","release_10.75_18mm_7DAP_per_vessel","release_sum_over_uptake_7DAP","mass_balance_error_pct","mass_balance_line"])
sheet("P4b release within 2.5 mm",share,["run","soil","start","share_release_within_2.5mm_at_7DAP"])
sheet("P7",P7,["run","soil","pool","form","matching_P1_run","uptake_4DAP_per_vessel","uptake_7DAP_per_vessel","increment_4_7_per_vessel","increment_4_7_P1_per_vessel","increment_4_7_measured_per_vessel","increment_ratio_P7_over_P1","hair_share_7DAP_P7","hair_share_7DAP_P1","P7_mean_depletion_distance_mm","P1_mean_depletion_distance_mm","P7_dCmax_umol_100g","P1_dCmax_umol_100g","P7_amount_per_cm2_root_surface","P1_amount_per_cm2_root_surface","amount_ratio_P7_over_P1","Cl_r1_over_Cli_minus1_7DAP","massflow_share_7DAP_P7_pct","mass_balance_error_pct","mass_balance_line"])
sheet("P3b",P3b,["run","soil","pool","form","AhAr","Imax_eff","uptake_4DAP_per_vessel","uptake_7DAP_per_vessel","increment_4_7_model_per_vessel","increment_4_7_measured_per_vessel","release_0_10.75mm_7DAP_per_vessel","release_10.75_18mm_7DAP_per_vessel","dC_ratio@d7@0.31","nRMSE@d7@0.31","nRMSE@d4@0.31","compared_with_P1_run"]+[dk for _,dk in DK]+["mass_balance_error_pct","mass_balance_line"])
sheet("Mass-flow check",MF,["run","A_r_over_A_p","reported_cum_massflow_per_cm2_plane","independent_v0_int_C0_dt","ratio_reported_over_independent","share_reported_pct","share_corrected_pct"])
mb=[(r["run"],r["mass_balance_error_pct"]) for r in P4b+P7+P3b]; w=wb.create_sheet("Checks"); w.append(["check","result"])
w.append(["runs in this round (P4b + P7 + P3b)",len(mb)]); w.append(["largest |mass-balance error| (%)",max(abs(v) for _,v in mb)]); w.append(["P7: largest |Cl(r1)/Cli - 1| at 7 DAP",max(abs(r["Cl_r1_over_Cli_minus1_7DAP"]) for r in P7)])
w.append(["P7: Imax ceiling per vessel in 3 days (umol)",1.73e-5*2*np.pi*0.0073*936.0709*3*86400]); w.append(["P7: largest increment (umol per vessel)",max(r["increment_4_7_per_vessel"] for r in P7)])
w.append(["P7: low one_value = measured_points (increments)",f"{[r['increment_4_7_per_vessel'] for r in P7 if r['soil']=='low' and r['form']=='one_value' and r['pool']=='NH4OAc'][0]:.6g} vs {[r['increment_4_7_per_vessel'] for r in P7 if r['soil']=='low' and r['form']=='measured_points' and r['pool']=='NH4OAc'][0]:.6g}"])
w.column_dimensions["A"].width=70; w.column_dimensions["B"].width=30
wb.save(os.path.join(R,"E-NST_round2_run_results.xlsx"))
# figures
def prof(pkg,run,day=7.0):
    x=[];y=[]
    for q in csv.DictReader(open(os.path.join(R,pkg,"series",run+"_profiles.csv"))):
        if abs(float(q["DAP"])-day)<1e-6: x.append(float(q["distance_from_root_surface_cm"])*10.); y.append(float(q["change_of_c_umol_per_cm3_soil"])*100/1.35)
    return np.array(x),np.array(y)
COL={"one_value":"#d95f02","measured_points":"#1b9e77","freundlich":"#7570b3"}; LAB={"one_value":"one value","measured_points":"segmented","freundlich":"Freundlich"}
for soil in ("low","untreated","high"):
    fig,axs=plt.subplots(1,2,figsize=(11,4.2))
    for ax,pool in zip(axs,("NH4OAc","HCl")):
        for form in ("one_value","measured_points","freundlich"):
            x,y=prof("P7_cylinder_A",f"cylA_{soil}_{pool}_{form}_start3"); ax.plot(x,y,color=COL[form],lw=1.6,label=f"{LAB[form]}, cylinder")
            x,y=prof("P1_main",f"main_{soil}_{pool}_{form}_a3.1_start3"); ax.plot(x,y,color=COL[form],lw=1.2,ls="--",label=f"{LAB[form]}, planar (P1)")
        ax.set_xlim(0,10); ax.set_xlabel("distance from the root surface / plane (mm)"); ax.set_ylabel("depletion dC (µmol per 100 g soil)"); ax.set_title(f"{soil}, {pool} pool, 7 DAP"); ax.grid(alpha=.3)
    axs[0].legend(fontsize=6.5); fig.tight_layout(); fig.savefig(os.path.join(FIG,f"P7_{soil}_cylinder_vs_planar_day7.png"),dpi=150); plt.close(fig)
def meas(soil,day):
    f=os.path.join(ROOT,"data",f"{soil}_NH4OAc_d{day}.csv"); rows=list(csv.reader(open(f))); h=[c.strip() for c in rows[0]]; ix,iy=h.index("distance_mm"),h.index("dC_umol_100g"); a=np.array([[float(r[ix]),float(r[iy])] for r in rows[1:] if r and r[0].strip()]); return a[:,0],a[:,1]
fig,axs=plt.subplots(1,2,figsize=(11,4.2))
for ax,soil in zip(axs,("untreated","high")):
    m=meas(soil,7); ax.plot(m[0],m[1],"ko",ms=3.5,label="measured, 7 DAP")
    for pkg,run,lab,c in (("P4_reverse_modelling",f"revmod_{soil}_one_value_extendedrange","72 h","#1b9e77"),("P4b_revmod",f"revmod_{soil}_one_value_start2.5","60 h","#d95f02"),("P4b_revmod",f"revmod_{soil}_one_value_start2","48 h","#7570b3")):
        x,y=prof(pkg,run); ax.plot(x,y,color=c,lw=1.6,label=f"C-RevMod, start {lab}")
    ax.set_xlim(0,10); ax.set_title(f"{soil}, NH4OAc"); ax.set_xlabel("distance from the root plane (mm)"); ax.set_ylabel("depletion dC (µmol per 100 g soil)"); ax.grid(alpha=.3)
axs[0].legend(fontsize=8); fig.tight_layout(); fig.savefig(os.path.join(FIG,"P4b_revmod_profiles_day7.png"),dpi=150); plt.close(fig)
print("round 2 workbook and figures written")
