"""E-NST 1.0, paper 1: export the simulated depletion profiles at 4 and 7 DAP as CSV (distance from the root plane in mm, dC in umol per 100 g soil, Cl in umol per cm3 solution).
dC = (c_i - c)/bulk density x 100 with bulk density 1.35 g cm-3 (same definition as the measured profiles in data/).
Usage: python scripts/export_profiles.py     -> results_paper1/profiles_csv/{P1_main,P2_start2_start2.5,P4_extendedrange}/<run>.csv  (needs the series files written by run_paper1_packages.py / run_paper1_P4_revmod.py)"""
import os, csv
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R=os.path.join(ROOT,"results_paper1"); RHO=1.35
SETS=[("P1_main","P1_main",lambda s:True),("P2_start2_start2.5","P2_start_hairs",lambda s:s.startswith("start2_") or s.startswith("start2.5_")),("P4_extendedrange","P4_reverse_modelling",lambda s:s.endswith("extendedrange")),("P4b_revmod","P4b_revmod",lambda s:True),("P7_cylinder_A","P7_cylinder_A",lambda s:True),("P3b_hofbauer","P3b_hofbauer",lambda s:True)]
for out,pkg,flt in SETS:
    od=os.path.join(R,"profiles_csv",out); os.makedirs(od,exist_ok=True); n=0
    for f in sorted(os.listdir(os.path.join(R,pkg,"series"))):
        if not f.endswith("_profiles.csv"): continue
        run=f[:-len("_profiles.csv")]
        if not flt(run): continue
        rows=[]
        for r in csv.DictReader(open(os.path.join(R,pkg,"series",f))):
            dap=float(r["DAP"])
            if abs(dap-4.0)<1e-6 or abs(dap-7.0)<1e-6:
                rows.append([f"{dap:g}",f"{float(r['distance_from_root_surface_cm'])*10:.6g}",f"{float(r['change_of_c_umol_per_cm3_soil'])*100/RHO:.6g}",f"{float(r['Cl_umol_per_cm3']):.6g}"])
        with open(os.path.join(od,run+".csv"),"w",newline="") as fp:
            w=csv.writer(fp); w.writerow(["DAP","distance_mm","dC_umol_100g","Cl_umol_cm3_solution"]); w.writerows(rows)
        n+=1
    print(out,n,"files")
