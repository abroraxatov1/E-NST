"""Integrity of the measured profiles in data/ : python tests/test_data_files.py"""
import os, csv, sys
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); D=os.path.join(ROOT,"data"); BULK={"low":295.,"untreated":517.,"high":1365.}; MINK={"low":151.,"untreated":164.,"high":196.}; bad=0
def rd(f):
    with open(f,newline="") as fp: r=list(csv.reader(fp))
    return [h.strip() for h in r[0]],[[float(x) for x in row] for row in r[1:] if row and row[0].strip()]
for lev in BULK:
    for pool in ("NH4OAc","HCl"):
        f=os.path.join(D,f"{lev}_{pool}_d7.csv"); h,a=rd(f); ok=h==["distance_mm","dC_umol_100g"] and all(a[i][0]<=a[i+1][0] for i in range(len(a)-1)); print(("PASS" if ok else "FAIL"),os.path.basename(f),len(a),"points"); bad+=not ok
    f=os.path.join(D,f"{lev}_NH4OAc_d4.csv"); h,a=rd(f)
    ok=(h==["distance_mm","Kexch_umol_100g","dC_umol_100g"] and all(a[i][0]<a[i+1][0] for i in range(len(a)-1)) and max(abs(r[2]-(BULK[lev]-r[1])) for r in a)<0.01 and abs(min(r[1] for r in a)-MINK[lev])<0.5)
    print(("PASS" if ok else "FAIL"),os.path.basename(f),len(a),"points: sorted, no duplicate distances, dC = bulk - Kexch, lowest K content",min(r[1] for r in a)); bad+=not ok
print("all data files ok" if not bad else f"{bad} file(s) failed"); sys.exit(1 if bad else 0)
