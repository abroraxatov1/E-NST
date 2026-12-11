"""Planar solver against the 73 cm cylinder stand-in (A_r/A_p = 1), three K levels, NH4OAc, one value. Writes results/verification/planar_vs_73cm.csv"""
import os, sys, csv, math, importlib.util, numpy as np
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
spec=importlib.util.spec_from_file_location("enst",os.path.join(ROOT,"src","E-NST_1.0.py")); m=importlib.util.module_from_spec(spec); sys.modules["enst"]=m; spec.loader.exec_module(m)
SEG=[(0.025,440.),(0.05,268.4),(0.075,140.8),(0.1,70.4),(0.125,17.6)]; LV={"low":(0.112,295.),"untreated":(0.620,517.),"high":(5.440,1365.)}
out=[]
for lev,(cl,c100) in LV.items():
    c=c100*1.35/100.; b=c/cl
    base=dict(Dl=1.98e-5,theta=0.25,f=0.225,v0=4.4e-7,Cli=cl,buf_type="linear",buf_b=b,Imax=1.73e-5,Km=2.63e-2,Cmin=1.1e-3,t_end=7.,L0=1.,k_growth=0.,grow_type="exp",r_hair=5e-4,has_hairs=True,hair_mode="baldwin")
    pl=m.solve_nst3(dict(base,geometry="planar",r0=0.0073,planar_thickness=1.8,r1=1.8073,outer_r1="closed",root_surface_per_plane_a=1.0,hair_segments=[list(x) for x in SEG]),n_nodes=800,n_steps=2000,out_days=[0.,7.])
    cy=m.solve_nst3(dict(base,r0=73.,r1=74.8,outer_r1="closed",hair_segments=[[d,n*1e4] for d,n in SEG]),n_nodes=800,n_steps=2000,out_days=[0.,7.])
    A=2*math.pi*73.; out.append([lev,float(pl["cum_uptake"][-1]),float(cy["cum_uptake"][-1])/A,float(cy["cum_uptake"][-1])/A/float(pl["cum_uptake"][-1])])
os.makedirs(os.path.join(ROOT,"results","verification"),exist_ok=True)
with open(os.path.join(ROOT,"results","verification","planar_vs_73cm.csv"),"w",newline="") as f:
    w=csv.writer(f); w.writerow(["level","planar_uptake_umol_per_cm2","cyl73_uptake_umol_per_cm2","ratio_cyl73_over_planar"]); [w.writerow(r) for r in out]
for r in out: print(f"{r[0]:10s} planar {r[1]:.4f}  73 cm cylinder {r[2]:.4f}  ratio {r[3]:.4f}")
