"""E-NST 1.0 freeze check: compares the sha256 of every file listed in MANIFEST.sha256 with the file on disk and prints the program version.
Usage: python scripts/check_freeze.py     (exit code 0 = all files identical to the frozen state)"""
import hashlib, os, sys, subprocess
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); bad=0; n=0
for line in open(os.path.join(ROOT,"MANIFEST.sha256"),encoding="utf-8"):
    if line.startswith("#") or not line.strip(): continue
    h,f=line.split(None,1); f=f.strip(); p=os.path.join(ROOT,f); n+=1
    if not os.path.exists(p): print("MISSING",f); bad+=1; continue
    if hashlib.sha256(open(p,"rb").read()).hexdigest()!=h: print("CHANGED",f); bad+=1
prog=os.path.join(ROOT,"src","E-NST_1.0.py"); print("program:",subprocess.run([sys.executable,prog,"--version"],capture_output=True,text=True).stdout.strip())
print(f"{n} files checked, {bad} differences"); sys.exit(1 if bad else 0)
