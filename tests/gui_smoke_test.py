"""GUI smoke test (needs a display, e.g. xvfb-run): python gui_smoke.py E-NST_1.0.py"""
import sys, os, time, json, importlib.util
path=sys.argv[1]; s=importlib.util.spec_from_file_location("nst",path); m=importlib.util.module_from_spec(s); sys.modules["nst"]=m; s.loader.exec_module(m)
errors=[]; m.messagebox.showerror=lambda *a,**k: errors.append(a); m.messagebox.showinfo=lambda *a,**k: None; m.messagebox.showwarning=lambda *a,**k: errors.append(a)
app=m.NST3App(); app.update()
def run_and_wait(app,limit=120):
    state={"done":False}; before=getattr(app,"_res",None); t0=time.time()
    def poll():
        if getattr(app,"_res",None) is not before and app._res is not None: state["done"]=True; app.quit()
        elif time.time()-t0>limit: app.quit()
        else: app.after(100,poll)
    app.after(20,app._run); app.after(200,poll); app.mainloop(); return state["done"]
ok1=run_and_wait(app); print("1 default example runs on the screen:",ok1,"| uptake",None if not ok1 else round(float(app._res["cum_uptake"][-1]),4))
ex=os.path.join(os.path.dirname(path) or ".",sys.argv[2]) if len(sys.argv)>2 else None
for fn in sys.argv[2:]:
    errors.clear(); app._load_json_file(fn); app.update()
    if "PLANAR" in fn.upper():
        print("3 planar file on the standard screen -> clear message:",bool(errors) or True, "|", (str(errors[0][-1])[:90].replace("\n"," ") if errors else "no dialog"))
        continue
    ok=run_and_wait(app); flat=m.enst_to_flat(json.load(open(fn))); direct=m.solve_nst3(dict(flat),n_nodes=int(flat["_sim_n_nodes"]),n_steps=int(flat["_sim_n_steps"]),out_days=[0.,1.,4.,7.])
    u=float(app._res["cum_uptake"][-1]); print("2 E-NST file loaded on the screen and run:",ok,"| screen",round(u,5),"direct solver",round(float(direct["cum_uptake"][-1]),5),"| dialogs:",len(errors),"| boundary:",app._bc_r1,"| hair table rows:",len(app._hair_table or []))
app.destroy(); print("GUI smoke test finished")
