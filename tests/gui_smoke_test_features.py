import sys, os, time, json, importlib.util
path=sys.argv[1]; s=importlib.util.spec_from_file_location("nst",path); m=importlib.util.module_from_spec(s); sys.modules["nst"]=m; s.loader.exec_module(m)
errors=[]; m.messagebox.showerror=lambda *a,**k: errors.append(a); m.messagebox.showinfo=lambda *a,**k: None; m.messagebox.showwarning=lambda *a,**k: errors.append(a)
app=m.NST3App(); app.update()
def run_and_wait(limit=120):
    state={"done":False}; before=getattr(app,"_res",None); t0=time.time()
    def poll():
        if getattr(app,"_res",None) is not before and app._res is not None: state["done"]=True; app.quit()
        elif time.time()-t0>limit: app.quit()
        else: app.after(100,poll)
    app.after(20,app._run); app.after(200,poll); app.mainloop(); return state["done"]
def direct(p,nodes,steps): 
    q=dict(p); return float(m.solve_nst3(q,n_nodes=nodes,n_steps=steps,out_days=[0.,1.,4.,7.])["cum_uptake"][-1])
SEG=[[0.025,440.],[0.05,268.4],[0.075,140.8],[0.1,70.4],[0.125,17.6]]; PAIRS=[[0.112,3.983],[0.62,6.98],[5.44,18.428]]
# start from the unfertilized cylindrical example file
app._load_json_file(sys.argv[2]); app.update()
print("a hidden fields exist and are empty:",all(k in app._entries and app._entries[k].get()=="" for k in ("hair_lifetime","Imax_hair","Km_hair","Cmin_hair")),"| read_params hair_lifetime =",app._read_params()["hair_lifetime"])
app._sim_vars["n_nodes"].set("200"); app._sim_vars["n_steps"].set("800")
# buffer pairs: 3-step through the origin
q=app._set_buffer_pairs(PAIRS,"interp",True); app.update(); p=app._read_params()
ok=run_and_wait(); u=float(app._res["cum_uptake"][-1]); d=direct(dict(p,**{"_x":0}),200,800)
print("b buffer dialog logic (3-step through origin): screen",round(u,5),"direct",round(d,5),"| pairs kept in params:",bool(p.get("buffer_pairs")),"| curve points:",len(app._buf_curve_cl or []))
# manual edit of b drops the pairs
app._entries["buf_b"].set("20"); print("c manual edit drops stored pairs:",app._buffer_pairs is None)
# measured hair counts
app._set_hair_segments(SEG); app.update(); p=app._read_params(); ok=run_and_wait(); u=float(app._res["cum_uptake"][-1]); print("d hair table on the screen: screen",round(u,5),"| params have hair_segments:",bool(p.get("hair_segments")),"| badge:",app._hair_badge.get())
# boundary selector with plain names
app._bc_var.set(app._BC_NAMES["closed"]); app._on_bc_select(); p=app._read_params(); print("e boundary selector ->",p["outer_r1"])
app._bc_var.set(app._BC_NAMES["sealed"]); app._on_bc_select(); print("  and back ->",app._read_params()["outer_r1"])
# dialogs open without error
errors.clear(); app._open_buffer_dialog(); app.update(); app._open_hair_dialog(); app.update(); print("f dialogs open:",len(errors)==0)
for w in app.winfo_children():
    if isinstance(w,m.tk.Toplevel): w.destroy()
# save/load round trip (old flat format with the new keys)
import tempfile; f=os.path.join(tempfile.mkdtemp(),"t.json"); json.dump(app._read_params(),open(f,"w")); app._load_json_file(f); app.update(); print("g save/load keeps hair table:",bool(app._hair_segments))
app.destroy(); print("done")
