"""DIAGNOSTIC ONLY: steady swirl screen of the helix sweep on Ubuntu's OpenFOAM v1912, whose
function objects all crash. Runs the solver with no function objects; computes only the
flow-structure metrics (vorticity/Q from VTK gradients of U). No WSS, no pressure drop."""
import json, os, re, sys, time  # usage: python3 swirl_screen_v1912.py <work_dir> [designs]
CFD = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, CFD); sys.path.insert(0, CFD + "/pipeline")
os.environ["FOAM_BASHRC"] = "/usr/share/openfoam/etc/bashrc"
import run, case as fc, geometry as geo, post
run.setup_backend("native")
cfg = run.load_config(CFD + "/config/helix_sweep.json")
win = geo.Window(**cfg["window"])
dom = fc.Domain(x0=win.x0, x1=win.x1, theta0_deg=win.theta0_deg, theta1_deg=win.theta1_deg, **cfg["domain"])
phys = fc.Physics(**cfg["physics"]); inl = cfg["inlet"]
root = sys.argv[1]; names = sys.argv[2].split(",") if len(sys.argv) > 2 else None
cache, rows = {}, []
for d in cfg["designs"]:
    if names and d["name"] not in names: continue
    t0 = time.time(); cdir = os.path.join(root, d["name"])
    print("===", d["name"], flush=True)
    if not os.path.exists(os.path.join(cdir, "done")):
        os.system(f"rm -rf {cdir}"); os.makedirs(cdir + "/constant/triSurface")
        g = run.build_geometry(d, cfg, win, cache)
        g.mesh.export(cdir + "/constant/triSurface/stent.stl")
        geo.write_multisolid_stl(cdir + "/constant/triSurface/lumen.stl", geo.lumen_surface(win, dom.xa - 0.3, dom.xb + 0.3, dom.radius))
        fc.write_mesh_dicts(cdir, dom, "coarse", 4); fc.write_physics(cdir, phys); fc.write_schemes(cdir, steady=True)
        fc.write_inlet_data(cdir, dom, [0.0, 1e6], [inl["mean_mL_min"]] * 2)
        fc.write_control_steady(cdir, cfg["steady"]["n_iter"])
        cd = open(cdir + "/system/controlDict").read(); open(cdir + "/system/controlDict", "w").write(cd[:cd.index("functions\n{")])
        info = run.mesh_case(cdir, "coarse", 4, True, dom.sides)
        fc.write_fields(cdir, sides=dom.sides)
        run.solve_case(cdir, "steady", 4)
        open(cdir + "/done", "w").write(json.dumps(info))
    log = open(cdir + "/log.simpleFoam").read()
    it = re.findall(r"\nTime = (\d+)", log)[-1]
    m = {"design": d["name"], "iterations": int(it), **post.flow_structure(cdir, dom, "steady", inl)}
    rows.append(m); print(json.dumps(m), f"{(time.time()-t0)/60:.1f} min", flush=True)
json.dump(rows, open(os.path.join(root, "swirl_screen.json"), "w"), indent=1)
