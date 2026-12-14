#!/usr/bin/env python3
"""Check the strut-width code (round 3) against the existing designs. Run from cfd/.

1. Flow geometry: bare and R2 at the nominal 100 um go through faired_sector's original in-place
   reshaping, so their surfaces are the ones every earlier run used; this script rebuilds them
   with widened_sector at 100 um as well and compares metal, to show the width builder agrees.
2. Crown model: R2's design entry and the same shape written as a round 3 entry with
   width_um = 100 give the same footprint, mesh and volume.
Writes opt/results/round3/width_check.json.
"""
import json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); CFD = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(CFD, "pipeline"), os.path.join(CFD, "strength")]
import numpy as np
import geometry as geo, crown_fea as cf, designs as dz

cfg = json.load(open(os.path.join(CFD, "config", "experiment.json")))
win = geo.Window(**cfg["window"]); stl = os.path.join(CFD, cfg["stent_stl"])
out = {}
bare = geo.bare_sector(stl, win)
old_geo = os.path.join(HERE, "results", "round1", "screen")
for name, rt in (("bare", 0.0), ("R2_big_round", 45.0)):
    t = time.time()
    p = geo.FairingParams(style="combo", radius_um=rt, taper_um=0.0, edge_thickness_um=25.0, width_um=100.0)
    nominal = geo.faired_sector(stl, bare, p, win).info["volume_change_pct"] if rt > 0 else 0.0
    rebuilt = geo.widened_sector(stl, bare, p, win)
    prev = json.load(open(os.path.join(old_geo, f"{name}.json")))["metal_change_pct"]
    out[name] = {"metal_pct_round1_screen": prev, "metal_pct_nominal_path_now": nominal,
                 "metal_pct_width_builder_at_100um": rebuilt.info["volume_change_pct"],
                 "width_builder_vs_cad_bare_pct": rebuilt.info["volume_change_vs_cad_bare_pct"], "s": time.time() - t}
    print(name, out[name], flush=True)
r2 = cf.design_params("R2_big_round")
r3 = dz.entry_r3("R2_as_round3", dict(w=100.0, r_top=45.0, L=0.0))
for k, d in (("R2_entry", r2), ("R2_as_round3_entry", r3)):
    F, dom, H, phi = cf.footprint(d)
    ntag, X, etag, conn, vol, bb, _ = cf.build_mesh(d, 0.015, 3)
    out[k] = {"footprint_mm2": dom.area, "crown_volume_mm3": vol, "nodes": int(len(ntag)), "x_md5": __import__("hashlib").md5(X.tobytes()).hexdigest()}
    print(k, out[k], flush=True)
out["crown_identical"] = out["R2_entry"]["x_md5"] == out["R2_as_round3_entry"]["x_md5"]
os.makedirs(os.path.join(HERE, "results", "round3"), exist_ok=True)
json.dump(out, open(os.path.join(HERE, "results", "round3", "width_check.json"), "w"), indent=1)
