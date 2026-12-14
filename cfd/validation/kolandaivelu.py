#!/usr/bin/env python3
"""Validation case 1: Kolandaivelu et al. 2011 (Circulation 123:1400), thin (81 um) vs thick (162 um)
bare-metal stent struts.

Paper: thick struts gave 1.49 +/- 0.20 times the lactate dehydrogenase signal (adherent platelets and
cells) of thin struts in a collagen-coated 3.18 mm flow loop (n = 8 per group, p < 0.001); their 2D
steady flow model at Reynolds number 242 gave 3.6 times the downstream and 1.4 times the upstream
recirculation area for thick struts.

Ours: the project's bare stent with struts scaled to 81 and 162 um thick (validation/kolandaivelu2011.json),
medium mesh, pulsatile flow at their 200 mL/min peak, and a steady run at the Reynolds-242 flow.
Platelets: the fixed model, 5 seeds per design, with
  * an inert wall (pipeline/platelets.py simulate(), exactly as in the main project runs), and
  * a reactive wall (validation/vplatelets.py), as in the experiment, where the stented tube segment
    was coated with collagen.

Stages (run from cfd/):
  python3 validation/kolandaivelu.py cfd --np 14            # pulsatile + steady flow for both designs
  python3 validation/kolandaivelu.py equivalence            # vplatelets loop == simulate() check
  python3 validation/kolandaivelu.py platelets --jobs 20 --weight W
  python3 validation/kolandaivelu.py recirc                 # recirculation split up/downstream of struts
  python3 validation/kolandaivelu.py summary                # tables into results/5_validation/kolandaivelu2011
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
CFD = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(CFD, "pipeline"))
sys.path.insert(0, CFD)
sys.path.insert(0, HERE)

CONFIG = os.path.join(HERE, "kolandaivelu2011.json")
DESIGNS = ["kol_thin81", "kol_thick162"]
LABEL = {"kol_thin81": "thin struts, 81 um", "kol_thick162": "thick struts, 162 um"}
RUNS = {m: os.path.join(CFD, "runs", f"medium-{m}-kolandaivelu") for m in ("pulsatile", "steady")}
OUT = os.path.join(CFD, "results", "5_validation", "kolandaivelu2011")
SEED_R_MIN = 1.38    # 50 um inside the thick strut tip (r = 1.438 mm); same for both designs
PAPER = {"ldh_thin": (1.00, 0.15), "ldh_thick": (1.49, 0.20), "n": 8,
         "recirc_down_ratio": 3.6, "recirc_up_ratio": 1.4}


def _cfg():
    import run
    return run.load_config(CONFIG)


def _dom(cfg):
    import case as fc
    w = cfg["window"]
    return fc.Domain(x0=w["x0"], x1=w["x1"], theta0_deg=w["theta0_deg"], theta1_deg=w["theta1_deg"],
                     **cfg.get("domain", {}))


def stage_cfd(np_, modes):
    """Both designs at once, each on np_ cores (steady runs after the pulsatile ones, unless asked alone)."""
    procs = []
    for mode in modes:
        extra = ["--cycles", "2", "--snapshots", "20", "--keep-snapshots"] if mode == "pulsatile" else []
        for d in DESIGNS:
            if os.path.exists(os.path.join(RUNS[mode], d, "metrics.json")):
                continue
            log = open(os.path.join(CFD, f"log_kol_{mode}_{d}.txt"), "w")
            procs.append((d, mode, subprocess.Popen(
                [sys.executable, os.path.join(CFD, "run.py"), "--config", CONFIG, "--preset", "medium",
                 "--mode", mode, "--only", d, "--np", str(np_)] + extra,
                cwd=CFD, stdout=log, stderr=subprocess.STDOUT)))
        bad = [(d, m) for d, m, p in procs if p.wait() != 0]
        procs = []
        if bad:
            sys.exit(f"CFD failed: {bad}")


def _ktag(krs):
    return f"krs_{krs:.1e}".replace("e-0", "e-")


def _params(seed, weight, n_cycles=2.0, krs=3.7e-5):
    import platelets as pl
    kw = dict(n_cycles=n_cycles, seed=seed, seed_r_min_mm=SEED_R_MIN, k_rs_m_s=krs)
    if weight:
        kw["parcel_weight"] = weight
    return pl.PlateletParams(**kw)


def _one(job):
    design, seed, wall, weight, krs = job
    import animate
    import platelets as pl
    import vplatelets as vp
    cfg = _cfg()
    dom = _dom(cfg)
    period = cfg["inlet"]["period_s"]
    cdir = os.path.join(RUNS["pulsatile"], design)
    stl = os.path.join(CFD, "geometry_out", f"{design}.stl")
    out = os.path.join(OUT, _ktag(krs), f"{wall}_wall", design, f"seed{seed}")
    if os.path.exists(os.path.join(out, "summary.json")):
        return design, seed, wall, krs, "exists"
    times = animate.snapshot_times(cdir, period)
    p = _params(seed, weight, krs=krs)
    if wall == "inert":
        pl.simulate(cdir, times, period, dom, stl, out, p, title=f"{LABEL[design]} seed {seed}",
                    timeseries_name="platelet_timeseries.csv")
        for f in ("frames.npz", "platelets.gif"):       # large; regenerate if needed
            if os.path.exists(os.path.join(out, f)):
                os.remove(os.path.join(out, f))
    else:
        vp.simulate(cdir, times, period, dom, stl, out, p, reactive_wall=True,
                    title=f"{LABEL[design]} seed {seed}, collagen wall")
    return design, seed, wall, krs, "done"


def stage_equivalence(weight):
    import animate
    import vplatelets as vp
    cfg = _cfg()
    dom = _dom(cfg)
    period = cfg["inlet"]["period_s"]
    d = DESIGNS[0]
    cdir = os.path.join(RUNS["pulsatile"], d)
    res = vp.check_equivalence(cdir, animate.snapshot_times(cdir, period), period, dom,
                               os.path.join(CFD, "geometry_out", f"{d}.stl"),
                               os.path.join(OUT, "equivalence_check"), _params(1, weight, n_cycles=0.2))
    if not res["identical"]:
        sys.exit("validation loop differs from pipeline simulate()")


def stage_platelets(jobs, weight, seeds, walls, krss):
    work = [(d, s, w, weight, k) for k in krss for w in walls for d in DESIGNS for s in seeds]
    with ProcessPoolExecutor(jobs) as ex:
        for r in ex.map(_one, work):
            print(*r, flush=True)


def recirc_split(cdir, stl, dom, mode):
    """Reversed-axial-flow volume near the struts, split by which side of its nearest strut a cell
    lies: downstream (nearest strut surface faces +x), upstream (faces -x), or above the strut."""
    import numpy as np
    import pyvista as pv
    import trimesh
    from scipy.spatial import cKDTree
    foam = os.path.join(cdir, "case.foam")
    open(foam, "a").close()
    r = pv.OpenFOAMReader(foam)
    ts = [t for t in r.time_values if t > 0]
    r.set_active_time_value(ts[-1])
    vol = r.read()["internalMesh"]
    cd = vol.cell_data
    U = np.asarray(cd["UMean"] if (mode == "pulsatile" and "UMean" in cd) else cd["U"])
    cv = np.asarray(vol.compute_cell_sizes(length=False, area=False).cell_data["Volume"]) * 1e9
    C = np.asarray(vol.cell_centers().points) * 1e3
    reg = (C[:, 0] >= dom.x0) & (C[:, 0] <= dom.x1 + 1.0)
    rev = reg & (U[:, 0] < 0)
    m = trimesh.load(stl)
    pts, fid = trimesh.sample.sample_surface_even(m, int(m.area / 0.0025 ** 2), seed=0)
    nrm = m.face_normals[fid]
    d, i = cKDTree(pts).query(C[rev])
    nx = nrm[i, 0]
    down = nx > 0.5
    up = nx < -0.5
    return {"recirc_total_mm3": float(cv[rev].sum()), "recirc_downstream_mm3": float(cv[rev][down].sum()),
            "recirc_upstream_mm3": float(cv[rev][up].sum()), "recirc_other_mm3": float(cv[rev][~down & ~up].sum()),
            "recirc_cells": int(rev.sum())}


def stage_recirc():
    cfg = _cfg()
    dom = _dom(cfg)
    res = {}
    for mode in ("steady", "pulsatile"):
        for d in DESIGNS:
            cdir = os.path.join(RUNS[mode], d)
            if os.path.exists(os.path.join(cdir, "metrics.json")):
                res[f"{mode}/{d}"] = recirc_split(cdir, os.path.join(CFD, "geometry_out", f"{d}.stl"), dom, mode)
                res[f"{mode}/{d}"]["flow_metrics"] = json.load(open(os.path.join(cdir, "metrics.json")))
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(os.path.join(OUT, "recirculation.json"), "w"), indent=2)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "flow_metrics"} for k, v in res.items()}, indent=1))


def _welch(a, b):
    from scipy import stats
    t, p = stats.ttest_ind(a, b, equal_var=False)
    return float(t), float(p)


def stage_summary():
    out = {"paper": PAPER, "ours": {}}
    for kt in sorted(x for x in os.listdir(OUT) if x.startswith("krs_")):
        out["ours"][kt] = _summary_k(os.path.join(OUT, kt))
    rp = os.path.join(OUT, "recirculation.json")
    if os.path.exists(rp):
        rc = json.load(open(rp))
        for mode in ("steady", "pulsatile"):
            a, b = rc.get(f"{mode}/{DESIGNS[0]}"), rc.get(f"{mode}/{DESIGNS[1]}")
            if a and b:
                out["ours"][f"recirculation_{mode}"] = {
                    k: {"thin": a[k], "thick": b[k], "ratio": b[k] / a[k] if a[k] else None}
                    for k in ("recirc_total_mm3", "recirc_downstream_mm3", "recirc_upstream_mm3")}
    json.dump(out, open(os.path.join(OUT, "comparison.json"), "w"), indent=2, default=float)
    print(json.dumps(out, indent=1, default=float))


def _summary_k(root):
    import numpy as np
    rows = []
    per = {}
    for wall in ("inert", "reactive"):
        for d in DESIGNS:
            base = os.path.join(root, f"{wall}_wall", d)
            if not os.path.isdir(base):
                continue
            for s in sorted(os.listdir(base)):
                f = os.path.join(base, s, "summary.json")
                if not os.path.exists(f):
                    continue
                j = json.load(open(f))
                row = {"wall": wall, "design": d, "seed": s,
                       "strut_adhered": j["platelets_adhered_to_stent"],
                       "aggregated": j["platelets_aggregated"],
                       "wall_stented": j.get("platelets_on_wall_stented", 0.0),
                       "total_stented_segment": j.get("platelets_total_in_stented_segment",
                                                      j["platelets_adhered_to_stent"] + j["platelets_aggregated"]),
                       "stent_area_mm2": j["stent_wetted_area_mm2"],
                       "injected": j["platelets_injected"], "weight": j["parcel_weight_platelets"],
                       "runtime_min": round(j["runtime_min"], 1)}
                rows.append(row)
                per.setdefault((wall, d), []).append(row)
    if not rows:
        return {}
    with open(os.path.join(root, "seeds.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    out = {}
    for wall in ("inert", "reactive"):
        if (wall, DESIGNS[0]) not in per or (wall, DESIGNS[1]) not in per:
            continue
        res = {}
        for key in ("strut_adhered", "aggregated", "wall_stented", "total_stented_segment"):
            a = np.array([r[key] for r in per[(wall, DESIGNS[0])]])
            b = np.array([r[key] for r in per[(wall, DESIGNS[1])]])
            if a.mean() == 0 and b.mean() == 0:
                continue
            ent = {"thin_mean": a.mean(), "thin_sd": a.std(ddof=1) if len(a) > 1 else 0.0,
                   "thick_mean": b.mean(), "thick_sd": b.std(ddof=1) if len(b) > 1 else 0.0,
                   "n_thin": len(a), "n_thick": len(b)}
            ent["ratio_thick_over_thin"] = b.mean() / a.mean() if a.mean() else None
            if len(a) > 1 and len(b) > 1:
                ent["welch_t"], ent["p"] = _welch(b, a)
            res[key] = ent
        sa = [r["stent_area_mm2"] for r in per[(wall, DESIGNS[0])]][0]
        sb = [r["stent_area_mm2"] for r in per[(wall, DESIGNS[1])]][0]
        res["stent_area_mm2"] = {"thin": sa, "thick": sb, "ratio": sb / sa}
        out[wall] = res
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["cfd", "equivalence", "platelets", "recirc", "summary"])
    ap.add_argument("--np", type=int, default=14)
    ap.add_argument("--modes", default="pulsatile,steady")
    ap.add_argument("--jobs", type=int, default=20)
    ap.add_argument("--weight", type=float, default=None)
    ap.add_argument("--seeds", default="1,2,3,4,5")
    ap.add_argument("--walls", default="inert,reactive")
    ap.add_argument("--krs", default="3.7e-5,3.7e-6", help="resting adhesion constants (m/s) to run")
    a = ap.parse_args()
    os.chdir(CFD)
    if a.stage == "cfd":
        stage_cfd(a.np, a.modes.split(","))
    elif a.stage == "equivalence":
        stage_equivalence(a.weight)
    elif a.stage == "platelets":
        stage_platelets(a.jobs, a.weight, [int(s) for s in a.seeds.split(",")], a.walls.split(","),
                        [float(k) for k in a.krs.split(",")])
    elif a.stage == "recirc":
        stage_recirc()
    else:
        stage_summary()
