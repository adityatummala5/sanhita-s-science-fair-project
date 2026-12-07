#!/usr/bin/env python3
"""Evaluate optimizer candidates on a cloud computer. Run from cfd/.

  python3 opt/evaluate.py screen NAME [NAME ...]   low fidelity: steady flow on the coarse mesh + coarse crown test
  python3 opt/evaluate.py full NAME [--seeds 3]    full fidelity: pulsatile flow on the medium mesh, platelet
                                                   runs, standard crown test
  python3 opt/evaluate.py crimp NAME [NAME ...]    crimp to 1.1 mm and expand (strength/crimp_expand.py)

Candidates come from opt/round<N>_candidates.json. Results go to opt/results/round<N>/<fidelity>/<NAME>.json,
where N is the round the candidate belongs to.
"""
import argparse, glob, json, os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__)); CFD = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(CFD, "pipeline"))
import designs as dz
import paths

PY = sys.executable
CANDS = {}
for _f in sorted(glob.glob(os.path.join(HERE, "round*_candidates.json"))):
    _rnd = os.path.basename(_f)[len("round"):-len("_candidates.json")]
    for _c in json.load(open(_f)):
        CANDS.setdefault(_c["name"], dict(_c, round=_rnd))
dz.add_to_config([c["entry"] for c in CANDS.values() if "entry" in c])


def sh(cmd, log):
    t = time.time()
    with open(log, "w") as f:
        r = subprocess.run(cmd, cwd=CFD, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode:
        raise RuntimeError(f"{' '.join(cmd)} failed, see {log}")
    return time.time() - t


def flow_summary(m):
    wall, stent = m["wall_stented_area_mm2"], m["stent_area_mm2"]
    return {"lowshear_wall_plus_strut_mm2": wall * m["wall_stented_lowWSS_area_pct"] / 100 + stent * m["stent_lowWSS_area_pct"] / 100,
            "wall_lowWSS_pct": m["wall_stented_lowWSS_area_pct"], "wall_TAWSS_Pa": m["wall_stented_TAWSS_mean_Pa"],
            "recirc_mm3": m["recirc_volume_mm3"], "pressure_drop_Pa": m["pressure_drop_Pa"], "exposed_wall_mm2": wall}


def strength(name, h, nz, threads, out):
    os.makedirs(out, exist_ok=True)
    os.environ.setdefault("CCX_TIMEOUT_S", "1800" if h >= 0.02 else "5400")
    wd = os.path.join(out, f"{name}_h{h:g}_nz{nz}")
    t = sh([PY, "strength/crown_fea.py", "--design", name, "--h", str(h), "--nz", str(nz), "--threads", str(threads), "--out", out],
           os.path.join(out, f"{name}_h{h:g}.log"))
    r = json.load(open(os.path.join(wd, "result.json")))
    return {"crush_kPa": r["radial_strength_kPa"], "stiffness_kPa_per_pct": r["elastic_radial_stiffness_kPa_per_pct"],
            "recoil_pct": r["recoil_pct"], "crown_metal_mm3": r["volume_mm3"], "fea_min": t / 60}


def screen(name):
    out = os.path.join(HERE, "results", f"round{CANDS[name]['round']}", "screen"); os.makedirs(out, exist_ok=True)
    logs = os.path.join("/workspace", "optlogs"); os.makedirs(logs, exist_ok=True)
    t = sh([PY, "run.py", "--mode", "steady", "--preset", "coarse", "--only", name, "--np", "4", "--skip-existing"], os.path.join(logs, f"{name}_steady.log"))
    m = json.load(open(os.path.join(CFD, "runs", "coarse-steady", name, "metrics.json")))
    g = json.load(open(os.path.join(CFD, "geometry_out", f"{name}.json")))
    res = {"name": name, "fidelity": "screen", "params": CANDS[name]["params"], "cfd_min": t / 60,
           "metal_change_pct": g.get("volume_change_pct", 0.0), **flow_summary(m)}
    res.update(strength(name, 0.02, 2, 4, "/workspace/optfea"))
    res["fabrication_score"], res["thinnest_feature_um"] = dz.fabrication(CANDS[name]["params"])
    json.dump(res, open(os.path.join(out, f"{name}.json"), "w"), indent=1); print(json.dumps(res))


def full(name, seeds):
    out = os.path.join(HERE, "results", f"round{CANDS[name]['round']}", "full"); os.makedirs(out, exist_ok=True)
    logs = os.path.join("/workspace", "optlogs"); os.makedirs(logs, exist_ok=True)
    t = sh([PY, "compare_platelets.py", "--preset", "medium", "--designs", name, "--stage", "cfd", "--np", "8"], os.path.join(logs, f"{name}_cfd.log"))
    seed1 = ("import sys; sys.argv=['x']; import compare_platelets as cp; cp.LABEL[%r]=%r; cp.configure('medium',[%r]); "
             "cfg,dom=cp.setup(); cp.stage_platelets(cfg,dom,False)" % (name, name, name))
    procs = [subprocess.Popen([PY, "-c", seed1], cwd=CFD, stdout=open(os.path.join(logs, f"{name}_seed1.log"), "w"), stderr=subprocess.STDOUT)]
    if seeds > 1:
        procs.append(subprocess.Popen([PY, "seeds.py", "--design", name, "--seeds", ",".join(str(k) for k in range(2, seeds + 1)), "--jobs", str(seeds - 1)],
                                      cwd=CFD, stdout=open(os.path.join(logs, f"{name}_seeds.log"), "w"), stderr=subprocess.STDOUT))
    st = strength(name, 0.015, 3, 8 - seeds, "/workspace/optfea")
    for p in procs:
        p.wait()
    files = [os.path.join(paths.LAD, "platelet_comparison_medium_lad", name, "summary.json")] + \
            sorted(glob.glob(os.path.join(paths.LAD, "seeds_medium_lad", name, "seed*", "summary.json")))
    adh = [json.load(open(f))["platelets_adhered_to_stent"] for f in files if os.path.exists(f)]
    dens = [json.load(open(f))["mean_deposit_density_per_mm2"] for f in files if os.path.exists(f)]
    m = json.load(open(os.path.join(CFD, "runs", "medium-pulsatile", name, "metrics.json")))
    g = json.load(open(os.path.join(CFD, "geometry_out", f"{name}.json")))
    import statistics as S
    res = {"name": name, "fidelity": "full", "params": CANDS[name]["params"], "cfd_min": t / 60, "metal_change_pct": g.get("volume_change_pct", 0.0),
           **flow_summary(m), "platelets_adhered": adh, "platelets_mean": S.mean(adh), "platelets_sd": S.stdev(adh) if len(adh) > 1 else None,
           "density_mean": S.mean(dens), **st}
    res["fabrication_score"], res["thinnest_feature_um"] = dz.fabrication(CANDS[name]["params"])
    json.dump(res, open(os.path.join(out, f"{name}.json"), "w"), indent=1); print(json.dumps(res))


def crimp(name, threads=4):
    out = os.path.join(HERE, "results", f"round{CANDS[name]['round']}", "crimp"); os.makedirs(out, exist_ok=True)
    logs = os.path.join("/workspace", "optlogs"); os.makedirs(logs, exist_ok=True)
    wd = "/workspace/crimp"
    sh([PY, "strength/crimp_expand.py", "--design", name, "--threads", str(threads), "--out", wd],
       os.path.join(logs, f"{name}_crimp.log"))
    res = json.load(open(os.path.join(wd, name, "crimp_expand.json")))
    json.dump(res, open(os.path.join(out, f"{name}.json"), "w"), indent=1); print(json.dumps(res))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=["screen", "full", "crimp"]); ap.add_argument("names", nargs="+")
    ap.add_argument("--seeds", type=int, default=3); ap.add_argument("--threads", type=int, default=4); a = ap.parse_args()
    for n in a.names:
        try:
            if a.mode == "screen":
                screen(n)
            elif a.mode == "crimp":
                crimp(n, a.threads)
            else:
                full(n, a.seeds)
        except Exception as ex:
            print(f"FAILED {n}: {ex}", flush=True)
