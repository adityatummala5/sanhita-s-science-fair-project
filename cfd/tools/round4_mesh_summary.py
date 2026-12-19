#!/usr/bin/env python3
"""Round 4 mesh check: platelets of the round 4 designs against bare, R2 and O3b_02 on the coarse,
medium and fine5 meshes (same seeds' settings as Run A: fixed model, parcel weight 8).

    python3 tools/round4_mesh_summary.py [--extra DIR ...]     (from cfd/)

Seeds: medium from results/3_lad_waveform/fixed_model_medium/<design>/, coarse and fine5 from
results/3_lad_waveform/mesh_convergence/platelets/<mesh>/<design>/, plus any --extra folder laid out
as <mesh>/<design>/seed<N>/summary.json (for reference seeds pushed elsewhere). A seed number found
twice is counted once. Writes opt/results/round4/summary_mesh_platelets.csv: mean, SD, n, change
against bare / R2 / O3b_02 with Fieller 95% CI and Welch p. Flow metrics come from
results/3_lad_waveform/{round4_flow_cases,s12_flow_cases}/<mesh>/<design>/metrics.json.
"""
import argparse, csv, glob, json, os, sys
import numpy as np
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from round4_summary import ratio_ci

CFD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAD = os.path.join(CFD, "results", "3_lad_waveform")
REFS = ["bare", "R2_big_round", "O3b_02"]
DESIGNS = REFS + ["R4_TVW120_90", "R4_DVW118_90"]


def seed_values(mesh, d, extra):
    roots = [os.path.join(LAD, "fixed_model_medium", d)] if mesh == "medium" else [os.path.join(LAD, "mesh_convergence", "platelets", mesh, d)]
    roots += [os.path.join(e, mesh, d) for e in extra]
    got = {}
    for r in roots:
        for f in glob.glob(os.path.join(r, "seed*", "summary.json")):
            k = int(os.path.basename(os.path.dirname(f))[4:])
            s = json.load(open(f))
            if s.get("parcel_weight_platelets") == 8.0:
                got.setdefault(k, s["platelets_adhered_to_stent"])
    return np.array([got[k] for k in sorted(got)], float)


def slow_flow(mesh, d):
    for base in ("round4_flow_cases", "s12_flow_cases"):
        p = os.path.join(LAD, base, mesh if not (mesh == "medium" and base == "s12_flow_cases") else "medium", d, "metrics.json")
        if os.path.exists(p):
            m = json.load(open(p))
            return m["wall_stented_area_mm2"] * m["wall_stented_lowWSS_area_pct"] / 100 + m["stent_area_mm2"] * m["stent_lowWSS_area_pct"] / 100
    return None


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--extra", nargs="*", default=[]); a = ap.parse_args()
    rows = []
    for mesh in ("coarse", "medium", "fine5"):
        data = {d: seed_values(mesh, d, a.extra) for d in DESIGNS}
        sf = {d: slow_flow(mesh, d) for d in DESIGNS}
        for d in DESIGNS:
            x = data[d]
            if len(x) < 2:
                continue
            row = {"mesh": mesh, "design": d, "seeds": len(x), "adhered_mean": round(x.mean()), "adhered_sd": round(x.std(ddof=1)),
                   "slow_flow_mm2": round(sf[d], 3) if sf[d] else ""}
            if sf[d] and sf.get("bare"):
                row["slow_flow_vs_bare_pct"] = round(100 * (sf[d] / sf["bare"] - 1), 1)
            for ref in REFS:
                if ref == d or len(data[ref]) < 2:
                    continue
                r, lo, hi = ratio_ci(x, data[ref])
                row[f"vs_{ref}_pct"] = round(100 * (r - 1), 1)
                row[f"vs_{ref}_ci95"] = f"{100 * (lo - 1):.1f} to {100 * (hi - 1):.1f}"
                row[f"p_vs_{ref}"] = float(f"{stats.ttest_ind(x, data[ref], equal_var=False).pvalue:.2g}")
            rows.append(row)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    out = os.path.join(CFD, "opt", "results", "round4", "summary_mesh_platelets.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, restval=""); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(", ".join(f"{k}={v}" for k, v in r.items()))


if __name__ == "__main__":
    main()
