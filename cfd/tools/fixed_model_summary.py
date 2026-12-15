#!/usr/bin/env python3
"""Platelet and flow summary for the fixed platelet model (step 1A, medium mesh, real LAD waveform).

    python3 tools/fixed_model_summary.py

Scans every design folder under results/3_lad_waveform/fixed_model_medium/ (each with seed<N>/summary.json),
so designs added later (such as round-3 optimizer winners) are picked up without changes. Flow metrics come
from results/3_lad_waveform/s12_flow_cases/medium/<design>/metrics.json (the re-solved flow cases), and
the old numbers from results/3_lad_waveform/medium-pulsatile_lad/metrics.csv and, for O1_17,
opt/results/round1/full/O1_17.json.

Writes into fixed_model_medium/:
  platelet_summary.csv   per design: seeds, parcel weight, adhered platelets mean and SD, deposits per mm2,
                         luminal vs side split, percent change and Welch t-test against bare
  pairwise_faired.csv    Welch t-tests between every pair of non-bare designs, with Holm-adjusted p-values
  flow_summary.csv       flow metrics of each re-solved case next to the old numbers
"""
import csv, glob, itertools, json, os
import numpy as np
from scipy import stats

CFD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAD = os.path.join(CFD, "results", "3_lad_waveform")
ROOT = os.path.join(LAD, "fixed_model_medium")
FLOW = os.path.join(LAD, "s12_flow_cases", "medium")
CONTROL = "bare"


def load_seeds(folder):
    """List of seed summaries under folder/seed<N>/summary.json, sorted by seed."""
    out = []
    for p in sorted(glob.glob(os.path.join(folder, "seed*", "summary.json")),
                    key=lambda s: int(os.path.basename(os.path.dirname(s))[4:])):
        out.append(json.load(open(p)))
    return out


def seed_metrics(runs):
    """Per-seed arrays of the reported platelet metrics."""
    f = lambda k: np.array([r[k] for r in runs], float)
    adh, agg = f("platelets_adhered_to_stent"), f("platelets_aggregated")
    w = runs[0]["parcel_weight_platelets"]
    return {
        "adhered": adh,
        "aggregated": agg,
        "deposits_per_mm2": f("mean_deposit_density_per_mm2"),
        "adhered_per_mm2": adh / f("stent_wetted_area_mm2"),
        "luminal": f("platelets_adhered_luminal_face"),
        "side": f("platelets_adhered_strut_sides"),
        "parcels_adhered": adh / w,
        "weight": w,
    }


def welch(a, b):
    if len(a) < 2 or len(b) < 2:
        return float("nan")
    return float(stats.ttest_ind(a, b, equal_var=False).pvalue)


def holm(ps):
    """Holm-Bonferroni adjusted p-values (same order as ps)."""
    ps = np.asarray(ps, float)
    order = np.argsort(ps)
    adj = np.empty_like(ps)
    m, run = len(ps), 0.0
    for i, k in enumerate(order):
        run = max(run, min(1.0, (m - i) * ps[k]))
        adj[k] = run
    return adj


def slow_flow(m):
    """Slow-flow area: area with TAWSS below 0.4 Pa on the exposed stented wall plus the strut surface (mm2)."""
    return m["wall_stented_area_mm2"] * m["wall_stented_lowWSS_area_pct"] / 100 + \
        m["stent_area_mm2"] * m["stent_lowWSS_area_pct"] / 100


FLOW_KEYS = [("wall_TAWSS_Pa", lambda m: m["wall_stented_TAWSS_mean_Pa"]),
             ("slow_flow_area_mm2", slow_flow),
             ("wall_lowshear_pct", lambda m: m["wall_stented_lowWSS_area_pct"]),
             ("recirc_volume_mm3", lambda m: m["recirc_volume_mm3"]),
             ("pressure_drop_Pa", lambda m: m["pressure_drop_Pa"])]


def old_flow():
    old = {}
    p = os.path.join(LAD, "medium-pulsatile_lad", "metrics.csv")
    for r in csv.DictReader(open(p)):
        m = {k: float(v) for k, v in r.items() if k not in ("design", "mode", "mesh_ok") and v not in ("", "None")}
        old[r["design"]] = {k: fn(m) for k, fn in FLOW_KEYS}
    for mp in glob.glob(os.path.join(LAD, "medium-pulsatile_lad", "*", "metrics.json")):
        d = os.path.basename(os.path.dirname(mp))
        if d not in old:
            m = json.load(open(mp))
            old[d] = {k: fn(m) for k, fn in FLOW_KEYS}
    o = os.path.join(CFD, "opt", "results", "round1", "full", "O1_17.json")
    if os.path.exists(o):
        j = json.load(open(o))
        old["O1_17"] = {"wall_TAWSS_Pa": j["wall_TAWSS_Pa"], "slow_flow_area_mm2": j["lowshear_wall_plus_strut_mm2"],
                        "wall_lowshear_pct": j["wall_lowWSS_pct"], "recirc_volume_mm3": j["recirc_mm3"],
                        "pressure_drop_Pa": j["pressure_drop_Pa"]}
    return old


def main():
    designs = sorted(d for d in os.listdir(ROOT) if os.path.isdir(os.path.join(ROOT, d)) and load_seeds(os.path.join(ROOT, d)))
    designs = [CONTROL] + [d for d in designs if d != CONTROL] if CONTROL in designs else designs
    data = {d: seed_metrics(load_seeds(os.path.join(ROOT, d))) for d in designs}
    weights = {round(v["weight"], 4) for v in data.values()}
    if len(weights) > 1:
        print(f"WARNING: designs use different parcel weights: {weights}")
    rows = []
    ctl = data.get(CONTROL)
    for d in designs:
        x = data[d]
        n = len(x["adhered"])
        sd = lambda a: float(a.std(ddof=1)) if len(a) > 1 else float("nan")
        r = {"design": d, "seeds": n, "parcel_weight": round(x["weight"], 3),
             "adhered_mean": round(x["adhered"].mean(), 1), "adhered_sd": round(sd(x["adhered"]), 1),
             "adhered_cv_pct": round(100 * sd(x["adhered"]) / x["adhered"].mean(), 1) if x["adhered"].mean() else "",
             "parcels_adhered_mean": round(x["parcels_adhered"].mean(), 1),
             "deposits_per_mm2_mean": round(x["deposits_per_mm2"].mean(), 1),
             "deposits_per_mm2_sd": round(sd(x["deposits_per_mm2"]), 1),
             "luminal_mean": round(x["luminal"].mean(), 1), "side_mean": round(x["side"].mean(), 1),
             "luminal_pct": round(100 * x["luminal"].sum() / max(x["adhered"].sum(), 1e-9), 1),
             "aggregated_mean": round(x["aggregated"].mean(), 1)}
        if ctl is not None and d != CONTROL:
            for k in ("adhered", "deposits_per_mm2"):
                r[f"{k}_vs_bare_pct"] = round(100 * (x[k].mean() / ctl[k].mean() - 1), 1)
                r[f"{k}_vs_bare_welch_p"] = round(welch(x[k], ctl[k]), 5)
        rows.append(r)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(ROOT, "platelet_summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    faired = [d for d in designs if d != CONTROL]
    pairs = list(itertools.combinations(faired, 2))
    prow = []
    for k in ("adhered", "deposits_per_mm2"):
        ps = [welch(data[a][k], data[b][k]) for a, b in pairs]
        adj = holm(ps) if ps else []
        for (a, b), p, pa in zip(pairs, ps, adj):
            prow.append({"metric": k, "design": a, "vs": b,
                         "diff_pct": round(100 * (data[a][k].mean() / data[b][k].mean() - 1), 1),
                         "welch_p": round(p, 5), "holm_p": round(float(pa), 5), "n_comparisons": len(pairs)})
    if prow:
        with open(os.path.join(ROOT, "pairwise_faired.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(prow[0]))
            w.writeheader()
            w.writerows(prow)

    old = old_flow()
    frow = []
    for d in sorted(os.listdir(FLOW)) if os.path.isdir(FLOW) else []:
        mp = os.path.join(FLOW, d, "metrics.json")
        if not os.path.exists(mp):
            continue
        m = json.load(open(mp))
        r = {"design": d, "cells": m.get("cells")}
        for k, fn in FLOW_KEYS:
            r[k] = round(fn(m), 5)
            if d in old:
                r[f"{k}_old"] = round(old[d][k], 5)
                r[f"{k}_change_pct"] = round(100 * (r[k] / old[d][k] - 1), 2) if old[d][k] else ""
        frow.append(r)
    if frow:
        fields = list(dict.fromkeys(k for r in frow for k in r))
        with open(os.path.join(ROOT, "flow_summary.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            w.writerows(frow)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
