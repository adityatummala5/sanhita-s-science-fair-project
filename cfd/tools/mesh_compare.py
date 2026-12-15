#!/usr/bin/env python3
"""Coarse vs medium mesh for bare and R2 (step 1C without the fine level).

    python3 tools/mesh_compare.py

A three-grid Grid Convergence Index (Celik et al. 2008; tools/gci.py) needs a fine-mesh solution, which
was stopped for budget (mesh_convergence/fine_attempt.json). This table gives what two grids can: each
quantity on both meshes, its change from coarse to medium, and the R2-vs-bare difference on each mesh.
Flow from s12_flow_cases/<coarse|medium>/<design>/; platelets from mesh_convergence/platelets/coarse/ and
fixed_model_medium/ (mean, SD and Welch t-test over seeds). Writes mesh_convergence/coarse_vs_medium.csv.
"""
import csv, glob, json, os
import numpy as np
from scipy import stats

CFD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAD = os.path.join(CFD, "results", "3_lad_waveform")
OUT = os.path.join(LAD, "mesh_convergence")
FLOW = os.path.join(LAD, "s12_flow_cases")


def slow_flow(m):
    return m["wall_stented_area_mm2"] * m["wall_stented_lowWSS_area_pct"] / 100 + \
        m["stent_area_mm2"] * m["stent_lowWSS_area_pct"] / 100


def seeds(design, grid):
    pat = os.path.join(OUT, "platelets", "coarse", design, "seed*", "summary.json") if grid == "coarse" else \
        os.path.join(LAD, "fixed_model_medium", design, "seed*", "summary.json")
    return np.array([json.load(open(p))["platelets_adhered_to_stent"] for p in glob.glob(pat)])


def main():
    rows = []
    vals = {}
    for d in ("bare", "R2_big_round"):
        for g in ("coarse", "medium"):
            m = json.load(open(os.path.join(FLOW, g, d, "metrics.json")))
            cells = json.load(open(os.path.join(FLOW, g, d, "mesh.json")))["cells"]
            pl = seeds(d, g)
            vals[(d, g)] = {"cells": cells, "wall_TAWSS_Pa": m["wall_stented_TAWSS_mean_Pa"],
                            "slow_flow_area_mm2": slow_flow(m), "wall_lowshear_pct": m["wall_stented_lowWSS_area_pct"],
                            "platelets_adhered": pl}
    for q in ("wall_TAWSS_Pa", "slow_flow_area_mm2", "wall_lowshear_pct", "platelets_adhered"):
        for d in ("bare", "R2_big_round"):
            c, m = vals[(d, "coarse")][q], vals[(d, "medium")][q]
            cm, mm = (np.mean(c), np.mean(m)) if q == "platelets_adhered" else (c, m)
            r = {"quantity": q, "design": d, "cells_coarse": vals[(d, "coarse")]["cells"],
                 "cells_medium": vals[(d, "medium")]["cells"], "coarse": round(float(cm), 5),
                 "medium": round(float(mm), 5), "coarse_to_medium_pct": round(100 * (mm / cm - 1), 2)}
            if q == "platelets_adhered":
                r.update({"seeds_coarse": len(c), "seeds_medium": len(m),
                          "sd_coarse": round(float(np.std(c, ddof=1)), 1) if len(c) > 1 else "",
                          "sd_medium": round(float(np.std(m, ddof=1)), 1) if len(m) > 1 else ""})
            rows.append(r)
        for g in ("coarse", "medium"):
            b, r2 = vals[("bare", g)][q], vals[("R2_big_round", g)][q]
            if q == "platelets_adhered":
                if len(b) < 2 or len(r2) < 2:
                    continue
                p = float(stats.ttest_ind(r2, b, equal_var=False).pvalue)
                b, r2 = np.mean(b), np.mean(r2)
            else:
                p = ""
            rows.append({"quantity": q, "design": f"R2 vs bare, {g}", "coarse_to_medium_pct": "",
                         "R2_vs_bare_pct": round(100 * (r2 / b - 1), 2), "welch_p": round(p, 6) if p != "" else ""})
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(OUT, "coarse_vs_medium.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
