#!/usr/bin/env python3
"""Grid Convergence Index (GCI) for bare and R2 on the coarse, medium and fine meshes (step 1C).

    python3 tools/gci.py

Method: Celik, Ghia, Roache and Freitas 2008, "Procedure for estimation and reporting of uncertainty due to
discretization in CFD applications", J Fluids Eng 130:078001.
  h   = (V / N)^(1/3), the representative cell size for a global quantity (Eq. 1); the domain volume V is the
        same on every mesh, so the refinement ratios are r21 = (N1/N2)^(1/3), r32 = (N2/N3)^(1/3),
        with grid 1 = fine, 2 = medium, 3 = coarse.
  p   = |ln|e32/e21| + q(p)| / ln(r21), q(p) = ln((r21^p - s)/(r32^p - s)), s = sign(e32/e21)  (Eq. 3, unequal
        ratios), solved by fixed-point iteration from the first term; e32 = phi3 - phi2, e21 = phi2 - phi1.
  phi_ext21 = (r21^p phi1 - phi2)/(r21^p - 1)                                         (Eq. 4)
  e_a21 = |(phi1 - phi2)/phi1|, e_ext21 = |(phi_ext21 - phi1)/phi_ext21|              (Eqs. 5, 6)
  GCI_fine21 = 1.25 e_a21 / (r21^p - 1)                                               (Eq. 7)
The medium mesh is the one every other result uses, so the medium-mesh index
GCI_medium32 = 1.25 e_a32 / (r32^p - 1), e_a32 = |(phi2 - phi3)/phi2| (Eq. 7 applied to grids 2 and 3) is also
reported. Oscillatory convergence (e32/e21 < 0) is flagged; the paper's procedure still applies, using the
absolute value in Eq. 3.

Inputs: results/3_lad_waveform/s12_flow_cases/<coarse|medium|fine>/<design>/{metrics,mesh}.json for flow and
cell counts; platelets from mesh_convergence/platelets/<coarse|fine>/<design>/seed*/summary.json and
fixed_model_medium/<design>/seed*/summary.json (medium).
Writes mesh_convergence/gci.csv and mesh_convergence/bare_vs_R2.csv.
"""
import csv, glob, json, math, os
import numpy as np

CFD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAD = os.path.join(CFD, "results", "3_lad_waveform")
OUT = os.path.join(LAD, "mesh_convergence")
FLOW = os.path.join(LAD, "s12_flow_cases")
DESIGNS = ["bare", "R2_big_round"]
GRIDS = ["fine", "medium", "coarse"]           # grid 1, 2, 3


def apparent_order(e21, e32, r21, r32, tol=1e-10, it=500):
    s = math.copysign(1.0, e32 / e21)
    first = abs(math.log(abs(e32 / e21))) / math.log(r21)
    p = first
    for _ in range(it):
        q = math.log((r21 ** p - s) / (r32 ** p - s))
        p_new = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
        if abs(p_new - p) < tol:
            p = p_new
            break
        p = p_new
    return p, s


def gci(phi1, phi2, phi3, r21, r32):
    e21, e32 = phi2 - phi1, phi3 - phi2
    out = {"phi_fine": phi1, "phi_medium": phi2, "phi_coarse": phi3, "r21": r21, "r32": r32}
    if e21 == 0 or e32 == 0:
        out["note"] = "a difference is zero; procedure does not apply"
        return out
    p, s = apparent_order(e21, e32, r21, r32)
    ext21 = (r21 ** p * phi1 - phi2) / (r21 ** p - 1)
    ea21 = abs((phi1 - phi2) / phi1)
    ea32 = abs((phi2 - phi3) / phi2)
    out.update({"p": p, "oscillatory": s < 0, "phi_ext21": ext21, "e_a21_pct": 100 * ea21,
                "e_ext21_pct": 100 * abs((ext21 - phi1) / ext21),
                "GCI_fine21_pct": 100 * 1.25 * ea21 / (r21 ** p - 1),
                "GCI_medium32_pct": 100 * 1.25 * ea32 / (r32 ** p - 1)})
    return out


def check_against_paper():
    """Celik et al. 2008 Table 1, first column (2D, so r from cell counts to the 1/2 power)."""
    r21, r32 = (18000 / 8000) ** 0.5, (8000 / 4500) ** 0.5
    g = gci(6.063, 5.972, 5.863, r21, r32)
    assert abs(g["p"] - 1.53) < 0.01 and abs(g["GCI_fine21_pct"] - 2.2) < 0.05, g
    g = gci(6.0042, 5.9624, 6.0909, 2.0, 2.143)        # third column, oscillatory
    assert abs(g["p"] - 1.51) < 0.02 and abs(g["GCI_fine21_pct"] - 0.5) < 0.06, g


def slow_flow(m):
    return m["wall_stented_area_mm2"] * m["wall_stented_lowWSS_area_pct"] / 100 + \
        m["stent_area_mm2"] * m["stent_lowWSS_area_pct"] / 100


def platelets(design, grid):
    if grid == "medium":
        pat = os.path.join(LAD, "fixed_model_medium", design, "seed*", "summary.json")
    else:
        pat = os.path.join(OUT, "platelets", grid, design, "seed*", "summary.json")
    v = np.array([json.load(open(p))["platelets_adhered_to_stent"] for p in glob.glob(pat)])
    return v


def main():
    check_against_paper()
    rows, vals = [], {}
    for d in DESIGNS:
        cells = {g: json.load(open(os.path.join(FLOW, g, d, "mesh.json")))["cells"] for g in GRIDS}
        met = {g: json.load(open(os.path.join(FLOW, g, d, "metrics.json"))) for g in GRIDS}
        r21 = (cells["fine"] / cells["medium"]) ** (1 / 3)
        r32 = (cells["medium"] / cells["coarse"]) ** (1 / 3)
        pl = {g: platelets(d, g) for g in GRIDS}
        quantities = {
            "wall_TAWSS_Pa": {g: met[g]["wall_stented_TAWSS_mean_Pa"] for g in GRIDS},
            "slow_flow_area_mm2": {g: slow_flow(met[g]) for g in GRIDS},
            "platelets_adhered_mean": {g: float(pl[g].mean()) if len(pl[g]) else float("nan") for g in GRIDS},
        }
        for q, v in quantities.items():
            g = gci(v["fine"], v["medium"], v["coarse"], r21, r32)
            row = {"design": d, "quantity": q, "cells_fine": cells["fine"], "cells_medium": cells["medium"],
                   "cells_coarse": cells["coarse"], **g}
            if q == "platelets_adhered_mean":
                for gr in GRIDS:
                    n = len(pl[gr])
                    row[f"seeds_{gr}"] = n
                    row[f"sem_{gr}"] = float(pl[gr].std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan")
            rows.append(row)
            vals[(d, q)] = row
    fields = list(dict.fromkeys(k for r in rows for k in r))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "gci.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()})
    # bare vs R2: is the difference larger than the discretization uncertainty on each mesh?
    brow = []
    for q in ("wall_TAWSS_Pa", "slow_flow_area_mm2", "platelets_adhered_mean"):
        b, r = vals[("bare", q)], vals[("R2_big_round", q)]
        for grid, key, gkey in (("fine", "phi_fine", "GCI_fine21_pct"), ("medium", "phi_medium", "GCI_medium32_pct")):
            if gkey not in b or gkey not in r:
                continue
            ub, ur = b[gkey] / 100 * abs(b[key]), r[gkey] / 100 * abs(r[key])
            diff = r[key] - b[key]
            band = math.hypot(ub, ur)
            brow.append({"quantity": q, "mesh": grid, "bare": round(b[key], 5), "R2": round(r[key], 5),
                         "R2_vs_bare_pct": round(100 * diff / b[key], 2),
                         "U_bare": round(ub, 5), "U_R2": round(ur, 5), "combined_U": round(band, 5),
                         "difference_exceeds_U": abs(diff) > band})
    with open(os.path.join(OUT, "bare_vs_R2.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(brow[0]))
        w.writeheader()
        w.writerows(brow)
    for r in rows:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    for r in brow:
        print(r)


if __name__ == "__main__":
    main()
