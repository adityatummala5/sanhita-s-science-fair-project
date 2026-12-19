#!/usr/bin/env python3
"""Grid Convergence Index (GCI) on the coarse, medium and fine meshes (step 1C; Run A, 16 Dec 2026).

    python3 tools/gci.py [--fine fine5] [--designs bare,R2_big_round,O3b_02]

Run A uses the "fine5" preset (5.0 um at the stent) as grid 1, for bare, R2 and O3b_02. Quantities: wall
TAWSS, slow-flow area (wall + strut), pressure drop, mean adhered platelets and, for each design but bare,
the platelet ratio against bare (mean / bare mean on the same mesh).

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

Inputs: results/3_lad_waveform/s12_flow_cases/<coarse|medium|fine5>/<design>/{metrics,mesh}.json for flow and
cell counts; platelets from mesh_convergence/platelets/<coarse|fine5>/<design>/seed*/summary.json and
fixed_model_medium/<design>/seed*/summary.json (medium). O3b_02 was solved on the medium mesh by the round 3
optimizer, so its medium flow numbers come from opt/results/round3/full/O3b_02_flow.json and its medium cell
count from the one-cycle medium mesh Run A built (s12_flow_cases/medium_c1map/O3b_02/mesh.json, same preset).
Seed noise: each platelet row also gives the standard error (SEM) on every mesh; when a mesh-to-mesh change
is under twice the combined SEM, the row is flagged noise_limited (the apparent order is then unreliable).
Writes mesh_convergence/gci.csv and mesh_convergence/design_vs_bare.csv.
"""
import csv, glob, json, math, os
import numpy as np

CFD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAD = os.path.join(CFD, "results", "3_lad_waveform")
OUT = os.path.join(LAD, "mesh_convergence")
FLOW = os.path.join(LAD, "s12_flow_cases")
DESIGNS = ["bare", "R2_big_round", "O3b_02"]
GRIDS = ["fine5", "medium", "coarse"]          # grid 1, 2, 3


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
    return np.array([json.load(open(p))["platelets_adhered_to_stent"] for p in sorted(glob.glob(pat))])


O3B_MEDIUM = "round3"


def flow(design, grid):
    """(cells, wall TAWSS, slow-flow area, pressure drop) of one case."""
    mj = os.path.join(FLOW, grid, design, "mesh.json")
    if not os.path.exists(mj):
        mj = os.path.join(FLOW, f"{grid}_c1map", design, "mesh.json")
    cells = json.load(open(mj))["cells"]
    mt = os.path.join(FLOW, grid, design, "metrics.json")
    if design == "O3b_02" and grid == "medium" and O3B_MEDIUM == "round3":
        mt = ""          # Run A used the round 3 optimizer solve; Run B's re-solve (0.7% lower slow-flow area) is --o3b-medium runb
        cells = json.load(open(os.path.join(FLOW, "medium_c1map", design, "mesh.json")))["cells"]
    if mt and os.path.exists(mt):
        m = json.load(open(mt))
        return cells, m["wall_stented_TAWSS_mean_Pa"], slow_flow(m), m["pressure_drop_Pa"]
    r = json.load(open(os.path.join(CFD, "opt", "results", "round3", "full", f"{design}_flow.json")))
    return cells, r["wall_TAWSS_Pa"], r["lowshear_wall_plus_strut_mm2"], r["pressure_drop_Pa"]


def sem(v):
    return float(v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else float("nan")


def main():
    global GRIDS
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--fine", default="fine5")
    ap.add_argument("--designs", default=",".join(DESIGNS))
    ap.add_argument("--o3b-medium", choices=("round3", "runb"), default="round3",
                    help="which medium O3b_02 flow solve to use: the round 3 optimizer run (Run A's choice) or Run B's re-solve")
    a = ap.parse_args()
    GRIDS = [a.fine, "medium", "coarse"]
    global O3B_MEDIUM
    O3B_MEDIUM = a.o3b_medium
    designs = a.designs.split(",")
    fine = GRIDS[0]
    check_against_paper()
    rows, vals = [], {}
    pl = {(d, g): platelets(d, g) for d in designs for g in GRIDS}
    for d in designs:
        fl = {g: flow(d, g) for g in GRIDS}
        cells = {g: fl[g][0] for g in GRIDS}
        r21 = (cells[fine] / cells["medium"]) ** (1 / 3)
        r32 = (cells["medium"] / cells["coarse"]) ** (1 / 3)
        quantities = {
            "wall_TAWSS_Pa": {g: fl[g][1] for g in GRIDS},
            "slow_flow_area_mm2": {g: fl[g][2] for g in GRIDS},
            "pressure_drop_Pa": {g: fl[g][3] for g in GRIDS},
            "platelets_adhered_mean": {g: float(pl[(d, g)].mean()) for g in GRIDS},
        }
        noise = {"platelets_adhered_mean": {g: sem(pl[(d, g)]) for g in GRIDS}}
        if d != "bare":
            quantities["platelet_ratio_vs_bare"] = {g: float(pl[(d, g)].mean() / pl[("bare", g)].mean()) for g in GRIDS}
            noise["platelet_ratio_vs_bare"] = {g: quantities["platelet_ratio_vs_bare"][g] * math.hypot(
                sem(pl[(d, g)]) / pl[(d, g)].mean(), sem(pl[("bare", g)]) / pl[("bare", g)].mean()) for g in GRIDS}
        for q, v in quantities.items():
            g = gci(v[fine], v["medium"], v["coarse"], r21, r32)
            row = {"design": d, "quantity": q, "cells_fine": cells[fine], "cells_medium": cells["medium"],
                   "cells_coarse": cells["coarse"], **g}
            if q in noise:
                n_ = noise[q]
                for gr in GRIDS:
                    row[f"seeds_{gr}"] = len(pl[(d, gr)])
                    row[f"sem_{gr}"] = n_[gr]
                row["noise_limited"] = bool(abs(v["medium"] - v[fine]) < 2 * math.hypot(n_[fine], n_["medium"]) or
                                            abs(v["coarse"] - v["medium"]) < 2 * math.hypot(n_["medium"], n_["coarse"]))
            rows.append(row)
            vals[(d, q)] = row
    fields = list(dict.fromkeys(k for r in rows for k in r))
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "gci.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()})
    # each design vs bare: is the difference larger than the discretization uncertainty on each mesh?
    brow = []
    for d in designs:
        if d == "bare":
            continue
        for q in ("wall_TAWSS_Pa", "slow_flow_area_mm2", "pressure_drop_Pa", "platelets_adhered_mean"):
            b, r = vals[("bare", q)], vals[(d, q)]
            for grid, key, gkey in (("fine", "phi_fine", "GCI_fine21_pct"), ("medium", "phi_medium", "GCI_medium32_pct")):
                if gkey not in b or gkey not in r:
                    continue
                ub, ur = b[gkey] / 100 * abs(b[key]), r[gkey] / 100 * abs(r[key])
                diff = r[key] - b[key]
                band = math.hypot(ub, ur)
                brow.append({"design": d, "quantity": q, "mesh": fine if grid == "fine" else grid,
                             "bare": round(b[key], 5), "design_value": round(r[key], 5),
                             "vs_bare_pct": round(100 * diff / b[key], 2),
                             "U_bare": round(ub, 5), "U_design": round(ur, 5), "combined_U": round(band, 5),
                             "difference_exceeds_U": abs(diff) > band})
            if q == "platelets_adhered_mean":
                rr = vals[(d, "platelet_ratio_vs_bare")]
                for grid, key, gkey in (("fine", "phi_fine", "GCI_fine21_pct"), ("medium", "phi_medium", "GCI_medium32_pct")):
                    if gkey in rr:
                        u = rr[gkey] / 100 * rr[key]
                        brow.append({"design": d, "quantity": "platelet_ratio_vs_bare", "mesh": fine if grid == "fine" else grid,
                                     "bare": 1.0, "design_value": round(rr[key], 5), "vs_bare_pct": round(100 * (rr[key] - 1), 2),
                                     "U_bare": 0.0, "U_design": round(u, 5), "combined_U": round(u, 5),
                                     "difference_exceeds_U": abs(rr[key] - 1) > u})
    with open(os.path.join(OUT, "design_vs_bare.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(brow[0]))
        w.writeheader()
        w.writerows(brow)
    for r in rows:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    for r in brow:
        print(r)


if __name__ == "__main__":
    main()
