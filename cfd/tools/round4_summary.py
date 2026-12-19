#!/usr/bin/env python3
"""Round 4 (18 Dec 2026) summary: strength screen, flow and platelets of the new designs next to bare,
R2_big_round and O3b_02 on the same medium mesh and platelet settings.

    python3 tools/round4_summary.py            (from cfd/)

Reads
  opt/results/round4/strength/*.json, crimp/*.json             crown and crimp tests (fixed crown-tip constraint)
  results/3_lad_waveform/fixed_model_medium/<design>/seed*/summary.json
                                                               platelet seeds (fixed model, parcel weight 8)
  results/3_lad_waveform/round4_flow_cases/medium/<R4 design>/metrics.json, s12_flow_cases/medium/<ref>/metrics.json
Writes opt/results/round4/summary_strength.csv, summary_platelets.csv, summary_flow.csv and prints them.

Platelets: mean and SD over seeds; change against bare as a percentage with a 95% confidence interval
from Fieller's theorem for a ratio of two independent means (Welch degrees of freedom); Welch t-test
p-values against bare, R2 and O3b_02.
"""
import csv, glob, json, os
import numpy as np
from scipy import stats

CFD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R4 = os.path.join(CFD, "opt", "results", "round4")
LAD = os.path.join(CFD, "results", "3_lad_waveform")
REFS = ["bare", "R2_big_round", "O3b_02"]


def seeds(d):
    fs = sorted(glob.glob(os.path.join(LAD, "fixed_model_medium", d, "seed*", "summary.json")),
                key=lambda s: int(os.path.basename(os.path.dirname(s))[4:]))
    return [json.load(open(f)) for f in fs]


def ratio_ci(a, b, conf=0.95):
    """Fieller 95% CI of mean(a) / mean(b) for independent samples."""
    ma, mb = np.mean(a), np.mean(b)
    va, vb = np.var(a, ddof=1) / len(a), np.var(b, ddof=1) / len(b)
    r = ma / mb
    dof = (va / ma ** 2 + vb / mb ** 2) ** 2 / ((va / ma ** 2) ** 2 / (len(a) - 1) + (vb / mb ** 2) ** 2 / (len(b) - 1))
    t = stats.t.ppf(0.5 + conf / 2, dof)
    g = t ** 2 * vb / mb ** 2
    half = t / mb * np.sqrt(va + r ** 2 * vb - g * va) if g < 1 else np.nan
    return r, (r - half) / (1 - g), (r + half) / (1 - g)


def write(name, rows):
    if not rows:
        return
    with open(os.path.join(R4, name), "w", newline="") as f:
        keys = list(dict.fromkeys(k for r in rows for k in r))
        w = csv.DictWriter(f, fieldnames=keys, restval=""); w.writeheader(); w.writerows(rows)
    print(f"\n{name}")
    for r in rows:
        print("  " + ", ".join(f"{k}={v}" for k, v in r.items()))


def main():
    # strength screen
    srows = []
    bare_s = json.load(open(os.path.join(R4, "strength", "bare.json")))
    bare_c = json.load(open(os.path.join(R4, "crimp", "bare.json")))
    for f in sorted(glob.glob(os.path.join(R4, "strength", "*.json"))):
        n = os.path.basename(f)[:-5]; s = json.load(open(f))
        cf = os.path.join(R4, "crimp", n + ".json"); c = json.load(open(cf)) if os.path.exists(cf) else {}
        row = {"design": n, "width_um": s["strut_width_um"], "width_arm_um": s.get("strut_width_arm_um", 0.0),
               "thickness_um": s.get("strut_thickness_um", 100.0), "crush_kPa": round(s["radial_strength_kPa"], 1),
               "crush_vs_bare_pct": round(100 * (s["radial_strength_kPa"] / bare_s["radial_strength_kPa"] - 1), 1),
               "crown_metal_vs_bare_pct": round(100 * (s["volume_mm3"] / bare_s["volume_mm3"] - 1), 1),
               "recoil_crown_pct": round(s["recoil_pct"], 2)}
        if c:
            row.update(crimps_to_1p1=c["reaches_target_without_interference"],
                       strain_crimp_p999=round(c["strain_crimp"]["p99_9"], 3), strain_expand_p999=round(c["strain_expand"]["p99_9"], 3),
                       strain_crimp_vs_bare_pct=round(100 * (c["strain_crimp"]["p99_9"] / bare_c["strain_crimp"]["p99_9"] - 1), 1),
                       pressure_to_3p2_kPa=round(c["pressure_to_nominal_kPa"], 1),
                       pressure_vs_bare_pct=round(100 * (c["pressure_to_nominal_kPa"] / bare_c["pressure_to_nominal_kPa"] - 1), 1),
                       recoil_crimp_pct=round(c["recoil_pct"], 2), foreshortening_pct=round(c["foreshortening_pct"], 2))
        row["apex_snap_um"] = s.get("apex_snap_um")
        srows.append(row)
    write("summary_strength.csv", srows)

    # platelets
    designs = REFS + sorted(os.path.basename(p) for p in glob.glob(os.path.join(LAD, "fixed_model_medium", "R4_*")))
    data = {d: np.array([s["platelets_adhered_to_stent"] for s in seeds(d)], float) for d in designs}
    prow = []
    for d in designs:
        a = data[d]
        if len(a) < 2:
            continue
        sm = seeds(d)
        row = {"design": d, "seeds": len(a), "parcel_weight": sm[0]["parcel_weight_platelets"],
               "adhered_mean": round(a.mean()), "adhered_sd": round(a.std(ddof=1)),
               "luminal_face_mean": round(np.mean([s["platelets_adhered_luminal_face"] for s in sm])),
               "strut_sides_mean": round(np.mean([s["platelets_adhered_strut_sides"] for s in sm])),
               "wetted_area_mm2": round(sm[0]["stent_wetted_area_mm2"], 3),
               "deposits_per_mm2": round(np.mean([s["mean_deposit_density_per_mm2"] for s in sm]))}
        for ref in REFS:
            if ref == d:
                continue
            r, lo, hi = ratio_ci(a, data[ref])
            row[f"vs_{ref}_pct"] = round(100 * (r - 1), 1)
            row[f"vs_{ref}_ci95"] = f"{100 * (lo - 1):.1f} to {100 * (hi - 1):.1f}"
            row[f"p_vs_{ref}"] = float(f"{stats.ttest_ind(a, data[ref], equal_var=False).pvalue:.2g}")
        prow.append(row)
    write("summary_platelets.csv", prow)

    # flow
    frow = []
    for d in designs:
        for base in ("round4_flow_cases", "s12_flow_cases"):
            p = os.path.join(LAD, base, "medium", d, "metrics.json")
            if os.path.exists(p):
                m = json.load(open(p)); break
        else:
            continue
        wall, stent = m["wall_stented_area_mm2"], m["stent_area_mm2"]
        frow.append({"design": d, "slow_flow_area_mm2": round(wall * m["wall_stented_lowWSS_area_pct"] / 100 + stent * m["stent_lowWSS_area_pct"] / 100, 3),
                     "wall_TAWSS_Pa": round(m["wall_stented_TAWSS_mean_Pa"], 3), "recirc_mm3": m["recirc_volume_mm3"],
                     "pressure_drop_Pa": round(m["pressure_drop_Pa"], 2), "stent_area_mm2": round(stent, 3)})
    if frow:
        b = [r for r in frow if r["design"] == "bare"][0]["slow_flow_area_mm2"]
        for r in frow:
            r["slow_flow_vs_bare_pct"] = round(100 * (r["slow_flow_area_mm2"] / b - 1), 1)
    write("summary_flow.csv", frow)


if __name__ == "__main__":
    main()
