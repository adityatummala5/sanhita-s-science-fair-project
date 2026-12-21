#!/usr/bin/env python3
"""One summary table for the sensitivity runs (step 1D, Run B on O3b_02, and the 21 Dec TVW120_90 checks): do R2, H2 and O3b_02 still beat bare under each change?

    python3 tools/sensitivity_summary.py

Platelet runs: results/3_lad_waveform/sensitivity/<variant>/<design>/seed<N>/summary.json, where <design> is
the base design (kinetic variants on the 1A flow cases) or a flow variant from config/experiment.json
(<base>_hyp3, _newt, _emb25, _emb50). The baseline row of each design is the step-1A result
(fixed_model_medium/<base>/, every seed). Flow metrics come from s12_flow_cases/medium/<case>/metrics.json.
Writes sensitivity/summary.csv: per variant and design, seeds, adhered platelets mean and SD, deposits per mm2,
percent change and Welch t-test against bare under the same variant, and the flow metrics of the case.
"""
import csv, glob, json, os, re
import numpy as np
from scipy import stats

CFD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAD = os.path.join(CFD, "results", "3_lad_waveform")
SENS = os.path.join(LAD, "sensitivity")
FLOW = os.path.join(LAD, "s12_flow_cases", "medium")
FLOW_R4 = os.path.join(LAD, "round4_flow_cases", "medium")   # round 4 designs and their variants (21 Dec)
ORDER = ["baseline", "hyperemia", "newtonian", "embed25", "embed50", "kinetics_x0.5", "kinetics_x2",
         "krs_old", "actradius_5", "actradius_20", "ito_drift"]
WHAT = {"baseline": "step 1A: rest flow, Carreau, 10 um embedding, Sorensen kinetics (k_rs 3.7e-5 m/s)",
        "hyperemia": "inlet flow x3 (hyperemia), same waveform shape",
        "newtonian": "Newtonian blood, 3.45 mPa s",
        "embed25": "struts 25 um into the wall (75 um protrusion)",
        "embed50": "struts 50 um into the wall (50 um protrusion)",
        "kinetics_x0.5": "k_rs, k_as, k_aa x0.5",
        "kinetics_x2": "k_rs, k_as, k_aa x2",
        "krs_old": "k_rs 3.7e-6 m/s (the value used before 14 Dec 2026)",
        "actradius_5": "activation radius 5 um",
        "actradius_20": "activation radius 20 um",
        "ito_drift": "Ito drift term grad(D) added to the shear-enhanced random walk"}
BASES = ["bare", "R2_big_round", "H2_round_bigfillet", "O3b_02", "R4_TVW120_90"]


def base_of(name):
    return re.sub(r"_(hyp3|newt|emb25|emb50)$", "", name)


def seeds(folder):
    return [json.load(open(p)) for p in glob.glob(os.path.join(folder, "seed*", "summary.json"))]


def slow_flow(m):
    return m["wall_stented_area_mm2"] * m["wall_stented_lowWSS_area_pct"] / 100 + \
        m["stent_area_mm2"] * m["stent_lowWSS_area_pct"] / 100


def main():
    groups = {}            # variant -> base -> (case name, runs)
    for b in BASES:
        r = seeds(os.path.join(LAD, "fixed_model_medium", b))
        if r:
            groups.setdefault("baseline", {})[b] = (b, r)
    for vdir in sorted(glob.glob(os.path.join(SENS, "*"))):
        if not os.path.isdir(vdir):
            continue
        for ddir in sorted(glob.glob(os.path.join(vdir, "*"))):
            r = seeds(ddir)
            if r:
                groups.setdefault(os.path.basename(vdir), {})[base_of(os.path.basename(ddir))] = (os.path.basename(ddir), r)
    rows = []
    for v in sorted(groups, key=lambda k: ORDER.index(k) if k in ORDER else 99):
        g = groups[v]
        arr = {b: (np.array([s["platelets_adhered_to_stent"] for s in r]),
                   np.array([s["mean_deposit_density_per_mm2"] for s in r])) for b, (_, r) in g.items()}
        for b in [x for x in BASES if x in g]:
            case, r = g[b]
            adh, dens = arr[b]
            row = {"variant": v, "what": WHAT.get(v, ""), "design": b, "case": case, "seeds": len(adh),
                   "parcel_weight": round(r[0]["parcel_weight_platelets"], 3),
                   "adhered_mean": round(adh.mean(), 1), "adhered_sd": round(adh.std(ddof=1), 1) if len(adh) > 1 else "",
                   "deposits_per_mm2_mean": round(dens.mean(), 1)}
            if b != "bare" and "bare" in arr:
                ba = arr["bare"][0]
                row["adhered_vs_bare_pct"] = round(100 * (adh.mean() / ba.mean() - 1), 1)
                row["adhered_vs_bare_welch_p"] = round(float(stats.ttest_ind(adh, ba, equal_var=False).pvalue), 5) \
                    if len(adh) > 1 and len(ba) > 1 else ""
                bd = arr["bare"][1]
                row["deposits_per_mm2_vs_bare_pct"] = round(100 * (dens.mean() / bd.mean() - 1), 1)
            mp = os.path.join(FLOW, case, "metrics.json")
            if not os.path.exists(mp):
                mp = os.path.join(FLOW_R4, case, "metrics.json")
            if os.path.exists(mp):
                m = json.load(open(mp))
                row.update({"wall_TAWSS_Pa": round(m["wall_stented_TAWSS_mean_Pa"], 4),
                            "slow_flow_area_mm2": round(slow_flow(m), 4),
                            "recirc_volume_mm3": round(m["recirc_volume_mm3"], 6),
                            "pressure_drop_Pa": round(m["pressure_drop_Pa"], 3)})
            rows.append(row)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(SENS, "summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
