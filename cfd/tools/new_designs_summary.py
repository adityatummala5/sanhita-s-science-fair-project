#!/usr/bin/env python3
"""Three follow-up strut designs (T2_long_taper, R2_big_round, H2_round_bigfillet) vs bare, F1, F2 and H1:
5 platelet seeds each and the flow metrics, medium mesh, real LAD waveform.
Writes results/3_lad_waveform/new_designs_medium_lad/{summary.csv,pairwise.csv}."""
import csv, json, os
import numpy as np
from scipy import stats
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # cfd/
OLD = ["bare", "F1_rounded", "F2_faired", "H1_hybrid"]
NEW = ["T2_long_taper", "R2_big_round", "H2_round_bigfillet"]
R = os.path.join(HERE, "results", "3_lad_waveform")

def seeds(d):
    ps = [os.path.join(R, "platelet_comparison_medium_lad", d, "summary.json")]
    ps += [os.path.join(R, "seeds_medium_lad", d, f"seed{s}", "summary.json") for s in range(2, 6)]
    js = [json.load(open(p)) for p in ps]
    return {"adhered": np.array([j["platelets_adhered_to_stent"] for j in js]),
            "density": np.array([j["mean_deposit_density_per_mm2"] for j in js])}

flow = {r["design"]: r for r in csv.DictReader(open(os.path.join(R, "medium-pulsatile_lad", "metrics.csv")))}
for d in NEW:
    flow[d] = {k: str(v) for k, v in json.load(open(os.path.join(R, "medium-pulsatile_lad", d, "metrics.json"))).items()}
geo = {d: json.load(open(os.path.join(HERE, "geometry_out", f"{d}.json"))) if os.path.exists(os.path.join(HERE, "geometry_out", f"{d}.json"))
       else json.load(open(os.path.join(R, "medium-pulsatile_lad", d, f"{d}.json"))) for d in OLD + NEW}
out = os.path.join(R, "new_designs_medium_lad"); os.makedirs(out, exist_ok=True)
S = {d: seeds(d) for d in OLD + NEW}
rows = []
for d in OLD + NEW:
    f = flow[d]; a = S[d]["adhered"]; n = len(a); h = stats.t.ppf(0.975, n - 1) * a.std(ddof=1) / np.sqrt(n)
    wall = float(f["wall_stented_area_mm2"]); stent = float(f["stent_area_mm2"])
    low_total = wall * float(f["wall_stented_lowWSS_area_pct"]) / 100 + stent * float(f["stent_lowWSS_area_pct"]) / 100
    rows.append(dict(design=d, adhered_mean=round(a.mean()), adhered_sd=round(a.std(ddof=1)), adhered_ci95=f"{a.mean()-h:.0f}-{a.mean()+h:.0f}",
                     density_mean=round(S[d]["density"].mean()), density_sd=round(S[d]["density"].std(ddof=1)),
                     wall_TAWSS_Pa=round(float(f["wall_stented_TAWSS_mean_Pa"]), 3),
                     wall_lowWSS_pct=round(float(f["wall_stented_lowWSS_area_pct"]), 1),
                     exposed_wall_mm2=round(wall, 2), lowWSS_wall_plus_stent_mm2=round(low_total, 2),
                     recirc_mm3=round(float(f["recirc_volume_mm3"]), 5), pressure_drop_Pa=round(float(f["pressure_drop_Pa"]), 2),
                     metal_change_pct=round(geo[d].get("volume_change_pct", 0.0), 1),
                     peak_height_um=round((geo[d]["r_max_mm"] - geo[d]["r_min_mm"]) * 1000, 1)))
with open(os.path.join(out, "summary.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
pr = []
for a in NEW:
    for b in OLD:
        for k in ["adhered", "density"]:
            xa, xb = S[a][k], S[b][k]
            rng = np.random.default_rng(0)
            bs = [100 * (rng.choice(xa, 5).mean() / rng.choice(xb, 5).mean() - 1) for _ in range(20000)]
            pr.append(dict(design=a, vs=b, metric=k, diff_pct=round(100 * (xa.mean() / xb.mean() - 1), 1),
                           ci95_lo_pct=round(np.percentile(bs, 2.5), 1), ci95_hi_pct=round(np.percentile(bs, 97.5), 1),
                           welch_p=round(float(stats.ttest_ind(xa, xb, equal_var=False).pvalue), 4)))
with open(os.path.join(out, "pairwise.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(pr[0])); w.writeheader(); w.writerows(pr)
for r in rows: print(r)
for r in pr: print(r["design"], "vs", r["vs"], r["metric"], r["diff_pct"], (r["ci95_lo_pct"], r["ci95_hi_pct"]), "p", r["welch_p"])
