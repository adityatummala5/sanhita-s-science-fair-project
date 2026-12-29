#!/usr/bin/env python3
"""Round 5 platelet tables: ratio of mean adhered platelets with 95% Fieller interval and Welch p.
Medium mesh (optimizer shapes) and fine5 (denticle-shaped struts), parcel weight 8. Run from cfd/.
Writes opt/results/round5/summary_platelets.csv."""
import csv, glob, json, os
import numpy as np
from scipy import stats
L = "results/3_lad_waveform/"
SETS = {"medium": (L + "fixed_model_medium/{}", ["R5_201", "R5_202", "R5_203", "R5_115"], ["bare", "R2_big_round", "R4_TVW120_90"]),
        "fine5": (L + "mesh_convergence/platelets/fine5/{}", ["R5D_groove", "R5D_scale", "R5D_both", "R5_201", "R5_202", "R5_203", "R5_301"], ["bare", "R2_big_round", "R4_TVW120_90"])}


def seeds(p):
    s = [json.load(open(f)) for f in sorted(glob.glob(p + "/seed*/summary.json"))]
    assert all(abs(x["parcel_weight_platelets"] - 8) < 1e-9 for x in s), p
    return s


def ratio(a, b):
    a, b = np.array(a), np.array(b); va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    A, B = a.mean(), b.mean(); r = A / B
    df = (va + r * r * vb) ** 2 / (va ** 2 / (len(a) - 1) + (r * r * vb) ** 2 / (len(b) - 1)); t = stats.t.ppf(.975, df)
    g = t * t * vb / B ** 2; h = t / B * np.sqrt(va * (1 - g) + r * r * vb)
    return 100 * (r - 1), 100 * ((r - h) / (1 - g) - 1), 100 * ((r + h) / (1 - g) - 1), stats.ttest_ind(a, b, equal_var=False).pvalue


rows = []
for mesh, (pat, new, refs) in SETS.items():
    Q = {n: seeds(pat.format(n)) for n in refs + new}
    Y = {n: [s["platelets_adhered_to_stent"] for s in q] for n, q in Q.items()}
    for n in refs + new:
        if len(Y[n]) < 2:
            continue
        row = dict(mesh=mesh, design=n, seeds=len(Y[n]), mean=round(np.mean(Y[n])), sd=round(np.std(Y[n], ddof=1)),
                   luminal=round(np.mean([s["platelets_adhered_luminal_face"] for s in Q[n]])), sides=round(np.mean([s["platelets_adhered_strut_sides"] for s in Q[n]])),
                   wetted_mm2=round(Q[n][0]["stent_wetted_area_mm2"], 3))
        for r in refs:
            row["vs_" + r] = "" if r == n else "{:+.1f}% ({:+.1f} to {:+.1f}), p={:.2g}".format(*ratio(Y[n], Y[r]))
        rows.append(row); print(*[f"{k}={v}" for k, v in row.items()], sep="  ")
with open("opt/results/round5/summary_platelets.csv", "w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
