#!/usr/bin/env python3
"""Seed-to-seed spread of the platelet results (5 seeds per design, medium mesh, real LAD waveform).
Seed 1 = results/3_lad_waveform/platelet_comparison_medium_lad/<d>/, seeds 2-5 = results/3_lad_waveform/seeds_medium_lad/<d>/seed<N>/.
Writes results/3_lad_waveform/seeds_medium_lad/seeds_summary.csv and seeds_pairwise.csv."""
import csv, json, os, itertools
import numpy as np
from scipy import stats
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # cfd/
D = ["bare", "F1_rounded", "F2_faired", "H1_hybrid"]
KEYS = {"adhered": "platelets_adhered_to_stent", "aggregated": "platelets_aggregated",
        "density_per_mm2": "mean_deposit_density_per_mm2"}
def runs(d):
    paths = [os.path.join(HERE, "results/3_lad_waveform/platelet_comparison_medium_lad", d, "summary.json")]
    paths += [os.path.join(HERE, "results/3_lad_waveform/seeds_medium_lad", d, f"seed{s}", "summary.json") for s in range(2, 6)]
    return [json.load(open(p)) for p in paths if os.path.exists(p)]
data = {d: {k: np.array([r[v] + (r["platelets_aggregated"] if k == "total" else 0) for r in runs(d)])
            for k, v in KEYS.items()} for d in D}
for d in D:
    data[d]["total"] = data[d]["adhered"] + data[d]["aggregated"]
out = os.path.join(HERE, "results/3_lad_waveform/seeds_medium_lad")
rows = []
for d in D:
    for k, x in data[d].items():
        n = len(x); m = x.mean(); sd = x.std(ddof=1); h = stats.t.ppf(0.975, n - 1) * sd / np.sqrt(n)
        rows.append(dict(design=d, metric=k, n=n, mean=round(m, 1), sd=round(sd, 1), ci95_lo=round(m - h, 1),
                         ci95_hi=round(m + h, 1), cv_pct=round(100 * sd / m, 1), values=" ".join(str(round(v)) for v in x)))
with open(os.path.join(out, "seeds_summary.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
prow = []
for a, b in [(x, "bare") for x in D[1:]] + list(itertools.combinations(D[1:], 2)):
    for k in ["adhered", "density_per_mm2", "total"]:
        xa, xb = data[a][k], data[b][k]
        t = stats.ttest_ind(xa, xb, equal_var=False)
        # 95% CI of the % difference by bootstrap over seeds
        rng = np.random.default_rng(0)
        bs = [100 * (rng.choice(xa, len(xa)).mean() / rng.choice(xb, len(xb)).mean() - 1) for _ in range(20000)]
        prow.append(dict(design=a, vs=b, metric=k, diff_pct=round(100 * (xa.mean() / xb.mean() - 1), 1),
                         ci95_lo_pct=round(np.percentile(bs, 2.5), 1), ci95_hi_pct=round(np.percentile(bs, 97.5), 1),
                         welch_p=round(float(t.pvalue), 4)))
with open(os.path.join(out, "seeds_pairwise.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(prow[0])); w.writeheader(); w.writerows(prow)
for r in rows: print(r)
for r in prow: print(r)
