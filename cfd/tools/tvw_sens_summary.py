#!/usr/bin/env python3
"""TVW120_90 robustness (21 Dec 2026): platelets vs bare under each flow check, beside R2 and O3b_02.

    python3 tools/tvw_sens_summary.py

Checks: baseline (rest flow, Carreau, 10 um embedding; 10 medium seeds per design, fixed_model_medium/),
hyperemia x3, Newtonian blood, 50 um embedding (3 seeds per arm, sensitivity/<variant>/<design>_<suffix>/).
Bare's arm of each check is step 1D's. Ratio = mean(design) / mean(bare) under the same check, with a 95% CI
from the delta method on log(ratio) with Welch degrees of freedom (as tools/seed_ratio_ci.py), and a Welch
t-test p. Also TVW120_90 against R2 and O3b_02 under each check, and slow-flow area from each flow case.
Writes sensitivity/tvw_summary.csv.
"""
import csv, glob, json, math, os
import numpy as np
from scipy import stats

CFD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAD = os.path.join(CFD, "results", "3_lad_waveform")
SENS = os.path.join(LAD, "sensitivity")
CHECKS = [("baseline", None, ""), ("hyperemia", "hyperemia", "_hyp3"), ("newtonian", "newtonian", "_newt"),
          ("embed50", "embed50", "_emb50")]
DESIGNS = ["bare", "R2_big_round", "O3b_02", "R4_TVW120_90"]


def seeds(check, d):
    _, var, suf = next(c for c in CHECKS if c[0] == check)
    folder = os.path.join(LAD, "fixed_model_medium", d) if var is None else os.path.join(SENS, var, d + suf)
    return np.array([json.load(open(p))["platelets_adhered_to_stent"] for p in sorted(glob.glob(os.path.join(folder, "seed*", "summary.json")))])


def flow(check, d):
    suf = next(c for c in CHECKS if c[0] == check)[2]
    for root in ("s12_flow_cases", "round4_flow_cases"):
        p = os.path.join(LAD, root, "medium", d + suf, "metrics.json")
        if os.path.exists(p):
            m = json.load(open(p))
            return m["wall_stented_area_mm2"] * m["wall_stented_lowWSS_area_pct"] / 100 + m["stent_area_mm2"] * m["stent_lowWSS_area_pct"] / 100
    return None


def ratio(a, b):
    va, vb = a.var(ddof=1) / len(a) / a.mean() ** 2, b.var(ddof=1) / len(b) / b.mean() ** 2
    se = math.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    lr = math.log(a.mean() / b.mean()); t = stats.t.ppf(0.975, df)
    p = float(stats.ttest_ind(a, b, equal_var=False).pvalue)
    return 100 * (math.exp(lr) - 1), 100 * (math.exp(lr - t * se) - 1), 100 * (math.exp(lr + t * se) - 1), p


def main():
    rows = []
    for check, _, _ in CHECKS:
        s = {d: seeds(check, d) for d in DESIGNS}
        for d in DESIGNS:
            if len(s[d]) == 0:
                continue
            row = {"check": check, "design": d, "seeds": len(s[d]), "adhered_mean": round(s[d].mean(), 1),
                   "adhered_sd": round(s[d].std(ddof=1), 1) if len(s[d]) > 1 else ""}
            sf, sfb = flow(check, d), flow(check, "bare")
            if sf is not None:
                row["slow_flow_mm2"] = round(sf, 3)
                if sfb:
                    row["slow_flow_vs_bare_pct"] = round(100 * (sf / sfb - 1), 1)
            refs = ["bare"] + (["R2_big_round", "O3b_02"] if d == "R4_TVW120_90" else [])
            for ref in refs:
                if d == ref or len(s[ref]) < 2 or len(s[d]) < 2:
                    continue
                pct, lo, hi, p = ratio(s[d], s[ref])
                k = {"bare": "bare", "R2_big_round": "R2", "O3b_02": "O3b02"}[ref]
                row.update({f"vs_{k}_pct": round(pct, 1), f"vs_{k}_ci_lo": round(lo, 1), f"vs_{k}_ci_hi": round(hi, 1),
                            f"vs_{k}_p": round(p, 4)})
            rows.append(row)
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(SENS, "tvw_summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
