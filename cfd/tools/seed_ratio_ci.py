#!/usr/bin/env python3
"""Platelet ratio against bare on each mesh with 95% confidence intervals, and a test of whether the ratio
changes with mesh (extra-seeds run, 18 Dec 2026).

    python3 tools/seed_ratio_ci.py [--boot 20000]

Seeds: coarse and fine5 from results/3_lad_waveform/mesh_convergence/platelets/<mesh>/<design>/seed*/,
medium from results/3_lad_waveform/fixed_model_medium/<design>/seed*/ (all: fixed model, parcel weight 8).
Ratio = mean(design) / mean(bare) on the same mesh (different seeds are independent runs, so the two means
are independent). CI: Fieller-type interval from the delta method on log(ratio) with Welch degrees of freedom,
checked against a percentile bootstrap. Trend: weighted least-squares slope of log(ratio) against
the cell size at the stent h (10, 7.5 and 5 um), and the fine5 minus
coarse difference with its CI. Writes mesh_convergence/seed_ratio_ci.csv.
"""
import argparse, csv, glob, json, math, os
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)); CFD = os.path.dirname(HERE)
LAD = os.path.join(CFD, "results", "3_lad_waveform"); MC = os.path.join(LAD, "mesh_convergence")
STENT_CELL_UM = {"coarse": 10.0, "medium": 7.5, "fine5": 5.0}   # cell size at the stent (pipeline/case.py presets)
MESHES = ["coarse", "medium", "fine5"]; DESIGNS = ["R2_big_round", "O3b_02", "R4_TVW120_90", "R4_DVW118_90"]


def seeds(mesh, d):
    pat = (os.path.join(LAD, "fixed_model_medium", d, "seed*", "summary.json") if mesh == "medium"
           else os.path.join(MC, "platelets", mesh, d, "seed*", "summary.json"))
    return np.array([json.load(open(p))["platelets_adhered_to_stent"] for p in sorted(glob.glob(pat))])


def log_ratio(a, b):
    """log(mean a / mean b), its standard error and Welch-Satterthwaite degrees of freedom."""
    va, vb = a.var(ddof=1) / len(a) / a.mean() ** 2, b.var(ddof=1) / len(b) / b.mean() ** 2
    se = math.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    return math.log(a.mean() / b.mean()), se, df


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--boot", type=int, default=20000); a = ap.parse_args()
    rng = np.random.default_rng(1)
    rows, est = [], {}
    for d in DESIGNS:
        for m in MESHES:
            x, b = seeds(m, d), seeds(m, "bare")
            lr, se, df = log_ratio(x, b)
            t = stats.t.ppf(0.975, df)
            bs = [rng.choice(x, len(x)).mean() / rng.choice(b, len(b)).mean() for _ in range(a.boot)]
            p = stats.ttest_ind(x, b, equal_var=False).pvalue
            est[(d, m)] = (lr, se, df)
            rows.append({"design": d, "mesh": m, "n_design": len(x), "n_bare": len(b),
                         "mean_design": round(x.mean(), 1), "mean_bare": round(b.mean(), 1),
                         "vs_bare_pct": round(100 * (math.exp(lr) - 1), 2),
                         "ci95_lo_pct": round(100 * (math.exp(lr - t * se) - 1), 2),
                         "ci95_hi_pct": round(100 * (math.exp(lr + t * se) - 1), 2),
                         "boot_lo_pct": round(100 * (np.percentile(bs, 2.5) - 1), 2),
                         "boot_hi_pct": round(100 * (np.percentile(bs, 97.5) - 1), 2),
                         "welch_p": float(f"{p:.2g}")})
    out = os.path.join(MC, "seed_ratio_ci.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"wrote {os.path.relpath(out, CFD)}")
    print("| Design | Mesh | Seeds (design / bare) | vs bare | 95% CI | Bootstrap 95% CI | Welch p |\n|---|---|---|---|---|---|---|")
    for r in rows:
        print(f"| {r['design']} | {r['mesh']} | {r['n_design']} / {r['n_bare']} | {r['vs_bare_pct']:+.1f}% | "
              f"{r['ci95_lo_pct']:+.1f} to {r['ci95_hi_pct']:+.1f}% | {r['boot_lo_pct']:+.1f} to {r['boot_hi_pct']:+.1f}% | {r['welch_p']:.2g} |")
    print()
    for d in DESIGNS:
        # fine5 minus coarse on the log-ratio scale
        (l1, s1, d1), (l3, s3, d3) = est[(d, "fine5")], est[(d, "coarse")]
        diff, sed = l1 - l3, math.hypot(s1, s3)
        dfd = sed ** 4 / (s1 ** 4 / d1 + s3 ** 4 / d3); t = stats.t.ppf(0.975, dfd)
        pdiff = 2 * stats.t.sf(abs(diff / sed), dfd)
        # weighted slope of log ratio on h (um)
        h = np.array([STENT_CELL_UM[m] for m in MESHES])
        y = np.array([est[(d, m)][0] for m in MESHES]); wts = np.array([1 / est[(d, m)][1] ** 2 for m in MESHES])
        X = np.vstack([np.ones(3), h]).T; W = np.diag(wts)
        cov = np.linalg.inv(X.T @ W @ X); beta = cov @ X.T @ W @ y
        z = beta[1] / math.sqrt(cov[1, 1]); pz = 2 * stats.norm.sf(abs(z))
        print(f"{d}: fine5 minus coarse = {100 * (math.exp(diff) - 1):+.1f}% of the ratio "
              f"(95% CI {100 * (math.exp(diff - t * sed) - 1):+.1f} to {100 * (math.exp(diff + t * sed) - 1):+.1f}%, p = {pdiff:.2g}); "
              f"weighted slope of log ratio on h = {beta[1]:+.4f} per um (p = {pz:.2g}); "
              f"extrapolated to h = 0: {100 * (math.exp(beta[0]) - 1):+.1f}% vs bare")
    # O3b_02 minus R2 on each mesh
    for m in MESHES:
        (la, sa, _), (lb, sb, _) = est[("O3b_02", m)], est[("R2_big_round", m)]
        x, r2 = seeds(m, "O3b_02"), seeds(m, "R2_big_round")
        print(f"O3b_02 vs R2, {m}: {100 * (x.mean() / r2.mean() - 1):+.1f}% (Welch p = {stats.ttest_ind(x, r2, equal_var=False).pvalue:.2g})")


if __name__ == "__main__":
    main()
