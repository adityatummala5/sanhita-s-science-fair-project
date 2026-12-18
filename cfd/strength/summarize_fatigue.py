#!/usr/bin/env python3
"""Goodman diagrams and safety-factor table from finished fatigue.py runs.

Run from cfd/:
  python3 strength/summarize_fatigue.py --runs /workspace/fatigue --se 207 --su 1449 \
      --out results/4_structural/fatigue
(The reported results use --su 1449, the true tensile strength from Marrey et al. 2006; --su 1103, the
engineering value, is the sensitivity case in results/4_structural/fatigue/README.md.)
Reads <runs>/<design>_h<h>_nz<nz>/<mode>/fatigue.json and nodes.npz; writes summary.csv,
safety_factors.json, goodman_<mode>.png and a copy of each run's fatigue.json (without the
per-increment history) and a reduced nodes file (the 2% of metal volume nearest failure).
"""
import argparse, csv, glob, json, os, shutil
import numpy as np

ORDER = ["bare", "F1_rounded", "R2_big_round", "O3b_02", "O3b_01"]
LABEL = {"bare": "bare", "F1_rounded": "F1 rounded", "R2_big_round": "R2 big round", "O3b_02": "O3b_02 (R2 115 um wide)", "O3b_01": "O3b_01 (119 um, taper)"}


def wpct(v, w, q):
    o = np.argsort(v); cw = np.cumsum(w[o]) / w.sum()
    return float(v[o][min(np.searchsorted(cw, q), len(v) - 1)])


def goodman(sa, sm, se, su):
    return 1.0 / np.maximum(sa / se + np.maximum(sm, 0.0) / su, 1e-12)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--se", type=float, required=True, help="fatigue limit (stress amplitude), MPa")
    ap.add_argument("--su", type=float, required=True, help="ultimate tensile strength, MPa")
    ap.add_argument("--se-label", default=""); ap.add_argument("--su-label", default="")
    a = ap.parse_args()
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    os.makedirs(a.out, exist_ok=True)
    runs = sorted(glob.glob(os.path.join(a.runs, "*", "*", "fatigue.json")))
    rows, by_mode = [], {}
    for f in runs:
        r = json.load(open(f)); wd = os.path.dirname(f)
        z = np.load(os.path.join(wd, "nodes.npz"))
        w = z["w"].astype(float)
        sa, sm = z["sa_t"].astype(float), z["sm_t"].astype(float)              # tensor method (primary)
        sa1, sm1 = z["sa_p1"].astype(float), z["sm_p1"].astype(float)          # scalar max-principal method
        sav, smv = z["sa_vm"].astype(float), z["sm_vm"].astype(float)          # von Mises method
        sf = goodman(sa, sm, a.se, a.su); sf1 = goodman(sa1, sm1, a.se, a.su); sfv = goodman(sav, smv, a.se, a.su)
        sf_alt = a.se / np.maximum(sa, 1e-9)                                     # cycling alone, mean ignored
        worst = sf <= wpct(sf, w, 0.001)
        mean_dom = float(100 * w[worst & (np.maximum(sm, 0) / a.su > sa / a.se)].sum() / max(w[worst].sum(), 1e-30))
        frac_below1 = float(100 * w[sf < 1].sum() / w.sum())
        mesh = f"h{r['h_mm']:g}_nz{r['nz']}"
        row = {"design": r["design"], "mode": r["mode"], "mesh": mesh, "nodes": r["nodes"],
               "D_deployed_diastole_mm": round(r["D_deployed_diastole_mm"], 4),
               "pulsatile_diameter_change_pct": round(r["pulsatile_diameter_change_pct"], 3),
               "SF_alt_only_min": round(float(sf_alt.min()), 3), "SF_alt_only_p0_1": round(wpct(sf_alt, w, 0.001), 3),
               "worst_0_1pct_mean_dominated_pct": round(mean_dom, 1),
               "sigma_a_max_MPa": round(float(sa.max()), 1), "sigma_a_p99_9_MPa": round(wpct(sa, w, 0.999), 1),
               "sigma_m_max_MPa": round(float(sm.max()), 1), "sigma_m_p99_9_MPa": round(wpct(sm, w, 0.999), 1),
               "SF_min": round(float(sf.min()), 3), "SF_p0_1": round(wpct(sf, w, 0.001), 3), "SF_p1": round(wpct(sf, w, 0.01), 3),
               "SF_min_principal": round(float(sf1.min()), 3), "SF_p0_1_principal": round(wpct(sf1, w, 0.001), 3),
               "SF_min_vonmises": round(float(sfv.min()), 3), "SF_p0_1_vonmises": round(wpct(sfv, w, 0.001), 3),
               "volume_pct_SF_below_1": round(frac_below1, 4),
               "strain_a_max": float(f"{r['strain_a_eq']['max']:.3g}"), "peeq_max": round(r["peeq_after_deploy_max"], 3)}
        rows.append(row)
        by_mode.setdefault(r["mode"], []).append((r, sa, sm, w, sf))
        # small copies for the results folder
        tag = f"{r['design']}_{r['mode']}_{mesh}"
        json.dump({k: v for k, v in r.items() if k != "history"}, open(os.path.join(a.out, tag + ".json"), "w"), indent=1)
        keep = sf <= wpct(sf, w, 0.02)
        np.savez_compressed(os.path.join(a.out, tag + "_worst2pct_nodes.npz"),
                            **{k: z[k][keep] for k in z.files})
    rows.sort(key=lambda x: (x["mode"], x["mesh"], ORDER.index(x["design"]) if x["design"] in ORDER else 99))
    with open(os.path.join(a.out, "summary.csv"), "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
    json.dump({"se_MPa": a.se, "su_MPa": a.su, "se_source": a.se_label, "su_source": a.su_label, "rows": rows},
              open(os.path.join(a.out, "safety_factors.json"), "w"), indent=1)
    # Goodman diagrams: one panel per design, nodes coloured by nothing fancy, line = Goodman limit
    for mode, items in by_mode.items():
        items = [it for it in items if it[0]["h_mm"] == 0.015] or items
        items.sort(key=lambda it: ORDER.index(it[0]["design"]) if it[0]["design"] in ORDER else 99)
        fig, axs = plt.subplots(1, len(items), figsize=(4.2 * len(items), 4), sharey=True, squeeze=False)
        for ax, (r, sa, sm, w, sf) in zip(axs[0], items):
            ax.scatter(sm, sa, s=2, color="#4C72B0", alpha=0.35, linewidths=0, label="nodes")
            m = np.linspace(0, a.su, 50)
            ax.plot(m, a.se * (1 - m / a.su), color="#C44E52", lw=1.6, label="Goodman limit (SF = 1)")
            ax.plot(m, a.se * (1 - m / a.su) / 2, color="#C44E52", lw=1, ls="--", label="SF = 2")
            ax.axvline(0, color="0.6", lw=0.6)
            xl = (-1500, 2.0 * a.su); yl = (0, max(2.5 * a.se, 1.6 * wpct(sa, w, 0.999)))
            off = int(((sm < xl[0]) | (sm > xl[1]) | (sa > yl[1])).sum())
            ax.set_xlim(*xl); ax.set_ylim(*yl)
            if off:
                ax.text(0.02, 0.97, f"{off} of {len(sa)} nodes off the chart", transform=ax.transAxes, ha="left", va="top", fontsize=7, color="0.4")
            ax.set_title(f"{LABEL.get(r['design'], r['design'])}\nmin SF {sf.min():.2f}, 0.1% volume SF {wpct(sf, w, 0.001):.2f}", fontsize=10)
            ax.set_xlabel("mean stress: max principal of mean tensor (MPa)")
        axs[0][0].set_ylabel("stress amplitude (MPa)\nlargest principal of alternating tensor")
        axs[0][0].legend(loc="upper right", fontsize=7, frameon=False)
        ttl = {"vessel": "stent in a compliant artery", "disp": "ring forced through the native artery's diameter change"}[mode]
        fig.suptitle(f"Goodman diagram, crown unit: {ttl}\n{items[0][0]['p_dia_mmHg']:.0f}/{items[0][0]['p_sys_mmHg']:.0f} mmHg, fatigue limit {a.se:g} MPa, tensile strength {a.su:g} MPa", fontsize=10)
        fig.tight_layout(); fig.savefig(os.path.join(a.out, f"goodman_{mode}.png"), dpi=130); plt.close(fig)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
