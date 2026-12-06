#!/usr/bin/env python3
"""Combine the crown runs (result.json + strain.json per run folder) into
results/4_structural/strength/summary.csv, mesh_check.csv and the figures.

Run from cfd/:  python3 strength/summarize.py [runs folder]
"""
import csv, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CFD = os.path.dirname(HERE)
RUNS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "runs")
sys.path.insert(0, os.path.join(CFD, "pipeline")); import paths
OUT = os.path.join(paths.STRUCTURAL, "strength"); os.makedirs(OUT, exist_ok=True)
DES = ["bare", "F1_rounded", "F2_faired", "H1_hybrid", "R2_big_round", "H2_round_bigfillet", "T2_long_taper"]
SHORT = {"bare": "Bare", "F1_rounded": "F1", "F2_faired": "F2", "H1_hybrid": "H1", "R2_big_round": "R2", "H2_round_bigfillet": "H2", "T2_long_taper": "T2"}
MAIN = "h0.015_nz3"


def load(d, tag=MAIN):
    wd = os.path.join(RUNS, f"{d}_{tag}")
    r = json.load(open(os.path.join(wd, "result.json"))); s = json.load(open(os.path.join(wd, "strain.json")))
    return r, s, wd


rows = []
base = load("bare")[0]
for d in DES:
    r, s, wd = load(d)
    rows.append({
        "design": d,
        "metal_volume_mm3": round(r["volume_mm3"], 5),
        "metal_vs_bare_pct": round(100 * (r["volume_mm3"] / base["volume_mm3"] - 1), 1),
        "radial_stiffness_kPa_per_pct": round(r["elastic_radial_stiffness_kPa_per_pct"], 2),
        "stiffness_vs_bare_pct": round(100 * (r["elastic_radial_stiffness_kPa_per_pct"] / base["elastic_radial_stiffness_kPa_per_pct"] - 1), 1),
        "elastic_peak_stress_per_N_MPa": round(r["elastic_peak_vm_per_N"], 0),
        "stress_concentration_vs_bare": round(r["elastic_peak_vm_per_N"] / base["elastic_peak_vm_per_N"], 2),
        "crimp_force_N": round(r["crimp_force_N"], 4),
        "expand_force_N": round(r["expand_force_N"], 4),
        "recoil_pct": round(r["recoil_pct"], 2),
        "crush_force_10pct_N": round(r["crush_force_10pct_N"], 4),
        "radial_strength_kPa": round(r["radial_strength_kPa"], 1),
        "radial_strength_vs_bare_pct": round(100 * (r["radial_strength_kPa"] / base["radial_strength_kPa"] - 1), 1),
        "peeq_p99_after_expansion": round(s["expand"]["peeq_p99_volume"], 3),
        "peeq_p999_after_expansion": round(s["expand"]["peeq_p999_volume"], 3),
        "peeq_max_after_expansion": round(s["expand"]["peeq_max"], 2),
        "volume_pct_past_fracture_strain_after_expansion": round(s["expand"]["volume_pct_over_fracture_strain"], 3),
        "volume_pct_yielded_after_expansion": round(s["expand"]["volume_pct_yielded"], 1),
        "nodes": r["nodes"],
    })
with open(os.path.join(OUT, "summary.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

# mesh check on bare
mc = []
for tag in ("h0.02_nz2", "h0.015_nz3", "h0.01_nz4"):
    try:
        r, s, _ = load("bare", tag)
    except FileNotFoundError:
        continue
    mc.append({"mesh": tag, "nodes": r["nodes"], "elements": r["elements"],
               "radial_stiffness_kPa_per_pct": round(r["elastic_radial_stiffness_kPa_per_pct"], 2),
               "recoil_pct": round(r["recoil_pct"], 2), "radial_strength_kPa": round(r["radial_strength_kPa"], 1),
               "crimp_force_N": round(r["crimp_force_N"], 4),
               "peeq_p99_after_expansion": round(s["expand"]["peeq_p99_volume"], 3),
               "peeq_max_after_expansion": round(s["expand"]["peeq_max"], 2),
               "elastic_peak_stress_per_N_MPa": round(r["elastic_peak_vm_per_N"], 0)})
if mc:
    with open(os.path.join(OUT, "mesh_check.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(mc[0])); w.writeheader(); w.writerows(mc)

# crush curves and crown strain maps
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(figsize=(6, 4))
for d in DES:
    r, _, _ = load(d)
    cc = r["crush_curve"]; R = 1.55 * 3.5 / 3.2; L = 20.1 / 16
    ax.plot(100 * np.array(cc["fraction"]), np.array(cc["force_N"]) / R / L * 1e3, label=SHORT[d], lw=2)
ax.set_xlabel("Squeeze, % of diameter"); ax.set_ylabel("Pressure the stent resists, kPa"); ax.set_xlim(0, 12); ax.grid(alpha=.3); ax.legend(ncol=2, fontsize=9)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "crush_curves.png"), dpi=160); plt.close(fig)

fig, axs = plt.subplots(1, 7, figsize=(14, 3.6))
for ax, d in zip(axs, DES):
    z = np.load(os.path.join(load(d)[2], "peeq_crown.npz"))
    sc = ax.scatter(z["xy"][:, 1] * 1000, z["xy"][:, 0] * 1000, c=z["peeq"], s=2.2, cmap="magma_r", vmin=0, vmax=0.4, linewidths=0)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_title(SHORT[d], fontsize=13)
cb = fig.colorbar(sc, ax=axs, fraction=0.015, pad=0.01); cb.set_label("Permanent (plastic) strain")
plt.savefig(os.path.join(OUT, "crown_strain_maps.png"), dpi=200, bbox_inches="tight"); plt.close(fig)
for r in rows:
    print(r)
for m in mc:
    print(m)
