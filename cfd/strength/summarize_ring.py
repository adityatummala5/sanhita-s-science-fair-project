#!/usr/bin/env python3
"""Table and figures for the whole-ring contact runs (ring_fea.py) against the crown unit.

Run from cfd/:  python3 strength/summarize_ring.py results/4_structural/ring_contact
Reads ring_<design>.json, unit_<design>_h0.06_nz1.json and ring_H2_round_bigfillet_crimp_gap.json
in that folder; writes summary.csv, crush_curves.png and crimp_gap.png there.
"""
import csv, json, os, sys

DESIGNS = ["bare", "R2_big_round", "O3b_02", "O3b_01"]
LABEL = {"bare": "bare", "R2_big_round": "R2", "O3b_02": "O3b_02", "O3b_01": "O3b_01", "H2_round_bigfillet": "H2 (base fillets)"}
COLOR = {"bare": "#4C72B0", "R2_big_round": "#DD8452", "O3b_02": "#55A868", "O3b_01": "#8172B3", "H2_round_bigfillet": "#C44E52"}


def main(folder):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    J = lambda n: json.load(open(os.path.join(folder, n)))
    rows = []
    for d in DESIGNS:
        r, u = J(f"ring_{d}.json"), J(f"unit_{d}_h0.06_nz1.json")
        rows.append({"design": d,
                     "ring_reaches_1p1mm": r["crimp_reached_mm"] < 1.1 + 1e-3, "ring_contact_engaged": r["first_contact_D_mm"] is not None,
                     "ring_min_gap_at_1p1mm_um": round(r["min_gap_at_crimp_um"], 1),
                     "unit_first_interference_mm": u["first_interference_mm"],
                     "ring_recoil_pct": round(r["recoil_pct"], 2), "unit_recoil_pct": round(u["recoil_pct"], 2),
                     "ring_crush_10pct_kPa": round(r["radial_strength_kPa"], 1), "unit_crush_10pct_kPa": round(u["radial_strength_kPa"], 1),
                     "ring_over_unit_crush": round(r["radial_strength_kPa"] / u["radial_strength_kPa"], 3),
                     "ring_foreshortening_pct": round(r["foreshortening_pct"], 2),
                     "ring_strain_crimp_p99_9": r["strain_crimp"]["p99_9"], "unit_strain_crimp_p99_9": u["strain_crimp"]["p99_9"],
                     "ring_strain_expand_p99_9": r["strain_expand"]["p99_9"], "unit_strain_expand_p99_9": u["strain_expand"]["p99_9"],
                     "ring_released_mm": round(r["released_mm"], 4), "ring_released_radius_spread_um": round(r["released_abluminal_radius_spread_um"], 1),
                     "ring_release_ramped": r["release_ramped"]})
    nc = J("ring_bare_no_contact.json")
    rows.append({"design": "bare, contact off", "ring_reaches_1p1mm": True, "ring_contact_engaged": False,
                 "ring_min_gap_at_1p1mm_um": round(nc["min_gap_at_crimp_um"], 1), "ring_recoil_pct": round(nc["recoil_pct"], 2),
                 "ring_crush_10pct_kPa": round(nc["radial_strength_kPa"], 1), "ring_foreshortening_pct": round(nc["foreshortening_pct"], 2),
                 "ring_strain_crimp_p99_9": nc["strain_crimp"]["p99_9"], "ring_strain_expand_p99_9": nc["strain_expand"]["p99_9"],
                 "ring_released_mm": round(nc["released_mm"], 4)})
    with open(os.path.join(folder, "summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    # crush curves: ring (solid) and unit (dashed), pressure against diameter loss
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for d in DESIGNS:
        r, u = J(f"ring_{d}.json"), J(f"unit_{d}_h0.06_nz1.json")
        ax.plot([100 * x for x in r["crush_curve"]["fraction"]], r["crush_curve"]["pressure_kPa"], color=COLOR[d], lw=1.8, label=f"{LABEL[d]}, ring")
        Ru = 1.55 * u["released_mm"] / 3.2
        ax.plot([100 * x for x in u["crush_curve"]["fraction"]], [n / Ru / (20.1 / 16) * 1e3 for n in u["crush_curve"]["force_hoop_N"]],
                color=COLOR[d], lw=1.2, ls="--", label=f"{LABEL[d]}, crown unit")
    ax.axvline(10, color="0.6", lw=0.8)
    ax.set_xlabel("diameter loss (%)"); ax.set_ylabel("crush pressure (kPa)")
    ax.set_title("Crush after crimp to 1.1 mm, expansion to 3.4 mm and release\n(60 um mesh; read at 10%)", fontsize=10)
    ax.legend(fontsize=7, ncol=2, frameon=False); ax.set_xlim(0, 12.5); ax.set_ylim(0, None)
    fig.tight_layout(); fig.savefig(os.path.join(folder, "crush_curves.png"), dpi=140); plt.close(fig)
    # closest approach between neighbouring arms while crimping
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for d in DESIGNS + ["H2_round_bigfillet"]:
        g = J("ring_H2_round_bigfillet_crimp_gap.json")["crimp_gap_curve"] if d == "H2_round_bigfillet" else J(f"ring_{d}.json")["crimp_gap_curve"]
        pts = [(p["D_mm"], p["gap_um"]) for p in g if p["D_mm"] is not None]
        ax.plot([p[0] for p in pts], [p[1] for p in pts], marker="o", ms=3, color=COLOR[d], label=LABEL[d])
    ax.axvline(1.1, color="0.6", lw=0.8); ax.axhline(1.0, color="0.6", lw=0.6, ls=":")
    ax.invert_xaxis(); ax.set_xlabel("ring diameter while crimping (mm)"); ax.set_ylabel("closest approach between neighbouring arms (um)")
    ax.set_title("Whole ring with contact: gap between arms during the crimp", fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(folder, "crimp_gap.png"), dpi=140); plt.close(fig)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main(sys.argv[1])
