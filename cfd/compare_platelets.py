#!/usr/bin/env python3
"""Platelet adhesion/aggregation: denticle-coated stents vs height-matched bare stents,
and faired (streamlined) struts vs the bare stent.

Pairs (textured design  vs  bare stent whose struts are as thick as strut + denticle):
    student_sector (42.7 um denticles)  vs  bare_thick143 (143 um struts)
    D4_dense       (41.8 um, dense)     vs  bare_thick143
    D3_short       (24.3 um)            vs  bare_thick124 (124 um struts)
    F1_rounded, F2_faired (same footprint and 100 um peak)  vs  bare (100 um struts)
plus the standard 100 um bare stent as a reference.

Every design gets: pulsatile Carreau CFD (coarse mesh, 2 heartbeats) and the same
platelet simulation (pipeline/platelets.py, identical parameters and random seed),
exported as GIFs + data to results/1_denticles_generic_waveform/platelet_comparison/.

Mesh check: --preset medium (or fine) repeats bare, F1_rounded and F2_faired on that mesh
(override with --designs a,b,c) into results/platelet_comparison_<preset>/, and the summary
stage adds mesh_comparison.csv: every metric on the coarse and the finer mesh, side by side.

Stages (run from cfd/):
  python3 compare_platelets.py --stage cfd        # OpenFOAM runs that are missing
  python3 compare_platelets.py --stage platelets  # platelet runs (waits for each CFD case)
  python3 compare_platelets.py --stage summary    # tables, comparison figures and GIFs
  python3 compare_platelets.py                    # all three, one after another
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "pipeline"))

import case as fc        # noqa: E402
import paths             # noqa: E402

PAIRS = [("student_sector", "bare_thick143"), ("D4_dense", "bare_thick143"), ("D3_short", "bare_thick124"),
         ("F1_rounded", "bare"), ("F2_faired", "bare"),          # faired struts: same footprint and peak height as bare
         ("H1_hybrid", "bare"), ("H1_hybrid", "F1_rounded")]     # hybrid = F1 + base fillets
DESIGNS = ["bare", "bare_thick124", "bare_thick143", "student_sector", "D3_short", "D4_dense",
           "F1_rounded", "F2_faired", "H1_hybrid"]   # CFD finishing order
LABEL = {"bare": "bare, 100 µm struts", "bare_thick143": "bare, 143 µm struts", "bare_thick124": "bare, 124 µm struts",
         "student_sector": "Sanhita's denticles (43 µm)", "D4_dense": "D4 dense denticles (42 µm)",
         "D3_short": "D3 short denticles (24 µm)",
         "F1_rounded": "F1 faired: rounded edges (25 µm)", "F2_faired": "F2 faired: full taper",
         "H1_hybrid": "H1 hybrid: rounded edges + 30 µm base fillets"}
PRESET = "coarse"
RUN_ROOT = os.path.join(HERE, "runs", "coarse-pulsatile")
OUT = os.path.join(paths.DENTICLES, "platelet_comparison")
COARSE_OUT = OUT
MESH_CHECK_DESIGNS = ["bare", "F1_rounded", "F2_faired"]


def configure(preset: str, designs: list[str] | None):
    """Point the stages at runs/<preset>-pulsatile and the matching results folder."""
    global PRESET, RUN_ROOT, OUT, DESIGNS
    PRESET = preset
    RUN_ROOT = os.path.join(HERE, "runs", f"{preset}-pulsatile")
    OUT = COARSE_OUT if preset == "coarse" else os.path.join(paths.LAD, f"platelet_comparison_{preset}_lad")
    if designs:
        DESIGNS = designs
    elif preset != "coarse":
        DESIGNS = MESH_CHECK_DESIGNS


def setup():
    cfg = json.load(open(os.path.join(HERE, "config/experiment.json")))
    w = cfg["window"]
    dom = fc.Domain(x0=w["x0"], x1=w["x1"], theta0_deg=w["theta0_deg"], theta1_deg=w["theta1_deg"],
                    **cfg.get("domain", {}))
    return cfg, dom


def stage_cfd(np_):
    # runs/ is not kept in git; a design whose platelet results exist needs no CFD
    need = [d for d in DESIGNS if not os.path.exists(os.path.join(RUN_ROOT, d, "metrics.json"))
            and not os.path.exists(os.path.join(OUT, d, "summary.json"))]
    if need:
        subprocess.run([sys.executable, os.path.join(HERE, "run.py"), "--preset", PRESET, "--mode", "pulsatile",
                        "--only", ",".join(need), "--np", str(np_), "--cycles", "2", "--snapshots", "20",
                        "--keep-snapshots", "--skip-existing", "--resume"], check=True)


def stage_platelets(cfg, dom, wait):
    import animate
    import platelets as pl
    period = cfg["inlet"]["period_s"]
    for d in DESIGNS:
        out = os.path.join(OUT, d)
        if os.path.exists(os.path.join(out, "summary.json")):
            print(f"{d}: platelet results exist, skipping")
            continue
        cdir = os.path.join(RUN_ROOT, d)
        while wait and not os.path.exists(os.path.join(cdir, "metrics.json")):
            time.sleep(30)
        print(f"=== {d}: flow export + platelet simulation")
        animate.export_flow(cdir, out, dom, cfg["physics"]["rho"], period, LABEL[d],
                            timeseries_name="flow_timeseries.csv")
        json.dump(json.load(open(os.path.join(cdir, "metrics.json"))), open(os.path.join(out, "flow_metrics.json"), "w"),
                  indent=2)
        times = animate.snapshot_times(cdir, period)
        pl.simulate(cdir, times, period, dom, os.path.join(HERE, "geometry_out", f"{d}.stl"), out,
                    pl.PlateletParams(n_cycles=2.0), title=LABEL[d],
                    timeseries_name="platelet_timeseries.csv")
        pl.growth_gif(os.path.join(out, "adhered_platelets.csv"), dom, os.path.join(HERE, "geometry_out", f"{d}.stl"),
                      os.path.join(out, "deposition_growth.gif"), 2 * period)


# --------------------------------------------------------------------------
def _load(d):
    s = json.load(open(os.path.join(OUT, d, "summary.json")))
    f = json.load(open(os.path.join(OUT, d, "flow_metrics.json")))
    g = json.load(open(os.path.join(HERE, "geometry_out", f"{d}.json")))
    rows = list(csv.DictReader(open(os.path.join(OUT, d, "adhered_platelets.csv"))))
    w = s["parcel_weight_platelets"]
    n_par = len(rows)
    total = n_par * w
    return {
        "design": d, "label": LABEL[d],
        "max_height_above_100um_strut_um": round(g["max_protrusion_um"], 1),
        "strut_volume_mm3": round(g["volume_mm3"], 4),
        "wetted_stent_area_mm2": round(s["stent_wetted_area_mm2"], 3),
        "platelets_total_deposited": round(total),
        "platelets_total_counting_error": round(math.sqrt(max(n_par, 1)) * w),
        "platelets_adhered_to_stent": round(s["platelets_adhered_to_stent"]),
        "platelets_aggregated": round(s["platelets_aggregated"]),
        "aggregated_fraction_pct": round(100 * s["platelets_aggregated"] / max(total, 1), 1),
        "deposit_density_per_mm2": round(total / s["stent_wetted_area_mm2"]),
        "deposits_on_strut_sides_pct": round(100 * s["platelets_adhered_strut_sides"] / max(s["platelets_adhered_to_stent"], 1), 1),
        "platelets_passing_per_s": round(s["platelets_injected"] / s["simulated_time_s"]),
        "deposited_per_million_passing": round(1e6 * total / s["platelets_injected"], 1),
        "parcel_weight": round(w, 2),
        "parcels_deposited": n_par,
        "parcels_aggregated": sum(1 for r in rows if r["site"] == "aggregate"),
        "parcels_adhered": sum(1 for r in rows if r["site"] != "aggregate"),
        **_cluster_stats(rows, w),
        "wall_TAWSS_Pa": round(f["wall_stented_TAWSS_mean_Pa"], 3),
        "wall_lowWSS_area_pct": round(f["wall_stented_lowWSS_area_pct"], 1),
        "wall_RRT_perPa": round(f["wall_stented_RRT_mean_perPa"], 2),
        "stent_TAWSS_Pa": round(f["stent_TAWSS_mean_Pa"], 3),
        "stent_lowWSS_area_pct": round(f["stent_lowWSS_area_pct"], 1),
        "recirc_volume_mm3": round(f["recirc_volume_mm3"], 5),
        "pressure_drop_Pa": round(f["pressure_drop_Pa"], 2),
    }


def _cluster_stats(rows, w, link_mm=0.012):
    """Aggregates grouped into clusters (single linkage, 12 um ~ activation radius + platelet).
    A few runaway clusters can dominate the aggregated count, so report them separately."""
    import numpy as np
    from scipy.cluster.hierarchy import fcluster, linkage
    X = np.array([[float(r[k]) for k in ("x_mm", "y_mm", "z_mm")] for r in rows if r["site"] == "aggregate"])
    if len(X) < 2:
        return {"aggregate_clusters": len(X), "largest_aggregate_cluster_platelets": round(len(X) * w),
                "aggregated_outside_two_largest_clusters": round(len(X) * w)}
    sizes = np.sort(np.bincount(fcluster(linkage(X, "single"), link_mm, "distance"))[1:])[::-1]
    return {"aggregate_clusters": int(len(sizes)), "largest_aggregate_cluster_platelets": round(sizes[0] * w),
            "aggregated_outside_two_largest_clusters": round(sizes[2:].sum() * w)}


def _fix_timeseries(cfg, dom):
    """Older runs wrote the flow and platelet time series to the same timeseries.csv (the platelet
    one won). Rename the platelet one and regenerate the flow one (data only, no GIF)."""
    import animate
    for d in DESIGNS:
        out = os.path.join(OUT, d)
        if not os.path.exists(os.path.join(out, "summary.json")):
            continue
        old = os.path.join(out, "timeseries.csv")
        if os.path.exists(old) and "free_parcels" in open(old).readline():
            os.replace(old, os.path.join(out, "platelet_timeseries.csv"))
        if not os.path.exists(os.path.join(out, "flow_timeseries.csv")):
            print(f"{d}: regenerating flow_timeseries.csv")
            animate.export_flow(os.path.join(RUN_ROOT, d), out, dom, cfg["physics"]["rho"], cfg["inlet"]["period_s"],
                                LABEL[d], timeseries_name="flow_timeseries.csv", make_gif=False)


def stage_summary(cfg, dom):
    _fix_timeseries(cfg, dom)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    rows = {d: _load(d) for d in DESIGNS if os.path.exists(os.path.join(OUT, d, "summary.json"))}
    with open(os.path.join(OUT, "comparison.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(next(iter(rows.values()))))
        w.writeheader()
        for d in DESIGNS:
            if d in rows:
                w.writerow(rows[d])
    pair_rows = []
    for tex, ctl in PAIRS:
        if tex in rows and ctl in rows:
            a, b = rows[tex], rows[ctl]
            pr = {"textured": tex, "control": ctl}
            for k in ("platelets_total_deposited", "platelets_adhered_to_stent", "platelets_aggregated",
                      "aggregated_outside_two_largest_clusters",
                      "deposit_density_per_mm2", "wall_TAWSS_Pa", "wall_lowWSS_area_pct", "stent_TAWSS_Pa",
                      "stent_lowWSS_area_pct", "recirc_volume_mm3", "pressure_drop_Pa"):
                pr[f"{k}_textured"] = a[k]
                pr[f"{k}_control"] = b[k]
                pr[f"{k}_change_pct"] = round(100 * (a[k] - b[k]) / b[k], 1) if b[k] else ""
            # Poisson counting noise on the simulated parcels -> z-score of the difference
            for k, n in (("platelets_total_deposited", "parcels_deposited"), ("platelets_adhered_to_stent", "parcels_adhered"),
                         ("platelets_aggregated", "parcels_aggregated")):
                var = a[n] * a["parcel_weight"] ** 2 + b[n] * b["parcel_weight"] ** 2
                pr[f"{k}_z_score"] = round((a[k] - b[k]) / math.sqrt(var), 1) if var else ""
            pair_rows.append(pr)
    with open(os.path.join(OUT, "pairwise_textured_vs_control.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pair_rows[0]))
        w.writeheader()
        w.writerows(pair_rows)

    # ---- bar chart ---------------------------------------------------------
    order = [d for d in ["bare", "F1_rounded", "F2_faired", "H1_hybrid", "bare_thick124", "D3_short", "bare_thick143",
                         "student_sector", "D4_dense"] if d in rows]
    col = {"bare": "0.6", "bare_thick124": "0.35", "bare_thick143": "0.2",
           "D3_short": "tab:green", "student_sector": "tab:orange", "D4_dense": "tab:blue",
           "F1_rounded": "tab:purple", "F2_faired": "tab:pink", "H1_hybrid": "tab:cyan"}
    panels = [("platelets_total_deposited", "platelets deposited in 1.8 s\n(lower = better)", True),
              ("deposit_density_per_mm2", "deposits per mm² of stent\n(lower = better)", False),
              ("platelets_aggregated", "platelets aggregated\n(lower = better)", False),
              ("wall_lowWSS_area_pct", "artery wall area, TAWSS < 0.4 Pa (%)\n(lower = better)", False),
              ("stent_lowWSS_area_pct", "stent area, TAWSS < 0.4 Pa (%)\n(lower = better)", False),
              ("wall_TAWSS_Pa", "artery wall TAWSS (Pa)\n(higher = better)", False)]
    fig, axs = plt.subplots(2, 3, figsize=(16, 9))
    for ax, (k, title, err) in zip(axs.ravel(), panels):
        vals = [rows[d][k] for d in order]
        e = [rows[d]["platelets_total_counting_error"] for d in order] if err else None
        ax.bar(range(len(order)), vals, color=[col[d] for d in order], yerr=e, capsize=3)
        ax.set_xticks(range(len(order)), [LABEL[d] for d in order], rotation=35, ha="right", fontsize=8)
        ax.set_title(title, fontsize=10)
    fig.suptitle("Denticle-coated and faired-strut stents vs bare controls "
                 f"(grey = bare controls; error bars = particle counting noise; {PRESET} mesh)")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT, "comparison.png"), dpi=110)
    plt.close(fig)

    if PRESET == "coarse":
        _faired_cross_sections(os.path.join(OUT, "faired_cross_sections.png"))
    else:
        _mesh_comparison(rows)

    # ---- per-pair side-by-side deposition-growth GIFs ------------------------
    for tex, ctl in PAIRS + [("bare_thick143", "bare")]:
        if tex in rows and ctl in rows:
            _pair_gif(tex, ctl, dom, os.path.join(OUT, f"pair_{tex}_vs_{ctl}.gif"), 2 * cfg["inlet"]["period_s"])
    print(f"summary written to {OUT}")


def _mesh_comparison(rows):
    """Every metric of every design on the coarse mesh and on this preset's mesh, plus each
    faired design's % change vs bare on both meshes (the quantity the mesh check is about)."""
    coarse = {r["design"]: r for r in csv.DictReader(open(os.path.join(COARSE_OUT, "comparison.csv")))}
    keys = [k for k in next(iter(rows.values())) if k not in ("design", "label")]
    out = []
    for d, r in rows.items():
        if d not in coarse:
            continue
        for k in keys:
            try:
                a, b = float(coarse[d][k]), float(r[k])
            except (TypeError, ValueError):
                continue
            row = {"design": d, "metric": k, "coarse": a, PRESET: b,
                   "mesh_change_pct": round(100 * (b - a) / a, 1) if a else ""}
            if d != "bare" and "bare" in rows and "bare" in coarse:
                ca, cb = float(coarse["bare"][k]), float(rows["bare"][k])
                row["vs_bare_coarse_pct"] = round(100 * (a - ca) / ca, 1) if ca else ""
                row[f"vs_bare_{PRESET}_pct"] = round(100 * (b - cb) / cb, 1) if cb else ""
            out.append(row)
    fields = ["design", "metric", "coarse", PRESET, "mesh_change_pct", "vs_bare_coarse_pct", f"vs_bare_{PRESET}_pct"]
    with open(os.path.join(OUT, "mesh_comparison.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(out)


def _faired_cross_sections(path, x_mm=2.0, s_window_um=(760, 930)):
    """One strut cut by the plane x = x_mm, for the bare stent and the faired designs (equal aspect)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import trimesh
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for d, c in (("bare", "0.4"), ("F1_rounded", "tab:purple"), ("F2_faired", "tab:pink"), ("H1_hybrid", "tab:cyan")):
        stl = os.path.join(HERE, "geometry_out", f"{d}.stl")
        if not os.path.exists(stl):
            continue
        sec = trimesh.load(stl).section(plane_origin=(x_mm, 0, 0), plane_normal=(1, 0, 0))
        for k, seg in enumerate(sec.discrete if sec is not None else []):
            s = 1.5e3 * np.arctan2(seg[:, 2], seg[:, 1])
            ax.plot(s, (1.6 - np.hypot(seg[:, 1], seg[:, 2])) * 1e3, color=c, lw=1.6, label=LABEL[d] if k == 0 else None)
    ax.axhspan(-5, 10, color="#f2d0c9", lw=0)
    ax.text(s_window_um[0] + 3, 2, "artery wall (struts sit 10 µm into it)", fontsize=8)
    ax.set_xlim(*s_window_um)
    ax.set_ylim(-5, 105)
    ax.set_aspect("equal")
    ax.set_xlabel("circumferential position (µm)")
    ax.set_ylabel("height above abluminal face (µm)")
    ax.set_title(f"Strut cross-section at x = {x_mm} mm (cut is oblique to the strut, so it looks wider than 100 µm)",
                 fontsize=9)
    ax.legend(fontsize=8, loc="upper right", framealpha=0.95)
    plt.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)


def _pair_gif(a, b, dom, path, t_end, n_frames=60):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import trimesh
    from PIL import Image
    import platelets as pl

    data = {}
    for d in (a, b):
        rows = list(csv.DictReader(open(os.path.join(OUT, d, "adhered_platelets.csv"))))
        X = np.array([[float(r["x_mm"]), float(r["y_mm"]), float(r["z_mm"])] for r in rows]).reshape(-1, 3)
        data[d] = dict(x=X[:, 0], s=1.5 * np.arctan2(X[:, 2], X[:, 1]), t=np.array([float(r["time_s"]) for r in rows]),
                       k=np.array([r["site"] for r in rows]), w=float(rows[0]["platelets_represented"]) if rows else 1,
                       outline=pl._stent_outline(os.path.join(HERE, "geometry_out", f"{d}.stl"), dom))
    imgs = []
    tt = np.linspace(t_end / n_frames, t_end, n_frames)
    for t in tt:
        fig = plt.figure(figsize=(14, 8))
        gs = fig.add_gridspec(2, 2, height_ratios=[3, 1.1], hspace=0.3)
        for j, d in enumerate((a, b)):
            ax = fig.add_subplot(gs[0, j])
            q = data[d]
            for o in q["outline"]:
                ax.fill(o[:, 0], o[:, 1], color="0.82", lw=0)
            m = q["t"] <= t
            for site, c, mk in (("stent_luminal", "red", "o"), ("stent_side", "darkorange", "o"),
                                ("aggregate", "darkred", "s")):
                mm = m & (q["k"] == site)
                ax.scatter(q["x"][mm], q["s"][mm], s=7, c=c, marker=mk, lw=0)
            ax.set_aspect("equal")
            ax.set_xlim(dom.x0 - 0.1, dom.x1 + 0.1)
            ax.set_ylim(1.5 * math.radians(dom.theta0_deg), 1.5 * math.radians(dom.theta1_deg))
            ax.set_title(f"{LABEL[d]}\n{int(m.sum() * q['w']):,} platelets deposited", fontsize=11)
            ax.set_xlabel("axial (mm)  → flow")
        ax = fig.add_subplot(gs[1, :])
        for d, c in ((a, "tab:orange"), (b, "0.3")):
            q = data[d]
            ts = np.sort(q["t"])
            ax.plot(ts, np.arange(1, len(ts) + 1) * q["w"], color=c, label=LABEL[d])
        ax.axvline(t, color="crimson", lw=1)
        ax.set_xlim(0, t_end)
        ax.set_xlabel("time (s)")
        ax.set_ylabel("platelets deposited")
        ax.legend(fontsize=9, loc="upper left")
        ax.set_title("red = strut top, orange = strut side/corner, dark squares = aggregated", fontsize=9, loc="left")
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=70)
        plt.close(fig)
        buf.seek(0)
        imgs.append(Image.open(buf).convert("RGB"))
    pal = [im.quantize(colors=96, method=Image.Quantize.MEDIANCUT) for im in imgs]
    pal[0].save(path, save_all=True, append_images=pal[1:], duration=120, loop=0, optimize=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", choices=["all", "cfd", "platelets", "summary"], default="all")
    ap.add_argument("--np", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--wait", action="store_true", help="platelet stage: wait for CFD cases still running")
    ap.add_argument("--preset", default="coarse", choices=list(fc.PRESETS),
                    help="mesh preset; anything but coarse is a mesh check (see module docstring)")
    ap.add_argument("--designs", default="", help="comma-separated designs (default depends on --preset)")
    args = ap.parse_args()
    configure(args.preset, [d for d in args.designs.split(",") if d])
    cfg, dom = setup()
    os.makedirs(OUT, exist_ok=True)
    if args.stage in ("all", "cfd"):
        stage_cfd(args.np)
    if args.stage in ("all", "platelets"):
        stage_platelets(cfg, dom, args.wait)
    if args.stage in ("all", "summary"):
        stage_summary(cfg, dom)


if __name__ == "__main__":
    main()
