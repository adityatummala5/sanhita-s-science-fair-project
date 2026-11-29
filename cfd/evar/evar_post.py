"""Post-processing for evar_cfd.py: macro maps + shear history, micro sweep metrics,
and the cycle-weighted textured-vs-smooth comparison. Writes cfd/results/evar/."""
from __future__ import annotations

import csv
import glob
import json
import math
import os

import numpy as np
import pyvista as pv

import evar_cfd as ec

RHO = ec.RHO
RES = ec.RES
BLUE, ORANGE = "#257de0", "#f47230"            # categorical slots 1-2 (validated)
TXT, TXT2, GRID = "#191919", "#666666", "#e6e6e6"
SEQ = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]   # blue 100->700


def seq_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("seqblue", SEQ)


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(TXT2)
    ax.tick_params(colors=TXT2, labelsize=9)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def _reader(cdir):
    foam = os.path.join(cdir, "case.foam")
    open(foam, "a").close()
    r = pv.OpenFOAMReader(foam)
    r.cell_to_point_creation = False
    return r


def _patch(data, name):
    for k in data["boundary"].keys():
        if k.split("/")[-1] == name:
            return data["boundary"][k]
    raise KeyError(name)


def _area_c(mesh):
    sz = mesh.compute_cell_sizes(length=False, volume=False)
    return np.asarray(sz.cell_data["Area"]), np.asarray(mesh.cell_centers().points)


# ==========================================================================
# Micro
# ==========================================================================
def micro_window():
    (x0, x1), (y0, y1), _ = ec.micro_box()
    m = 3 * ec.D.pitch_stream
    return (x0 + m) * 1e-3, (x1 - m) * 1e-3, (y1 - y0) * 1e-3      # m


def read_micro(cdir):
    r = _reader(cdir)
    r.set_active_time_value(r.time_values[-1])
    r.enable_all_patch_arrays()
    d = r.read()
    wall_name = "texture" if "tex" in os.path.basename(cdir) else "bottom"
    wall, top, inner = _patch(d, wall_name), _patch(d, "top"), d["internalMesh"]
    return wall, top, inner


def micro_metrics(cdir):
    tau_target = float(os.path.basename(cdir).split("tau")[1].split("_")[0].replace("p", "."))
    wall, top, inner = read_micro(cdir)
    xa, xb, width = micro_window()
    A, C = _area_c(wall)
    sel = (C[:, 0] >= xa) & (C[:, 0] <= xb)
    w = -RHO * np.asarray(wall.cell_data["wallShearStress"])[sel]       # stress ON the wall, Pa
    A, C = A[sel], C[sel]
    At, Ct = _area_c(top)
    st = (Ct[:, 0] >= xa) & (Ct[:, 0] <= xb)
    tau_t = float(np.sum(RHO * np.asarray(top.cell_data["wallShearStress"])[st, 0] * At[st]) / At[st].sum())
    sgn = math.copysign(1, tau_t)
    mag = np.linalg.norm(w, axis=1)
    planform = (xb - xa) * width
    shear_force_x = float(np.sum(w[:, 0] * A))
    vol = inner.compute_cell_sizes(length=False, area=False)
    V = np.asarray(vol.cell_data["Volume"])
    Ci = np.asarray(inner.cell_centers().points)
    Ux = np.asarray(inner.cell_data["U"])[:, 0]
    si = (Ci[:, 0] >= xa) & (Ci[:, 0] <= xb)
    recirc = float(np.sum(V[si & (Ux * sgn < 0)]) / planform)
    nu = np.asarray(inner.cell_data["nu"]) if "nu" in inner.cell_data else None
    low = si & (Ci[:, 2] < ec.D.height * 1e-3)
    mu_crev = float(np.sum(RHO * nu[low] * V[low]) / V[low].sum()) if nu is not None and low.any() else float("nan")
    U_lid = ec.lid_velocity(tau_target)
    g = ec.shear_rate(tau_t)
    delta = ec.MICRO["H"] * 1e-3 - U_lid / g           # virtual wall origin above z = 0 (m)
    order = np.argsort(mag)
    cum = np.cumsum(A[order]) / A.sum()
    pct = lambda q: float(mag[order][np.searchsorted(cum, q)])
    mesh = json.load(open(os.path.join(cdir, "mesh.json")))
    return dict(
        case=os.path.basename(cdir), tau_target_Pa=tau_target, tau_Pa=tau_t, cells=mesh["cells"],
        lid_m_s=U_lid, wetted_area_ratio=float(A.sum() / planform),
        mean_wss_over_tau=float(np.sum(mag * A) / A.sum() / abs(tau_t)),
        p01_wss_over_tau=pct(0.01) / abs(tau_t), p50_wss_over_tau=pct(0.5) / abs(tau_t),
        p99_wss_over_tau=pct(0.99) / abs(tau_t), max_wss_over_tau=float(mag.max() / abs(tau_t)),
        sheltered_area_pct=float(100 * A[mag < 0.5 * abs(tau_t)].sum() / A.sum()),
        lowwss_area_pct=float(100 * A[mag < 0.4].sum() / A.sum()),
        reversed_shear_area_pct=float(100 * A[w[:, 0] * sgn < 0].sum() / A.sum()),
        recirc_thickness_um=1e6 * recirc,
        form_drag_pct=float(100 * (1 - shear_force_x / (tau_t * planform))),
        virtual_origin_um=1e6 * delta, crevice_viscosity_mPas=1e3 * mu_crev,
    )


def micro_face_wss(cdir):
    wall, _, _ = read_micro(cdir)
    xa, xb, _ = micro_window()
    A, C = _area_c(wall)
    sel = (C[:, 0] >= xa) & (C[:, 0] <= xb)
    return A[sel], -RHO * np.asarray(wall.cell_data["wallShearStress"])[sel]


# ==========================================================================
# Macro
# ==========================================================================
def macro_regions(C_mm):
    G = ec.G
    regs = {}
    regs["graft"] = np.zeros(len(C_mm), bool)
    regs["main body (z -15 to -35 mm)"] = (C_mm[:, 2] <= -15) & (C_mm[:, 2] >= -35)
    dirs = {"main body (z -15 to -35 mm)": np.array([0, 0, -1.0])}
    limb_any = np.zeros(len(C_mm), bool)
    for side, (R, t) in zip(("L", "R"), eg_frames()):
        d = R @ np.array([0, 0, -1.0])
        rel = C_mm - np.asarray(t)
        s = rel @ d
        rad = np.linalg.norm(rel - np.outer(s, d), axis=1)
        on = rad < G.d_limb / 2 + 0.5
        regs[f"limb {side} (25-45 mm)"] = on & (s >= 25) & (s <= 45)
        dirs[f"limb {side} (25-45 mm)"] = d
        limb_any |= on & (s <= G.l_limb - 2)
    regs["graft"] = ((C_mm[:, 2] <= 0) & (C_mm[:, 2] >= -(G.l_main + G.l_trans))) | limb_any
    return regs, dirs


def eg_frames():
    return ec.eg.limb_frames(ec.G)


def macro_analysis():
    cdir = os.path.join(ec.RUNS, "macro")
    r = _reader(cdir)
    times = np.array(r.time_values)
    end = times.max()
    last = times[times > end - ec.PERIOD + 1e-6]
    r.disable_all_patch_arrays()
    r.enable_patch_array("patch/graftWall")
    hist, tt = [], []
    for t in last:
        r.set_active_time_value(t)
        d = r.read()
        wall = _patch(d, "graftWall")
        hist.append(-RHO * np.asarray(wall.cell_data["wallShearStress"]))
        tt.append(t)
    r.set_active_time_value(end)
    d = r.read()
    wall = _patch(d, "graftWall")
    A, C = _area_c(wall)
    C_mm = 1e3 * C
    W = np.stack(hist)                                     # (nt, nf, 3)
    tawss = RHO * np.asarray(wall.cell_data["magWSSMean"])
    meanvec = RHO * np.linalg.norm(np.asarray(wall.cell_data["wallShearStressMean"]), axis=1)
    osi = np.clip(0.5 * (1 - meanvec / np.maximum(tawss, 1e-12)), 0, 0.5)
    rrt = 1.0 / np.maximum(meanvec, 1e-6)
    regs, dirs = macro_regions(C_mm)
    g = regs["graft"]
    out = {"cycle_start_s": float(end - ec.PERIOD), "n_snapshots": len(tt)}
    stats = {}
    for name, sel in regs.items():
        a = A[sel]
        stats[name] = dict(
            area_mm2=float(1e6 * a.sum()),
            TAWSS_mean_Pa=float(np.sum(tawss[sel] * a) / a.sum()),
            TAWSS_lt_0p4_area_pct=float(100 * a[tawss[sel] < 0.4].sum() / a.sum()),
            OSI_mean=float(np.sum(osi[sel] * a) / a.sum()),
            OSI_gt_0p1_area_pct=float(100 * a[osi[sel] > 0.1].sum() / a.sum()),
            RRT_median_1_per_Pa=float(np.median(rrt[sel])))
    out["regions"] = stats
    # region-averaged along-flow WSS history (drives the micro model)
    taus = {}
    for name, d in dirs.items():
        sel = regs[name]
        taus[name] = (W[:, sel, :] @ d * A[sel]).sum(1) / A[sel].sum()
    # inflow
    fl = {}
    for k in ("flows", "flowL", "flowR"):
        f = sorted(glob.glob(os.path.join(cdir, "postProcessing", k, "*", "surfaceFieldValue.dat")))
        dat = np.vstack([np.loadtxt(p, comments="#") for p in f])
        dat = dat[dat[:, 0] > end - ec.PERIOD]
        fl[k] = dat
    q_in = -fl["flows"][:, 1] * 60e3         # inlet phi is negative for inflow -> L/min
    qL, qR = fl["flowL"][:, 1] * 60e3, fl["flowR"][:, 1] * 60e3
    # time-weighted (adaptive dt clusters samples in high-flow phases)
    tmean = lambda d, q: float(np.trapezoid(q, d[:, 0]) / (d[-1, 0] - d[0, 0]))
    mL, mR = tmean(fl["flowL"], qL), tmean(fl["flowR"], qR)
    out["inflow_mean_L_min"] = tmean(fl["flows"], q_in)
    out["outflow_split_L_pct"] = 100 * mL / (mL + mR)
    mesh = json.load(open(os.path.join(cdir, "mesh.json")))
    out["cells"] = mesh["cells"]
    return dict(summary=out, t=np.array(tt) - (end - ec.PERIOD), taus=taus, wall=wall, tawss=tawss,
                osi=osi, graft=g, q=(fl["flows"][:, 0] - (end - ec.PERIOD), q_in))


def render_macro(M, path):
    wall = M["wall"].copy()
    wall.points *= 1e3
    wall.cell_data["TAWSS"] = M["tawss"]
    wall.cell_data["OSI"] = M["osi"]
    keep = wall.extract_cells(np.where(M["graft"])[0])
    pv.global_theme.background = "white"
    p = pv.Plotter(off_screen=True, shape=(1, 2), window_size=(2000, 1300))
    cm = seq_cmap()
    for k, (f, lim, title) in enumerate([("TAWSS", (0, 1.0), "TAWSS (Pa)"), ("OSI", (0, 0.5), "OSI")]):
        p.subplot(0, k)
        p.add_mesh(keep, scalars=f, cmap=cm, clim=lim, show_edges=False, lighting=False,
                   scalar_bar_args=dict(title=title, color=TXT, fmt="%.2f", vertical=True,
                                        position_x=0.72, position_y=0.2, height=0.6, width=0.05))
        p.add_text(f"Smooth graft, last cycle: {title}", font_size=12, color=TXT)
        p.camera_position = [(150, 210, 10), (0, 0, -64), (0, 0, 1)]
    p.screenshot(path)


# ==========================================================================
# Coupling: cycle-weighted textured wall vs smooth wall
# ==========================================================================
def cycle_compare(levels, taus_t, tau_hist):
    """levels: list of (tau_measured, A, W) for forward sweep (same faces). tau_hist: (nt,) Pa.
    Returns per-face TAWSS and OSI over the cycle for the textured wall."""
    lv = sorted(levels, key=lambda x: x[0])
    A = lv[0][1]
    T = np.array([0.0] + [l[0] for l in lv])
    Wk = np.stack([np.zeros_like(lv[0][2])] + [l[2] for l in lv])     # (nk, nf, 3)

    def w_at(tau):
        s = math.copysign(1, tau)
        a = abs(tau)
        if a >= T[-1]:
            k = len(T) - 2
        else:
            k = max(0, np.searchsorted(T, a) - 1)
        f = (a - T[k]) / (T[k + 1] - T[k])
        return s * (Wk[k] + f * (Wk[k + 1] - Wk[k]))

    Wt = np.stack([w_at(t) for t in tau_hist])
    tawss = np.linalg.norm(Wt, axis=2).mean(0)
    mv = np.linalg.norm(Wt.mean(0), axis=1)
    osi = np.clip(0.5 * (1 - mv / np.maximum(tawss, 1e-12)), 0, 0.5)
    return A, tawss, osi


def summarise():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(RES, exist_ok=True)

    # ---------------- micro
    rows = []
    for cdir in sorted(glob.glob(os.path.join(ec.RUNS, "micro", "*"))):
        if os.path.exists(os.path.join(cdir, "done")):
            rows.append(micro_metrics(cdir))
    with open(os.path.join(RES, "micro_sweep.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})
    lvl = ec.MICRO["lvl"]
    fwd = sorted([r for r in rows if r["case"].startswith("tex") and r["tau_target_Pa"] > 0
                  and not r["case"].endswith(f"_L{lvl + 1}")], key=lambda r: r["tau_Pa"])

    # metrics vs tau
    fig, axs = plt.subplots(1, 4, figsize=(15, 3.6))
    tau = [r["tau_Pa"] for r in fwd]
    panels = [("mean_wss_over_tau", "Mean |WSS| / applied stress", None),
              ("sheltered_area_pct", "Sheltered area: |WSS| < 0.5x applied (%)", None),
              ("lowwss_area_pct", "Wall area with |WSS| < 0.4 Pa (%)", None),
              ("p99_wss_over_tau", "Crown-tip |WSS| (99th pct) / applied", None)]
    for ax, (k, title, _) in zip(axs, panels):
        _style(ax)
        ax.plot(tau, [r[k] for r in fwd], color=BLUE, lw=2, marker="o", ms=8,
                markeredgecolor="white", markeredgewidth=2)
        if k == "mean_wss_over_tau":
            ax.axhline(1.0, color=ORANGE, lw=2)
            ax.text(tau[-1], 1.0, " smooth wall", color=TXT2, va="bottom", ha="right", fontsize=9)
        if k == "lowwss_area_pct":
            ax.plot([tau[0], 0.4, 0.4, tau[-1]], [100, 100, 0, 0], color=ORANGE, lw=2)
            ax.text(0.45, 3, "smooth wall", color=TXT2, fontsize=9)
        if k in ("sheltered_area_pct",):
            ax.axhline(0, color=ORANGE, lw=2)
            ax.text(tau[-1], 1, "smooth wall: 0", color=TXT2, va="bottom", ha="right", fontsize=9)
            ax.set_ylim(-2, 35)
        if k == "p99_wss_over_tau":
            ax.axhline(1.0, color=ORANGE, lw=2)
            ax.text(tau[-1], 1.02, "smooth wall", color=TXT2, va="bottom", ha="right", fontsize=9)
            ax.set_ylim(0.8, 2.3)
        ax.set_xscale("log")
        ax.set_xlabel("Applied wall shear stress (Pa)", color=TXT2, fontsize=9)
        ax.set_title(title, color=TXT, fontsize=10, loc="left")
    fig.suptitle("Textured wall (blue) vs smooth wall (orange), steady shear sweep", color=TXT,
                 fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "micro_vs_shear.png"), dpi=150)
    plt.close(fig)

    # flow field slice + WSS map at tau = 1 Pa
    ref = next(r for r in fwd if abs(r["tau_target_Pa"] - 1.0) < 1e-9)
    micro_figures(os.path.join(ec.RUNS, "micro", ref["case"]), ref, plt)

    out = {"micro": rows}
    # ---------------- macro + coupling
    if os.path.exists(os.path.join(ec.RUNS, "macro", "done")):
        M = macro_analysis()
        out["macro"] = M["summary"]
        render_macro(M, os.path.join(RES, "macro_tawss_osi.png"))
        levels = []
        for r in fwd:
            A, W = micro_face_wss(os.path.join(ec.RUNS, "micro", r["case"]))
            levels.append((r["tau_Pa"], A, W))
        comp = []
        for name, th in M["taus"].items():
            A, tw, osi_t = cycle_compare(levels, None, th)
            ta_s = float(np.mean(np.abs(th)))
            osi_s = float(0.5 * (1 - abs(np.mean(th)) / ta_s))
            comp.append(dict(region=name,
                             smooth_TAWSS_Pa=ta_s, textured_TAWSS_mean_Pa=float(np.sum(tw * A) / A.sum()),
                             textured_TAWSS_p05_Pa=float(np.percentile(tw, 5)),
                             smooth_lowTAWSS_area_pct=100.0 if ta_s < 0.4 else 0.0,
                             textured_lowTAWSS_area_pct=float(100 * A[tw < 0.4].sum() / A.sum()),
                             smooth_OSI=osi_s, textured_OSI_mean=float(np.sum(osi_t * A) / A.sum()),
                             peak_tau_Pa=float(np.max(th)), min_tau_Pa=float(np.min(th))))
        out["comparison"] = comp
        with open(os.path.join(RES, "comparison.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(comp[0].keys()))
            w.writeheader()
            for r in comp:
                w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
        comparison_figure(M, comp, plt)
    json.dump(out, open(os.path.join(RES, "summary.json"), "w"), indent=1, default=float)
    print(json.dumps(out.get("comparison", rows[:2]), indent=1, default=float))


def micro_figures(cdir, ref, plt):
    from matplotlib.collections import PolyCollection
    from scipy.interpolate import griddata
    from scipy.spatial import cKDTree
    wall, top, inner = read_micro(cdir)
    tau = ref["tau_Pa"]
    g = ec.shear_rate(tau)
    (x0, x1), (y0, y1), _ = ec.micro_box()
    xa, xb = 1e3 * (x0 + 3 * ec.D.pitch_stream), 1e3 * (x0 + 6 * ec.D.pitch_stream)
    fig, axs = plt.subplots(2, 1, figsize=(12, 6.4), sharex=True)
    for ax, yc, lab in zip(axs, (y0, y1), ("crown centreline of rows 1, 3, 5", "crown centreline of rows 2, 4, 6")):
        yy = yc + (1e-4 if yc == y0 else -1e-4)
        sl = inner.slice(normal="y", origin=(0, yy * 1e-3, 0)).triangulate()
        P = np.asarray(sl.points) * 1e6
        faces = sl.faces.reshape(-1, 4)[:, 1:]
        U = np.asarray(sl.cell_data["U"])
        polys = P[faces][:, :, [0, 2]]
        ctr = polys.mean(1)
        keep = (ctr[:, 0] > xa - 20) & (ctr[:, 0] < xb + 20) & (ctr[:, 1] < 100)
        pc = PolyCollection(polys[keep], array=U[keep, 0] / (g * 1e-6), cmap=seq_cmap(), edgecolors="face",
                            linewidths=0.2)
        pc.set_clim(0, 90)
        ax.add_collection(pc)
        # streamlines on a grid, masked to the fluid
        xs, zs = np.linspace(xa, xb, 400), np.linspace(0, 95, 200)
        X, Z = np.meshgrid(xs, zs)
        cc = np.asarray(sl.cell_centers().points)[:, [0, 2]] * 1e6
        d, _ = cKDTree(cc).query(np.c_[X.ravel(), Z.ravel()])
        fluid = (d < 3.0).reshape(X.shape)
        ux = griddata(cc, U[:, 0], (X, Z), method="linear")
        uz = griddata(cc, U[:, 2], (X, Z), method="linear")
        ux[~fluid] = np.nan
        uz[~fluid] = np.nan
        ax.streamplot(X, Z, ux, uz, color="#191919", density=1.6, linewidth=0.5, arrowsize=0.5)
        rev = keep & (U[:, 0] * np.sign(tau) < 0)
        if rev.any():
            ax.add_collection(PolyCollection(polys[rev], facecolors=ORANGE, edgecolors="none"))
        ax.set_xlim(xa, xb)
        ax.set_ylim(0, 95)
        ax.set_aspect("equal")
        ax.set_facecolor("#9c9c9c")
        ax.set_ylabel("Height (um)", color=TXT2, fontsize=9)
        ax.tick_params(colors=TXT2, labelsize=8)
        ax.set_title(f"Streamwise section through the {lab}", color=TXT, fontsize=9, loc="left")
    axs[-1].set_xlabel("Streamwise position (um), flow ->", color=TXT2, fontsize=9)
    cb = fig.colorbar(pc, ax=axs, fraction=0.02, pad=0.01)
    cb.set_label("u / applied shear rate (um)", color=TXT2, fontsize=8)
    cb.ax.tick_params(labelsize=8, colors=TXT2)
    fig.suptitle(f"Near-wall flow over the denticle lining, applied stress {tau:.2f} Pa "
                 f"(grey = graft/crowns; orange = reversed flow, if any)", color=TXT, fontsize=10, x=0.01, ha="left")
    fig.savefig(os.path.join(RES, "micro_section_tau1.png"), dpi=170, bbox_inches="tight")
    plt.close(fig)
    # WSS map on the textured wall, top view, mirrored across both symmetry planes
    w = wall.copy()
    w.points *= 1e6
    w.cell_data["WSS_rel"] = np.linalg.norm(RHO * np.asarray(wall.cell_data["wallShearStress"]), axis=1) / abs(tau)
    pieces = [w]
    for yc in (y0, y1):
        m = w.copy()
        m.points[:, 1] = 2e3 * yc - m.points[:, 1]
        pieces.append(m)
    m2 = w.copy()
    m2.points[:, 1] = 2e3 * y1 - (2e3 * y0 - m2.points[:, 1])
    pieces.append(m2)
    allw = pieces[0].merge(pieces[1:])
    pv.global_theme.background = "white"
    p = pv.Plotter(off_screen=True, window_size=(2200, 1000))
    p.add_mesh(allw, scalars="WSS_rel", cmap=seq_cmap(), clim=(0, 2.5), lighting=False,
               scalar_bar_args=dict(title="|WSS| / applied", color=TXT, fmt="%.1f", vertical=False,
                                    position_x=0.3, position_y=0.03, height=0.07, width=0.4))
    p.add_text(f"Wall shear on the denticle lining, top view, flow ->, applied {tau:.2f} Pa "
               "(4 rows x 2 crown widths, true scale)", font_size=10, color=TXT)
    cx = 0.5 * (xa + xb) + 40
    cy = 1e3 * y0 + 0.5 * 1e3 * (y1 - y0) - 25
    p.camera_position = [(cx, cy, 2500), (cx, cy, 0), (0, 1, 0)]
    p.camera.parallel_projection = True
    p.camera.parallel_scale = 150
    p.screenshot(os.path.join(RES, "micro_wss_map_tau1.png"))


def comparison_figure(M, comp, plt):
    fig, axs = plt.subplots(1, 3, figsize=(15, 3.8), gridspec_kw=dict(width_ratios=[1.4, 1, 1]))
    ax = axs[0]
    _style(ax)
    t = M["t"]
    for name, th in M["taus"].items():
        if name.startswith("limb R"):
            continue
        # region identity (neutral inks: blue/orange are reserved for denticle/smooth)
        c = "#3a3a3a" if name.startswith("main") else "#9a9a9a"
        lab = "main body" if name.startswith("main") else "each limb"
        ax.plot(t, th, color=c, lw=2)
        ax.text(t[np.argmax(th)] + 0.03, th.max(), lab, color=TXT2, fontsize=9, va="center")
    ax.axhline(0, color=TXT2, lw=0.8)
    ax.set_xlabel("Time in cycle (s)", color=TXT2, fontsize=9)
    ax.set_title("Smooth graft: along-flow wall shear stress (Pa)", color=TXT, fontsize=10, loc="left")
    names = [c["region"].split(" (")[0] for c in comp]
    x = np.arange(len(comp))
    for ax, (ks, kt, title, fmt) in zip(axs[1:], [
            ("smooth_TAWSS_Pa", "textured_TAWSS_mean_Pa", "Cycle-averaged |WSS| on the wall (Pa)", "{:.2f}"),
            ("smooth_lowTAWSS_area_pct", "textured_lowTAWSS_area_pct", "Wall area with TAWSS < 0.4 Pa (%)", "{:.0f}")]):
        _style(ax)
        ax.grid(axis="x", visible=False)
        bs = ax.bar(x - 0.19, [c[ks] for c in comp], 0.36, color=ORANGE, label="smooth wall")
        bt = ax.bar(x + 0.19, [c[kt] for c in comp], 0.36, color=BLUE, label="denticle wall")
        for b in list(bs) + list(bt):
            ax.text(b.get_x() + b.get_width() / 2, b.get_height(), fmt.format(b.get_height()),
                    ha="center", va="bottom", fontsize=8, color=TXT)
        ax.set_xticks(x, names, fontsize=8, color=TXT2)
        ax.set_title(title, color=TXT, fontsize=10, loc="left")
        ax.legend(frameon=False, fontsize=8, labelcolor=TXT)
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "comparison.png"), dpi=150)
    plt.close(fig)
