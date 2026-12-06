"""Figures for the DentiFlow results deck (pictures only; charts are native PowerPoint charts in build_deck.py).

Reads the repo's STL files, the medium-mesh LAD results, and the strut-shape parameters in
cfd/config/experiment.json. The mesh and velocity renders (mesh_*.png) come from the bare
stent's OpenFOAM case on its cloud machine and are copied into deck/figures/ as they are.

Run from the repo root:  python deck/make_figures.py  [--geometry-dir DIR]
--geometry-dir points at cfd/geometry_out/ STL files built with `python3 run.py --geometry-only`.
"""
import argparse, json, os, sys
import numpy as np, pandas as pd, trimesh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from PIL import Image

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CFD = os.path.join(ROOT, "cfd"); OUT = os.path.join(ROOT, "deck", "figures"); os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, CFD)
from pipeline.geometry import FairingParams  # the same profile functions the meshes were built from

INK, MUTE, GRID, BG = "#1D2330", "#6B7280", "#E3DFD6", "#F7F5F0"
RED, BLUE, STEEL = "#A8322D", "#2F5D8A", "#8C96A3"
plt.rcParams.update({"font.family": "Arial", "font.size": 13, "text.color": INK, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": MUTE})
DESIGNS = ["bare", "F1_rounded", "F2_faired", "H1_hybrid", "R2_big_round", "H2_round_bigfillet", "T2_long_taper"]
NAMES = {"bare": "Bare (square edges)", "F1_rounded": "F1: rounded edges", "F2_faired": "F2: tapered",
         "H1_hybrid": "H1: rounded + base fillet", "R2_big_round": "R2: big rounded edges",
         "H2_round_bigfillet": "H2: big rounded + big fillet", "T2_long_taper": "T2: long taper"}
LAD = os.path.join(CFD, "results", "3_lad_waveform", "platelet_comparison_medium_lad")


def shaded(ax, tm, color, light=(0.3, -0.5, 0.8), alpha=1.0):
    n = tm.face_normals; l = np.array(light) / np.linalg.norm(light)
    k = 0.35 + 0.65 * np.clip(n @ l, 0, 1)
    base = np.array(matplotlib.colors.to_rgb(color))
    cols = np.clip(base[None, :] * k[:, None] + 0.12 * (1 - k[:, None]), 0, 1)
    pc = Poly3DCollection(tm.vertices[tm.faces], facecolors=np.c_[cols, np.full(len(cols), alpha)], linewidths=0)
    ax.add_collection3d(pc)


def stent_full():
    tm = trimesh.load(os.path.join(ROOT, "cad", "original", "stent fr.stl"))
    tm.fix_normals() if not tm.is_winding_consistent else None
    v = tm.vertices; c = v.mean(0); tm.vertices = v - c
    fig = plt.figure(figsize=(10, 10)); ax = fig.add_subplot(111, projection="3d")
    shaded(ax, tm, "#B4BCC7", light=(0.2, -0.6, 0.9))
    e = tm.extents; ax.set_box_aspect(tuple(e), zoom=0.92); r = e / 2
    ax.set_xlim(-r[0], r[0]); ax.set_ylim(-r[1], r[1]); ax.set_zlim(-r[2], r[2])
    ax.view_init(elev=16, azim=-62); ax.set_axis_off()
    fig.subplots_adjust(0, 0, 1, 1); fig.savefig(os.path.join(OUT, "stent_full.png"), dpi=200, transparent=True)
    plt.close(fig); print("stent extents mm", np.round(e, 2), "faces", len(tm.faces))


def sector_views(gdir):
    """Close-up of one strut crossing in the simulated sector, bare vs F2 vs H2."""
    fig = plt.figure(figsize=(15, 5))
    for i, d in enumerate(["bare", "F2_faired", "H2_round_bigfillet"]):
        tm = trimesh.load(os.path.join(gdir, f"{d}.stl"))
        x0, x1, t0, t1 = 1.95, 3.05, np.radians(22), np.radians(58)  # one connector between the two rings
        sub = tm
        for o, n in [((x0, 0, 0), (1, 0, 0)), ((x1, 0, 0), (-1, 0, 0)),
                     ((0, 0, 0), (0, -np.sin(t0), np.cos(t0))), ((0, 0, 0), (0, np.sin(t1), -np.cos(t1)))]:
            sub = trimesh.intersections.slice_mesh_plane(sub, plane_normal=n, plane_origin=o)
        c = sub.triangles_center; r = np.hypot(c[:, 1], c[:, 2])
        sub = sub.submesh([np.where(r < 1.5915)[0]], append=True)  # drop what is buried in the artery wall
        ax = fig.add_subplot(1, 3, i + 1, projection="3d")
        shaded(ax, sub, "#9AA4B1", light=(0.1, -0.3, -1.0))
        v = sub.vertices; lo, hi = v.min(0), v.max(0); ax.set_box_aspect(tuple(hi - lo))
        ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1]); ax.set_zlim(lo[2], hi[2])
        ax.view_init(elev=-38, azim=-70); ax.set_axis_off(); ax.set_title(NAMES[d], fontsize=16, color=INK, y=0.98)
    fig.subplots_adjust(0, 0, 1, 0.93, wspace=0.02); fig.savefig(os.path.join(OUT, "sector_closeup.png"), dpi=170, transparent=True); plt.close(fig)


def profiles():
    """One strut cut across, from the same FairingParams the geometry used. Width 100 um, 100 um thick,
    sunk 10 um into the artery wall (so 90 um sticks into the blood)."""
    cfg = {d["name"]: d for d in json.load(open(os.path.join(CFD, "config", "experiment.json")))["designs"]}
    summ = pd.read_csv(os.path.join(CFD, "results", "3_lad_waveform", "new_designs_medium_lad", "summary.csv")).set_index("design")
    W, T, WALL = 0.101, 0.100, 0.010
    fig, axs = plt.subplots(2, 4, figsize=(15, 6.0), sharey=True)
    for ax, d in zip(axs.flat, DESIGNS):
        y = np.linspace(-0.08, W + 0.08, 1500); dist = np.minimum(y, W - y)
        if d == "bare":
            t = np.where((y >= 0) & (y <= W), T, 0.0)
        else:
            p = FairingParams(**cfg[d]["params"])
            t = np.where((y >= 0) & (y <= W), p.thickness(dist, T), 0.0)
            if p.fillet_um > 0:
                o = p.fillet_overlap_um / 1e3
                dout = np.where(y < W / 2, -y, y - W) + o  # distance outside the fillet's start line
                f = np.where(dout > 0, p.fillet_thickness(dout, WALL), 0.0)
                t = np.maximum(t, f)
        h = (t - WALL) * 1e3  # micrometres above the artery wall
        ax.fill_between((y - W / 2) * 1e3, 0, np.maximum(h, 0), color="#9AA4B1", lw=0)
        ax.plot((y - W / 2) * 1e3, np.maximum(h, 0), color=INK, lw=1.4)
        ax.axhline(0, color=RED, lw=1.5)
        ax.set_xlim(-130, 130); ax.set_ylim(-8, 100); ax.set_aspect("equal")
        mc = summ.loc[d, "metal_change_pct"]
        ax.set_title(NAMES[d].replace(": ", ":\n"), fontsize=16)
        ax.text(0, -58, "metal vs bare: " + ("same" if d == "bare" else f"{mc:+.0f}%").replace("-", "−"), ha="center", fontsize=14.5, color=MUTE)
        ax.set_xticks([-100, 0, 100]); ax.tick_params(labelsize=12)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    axs[1, 3].set_visible(False)
    for a_ in axs[:, 0]: a_.set_ylabel("height above\nartery wall (µm)", fontsize=13)
    fig.text(0.87, 0.25, "width across the strut (µm)\nred line = artery wall\nblood flows into the page", ha="center", fontsize=14, color=MUTE)
    fig.subplots_adjust(left=0.07, right=0.995, top=0.90, bottom=0.10, wspace=0.10, hspace=0.75)
    fig.savefig(os.path.join(OUT, "strut_profiles.png"), dpi=200, transparent=True); plt.close(fig)


def unroll(df):
    th = np.arctan2(df.z_mm, df.y_mm); return df.x_mm.values, (1.59 * th).values


def wss_maps(designs, fname, ncols):
    n = len(designs); nrows = int(np.ceil(n / ncols))
    fig, axs = plt.subplots(nrows, ncols, figsize=(4.6 * ncols, 4.3 * nrows + 0.6), squeeze=False)
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("w", ["#C9D3DE", "#2F5D8A"])
    for ax, d in zip(axs.flat, designs):
        s = pd.read_csv(os.path.join(LAD, d, "surface_tawss_osi_rrt.csv"))
        w = s[(s.surface == "arteryWall") & (s.x_mm > 1.0) & (s.x_mm < 4.0)]; st = s[s.surface == "stent"]
        x, c = unroll(w); tri = matplotlib.tri.Triangulation(x, c)
        P = np.c_[x, c][tri.triangles]; edge = np.max(np.linalg.norm(P - np.roll(P, 1, axis=1), axis=2), axis=1)
        tri.set_mask(edge > 0.12)  # no triangles across the holes under the struts
        v = np.clip(w.TAWSS_Pa.values, 0, 1.6)
        ax.tricontourf(tri, v, levels=np.r_[0.4, np.linspace(0.55, 1.6, 8)], cmap=cmap, extend="max")
        ax.tricontourf(tri, v, levels=[0, 0.4], colors=[RED])
        xs, cs = unroll(st); ax.scatter(xs, cs, color="#3A4150", s=1.4, lw=0, rasterized=True)
        ax.set_xlim(1.0, 4.0); ax.set_ylim(-0.55, 2.78); ax.set_aspect("equal")
        ax.set_title(NAMES[d], fontsize=17); ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
    for ax in list(axs.flat)[n:]: ax.set_visible(False)
    fig.subplots_adjust(0.005, 0.005, 0.995, 0.94, wspace=0.03, hspace=0.12)
    fig.savefig(os.path.join(OUT, fname), dpi=170, transparent=True); plt.close(fig)


def deposition(designs, fname):
    fig, axs = plt.subplots(1, len(designs), figsize=(4.6 * len(designs), 4.9))
    summ = pd.read_csv(os.path.join(CFD, "results", "3_lad_waveform", "new_designs_medium_lad", "summary.csv")).set_index("design")
    for ax, d in zip(axs, designs):
        s = pd.read_csv(os.path.join(LAD, d, "surface_tawss_osi_rrt.csv")); st = s[s.surface == "stent"]
        xs, cs = unroll(st); ax.scatter(xs, cs, color="#D5D9DF", s=1.0, lw=0, rasterized=True)
        a = pd.read_csv(os.path.join(LAD, d, "adhered_platelets.csv"))
        xa, ca = unroll(a); ax.scatter(xa, ca, color=RED, s=5, lw=0, alpha=0.8)
        ax.set_xlim(1.15, 3.85); ax.set_ylim(-0.6, 2.7); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
        ax.set_title(f"{NAMES[d]}\n{summ.loc[d, 'adhered_mean']:,.0f} platelets stuck (average of 5 runs)", fontsize=13.5)
    fig.subplots_adjust(0.01, 0.07, 0.99, 0.86, wspace=0.04)
    fig.text(0.5, 0.015, "Stent unrolled flat (grey), blood flowing left to right.  Each red dot is one simulated parcel of about 33 platelets (run 1 of 5).",
             ha="center", fontsize=12, color=MUTE)
    fig.savefig(os.path.join(OUT, fname), dpi=170, transparent=True); plt.close(fig)


def flow_crops():
    """Near-wall velocity panel (bottom row) of each design's peak-flow frame, cropped to the plot area."""
    for d in ["bare", "F2_faired", "H2_round_bigfillet"]:
        im = Image.open(os.path.join(LAD, d, "frame_peak_flow.png")).convert("RGB")
        im.crop((131, 438, 908, 640)).save(os.path.join(OUT, f"flow_nearwall_{d}.png"))
    im = Image.open(os.path.join(LAD, "bare", "frame_peak_flow.png")).convert("RGB")
    im.crop((915, 436, 935, 641)).save(os.path.join(OUT, "flow_nearwall_colorbar.png"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--geometry-dir", default=os.path.join(CFD, "geometry_out")); a = ap.parse_args()
    stent_full(); sector_views(a.geometry_dir); profiles()
    wss_maps(["bare", "F2_faired", "H2_round_bigfillet"], "wss_maps_3.png", 3)
    wss_maps(DESIGNS, "wss_maps_all.png", 4)
    deposition(["bare", "F2_faired", "H2_round_bigfillet"], "deposition_3.png")
    flow_crops(); print("figures in", OUT)
