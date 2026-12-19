"""Poster figures for the DentiFlow ISEF poster. Every number is read from the repository's result files.

Run: /workspace/venv/bin/python make_figs.py [names...]
Repo checkout: /workspace/stent (branch blob/steps-1-2-2026-12-14); run branches are read with `git show`.
"""
import glob, io, json, os, subprocess, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri
from matplotlib import font_manager
from scipy import stats

REPO = "/workspace/stent"; CFD = f"{REPO}/cfd"; OUT = "/workspace/poster/figs"
os.makedirs(OUT, exist_ok=True)
for f in glob.glob("/workspace/poster/fonts/*-[0-9]*.ttf"):
    font_manager.fontManager.addfont(f)

INK, MUTE, GRID, PAPER = "#17212B", "#5E6A78", "#E4E1DA", "#FFFFFF"
BARE, R2C, OPT, RED, AMBER, LIGHT = "#8C939D", "#7BAAD0", "#0B4F8A", "#B42318", "#B86E00", "#C9D6E3"
plt.rcParams.update({
    "font.family": "Source Sans 3", "font.size": 21, "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": "#9AA3AD", "axes.linewidth": 1.2,
    "xtick.major.width": 1.2, "ytick.major.width": 1.2, "axes.titleweight": 600, "axes.labelweight": 400,
    "svg.fonttype": "none", "axes.unicode_minus": False,
})
DPI = 288  # 3 x the poster's 96 px per inch: figsize is given in poster inches


def fig(w_px, h_px):
    return plt.figure(figsize=(w_px / 96, h_px / 96))


def save(f, name):
    f.savefig(f"{OUT}/{name}.png", dpi=DPI, transparent=False, facecolor=PAPER)
    plt.close(f); print("wrote", name)


def git_show(branch, path):
    try:
        return subprocess.run(["git", "-C", REPO, "show", f"origin/{branch}:{path}"], capture_output=True, check=True).stdout
    except subprocess.CalledProcessError:
        return None


def minus(s):
    return s.replace("-", "−")


def pct_ci(mA, sA, nA, mB, sB, nB):
    """Percent difference of A from B with a Welch 95% confidence interval."""
    se = np.sqrt(sA ** 2 / nA + sB ** 2 / nB)
    df = se ** 4 / ((sA ** 2 / nA) ** 2 / (nA - 1) + (sB ** 2 / nB) ** 2 / (nB - 1))
    t = stats.t.ppf(0.975, df)
    d = mA - mB
    return 100 * d / mB, 100 * (d - t * se) / mB, 100 * (d + t * se) / mB


# ---------------------------------------------------------------------------------------------
def stent_hero():
    import trimesh
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    tm = trimesh.load(f"{REPO}/cad/original/stent fr.stl")
    tm.vertices = tm.vertices - tm.vertices.mean(0)
    n = tm.face_normals; l = np.array([0.25, -0.55, 0.85]); l = l / np.linalg.norm(l)
    k = 0.30 + 0.70 * np.clip(n @ l, 0, 1)
    base = np.array(matplotlib.colors.to_rgb("#AEB8C4"))
    cols = np.clip(base[None, :] * k[:, None] + 0.10 * (1 - k[:, None]), 0, 1)
    f = plt.figure(figsize=(16, 6)); ax = f.add_subplot(111, projection="3d")
    ax.add_collection3d(Poly3DCollection(tm.vertices[tm.faces], facecolors=cols, linewidths=0))
    e = tm.extents; ax.set_box_aspect(tuple(e), zoom=1.55); r = e / 2
    ax.set_xlim(-r[0], r[0]); ax.set_ylim(-r[1], r[1]); ax.set_zlim(-r[2], r[2])
    # the stent axis is the longest extent; look at it from the side, slightly above
    ax.view_init(elev=14, azim=-75 if np.argmax(e) == 0 else 15); ax.set_axis_off()
    f.subplots_adjust(0, 0, 1, 1)
    buf = io.BytesIO(); f.savefig(buf, dpi=520, transparent=True); plt.close(f)
    from PIL import Image
    im = Image.open(buf); bb = im.getbbox(); im = im.crop(bb)
    im.save(f"{OUT}/stent_hero.png"); print("wrote stent_hero", im.size, "extents", np.round(e, 2))


# ---------------------------------------------------------------------------------------------
def strut_profiles():
    """Cross-sections from the same profile function the meshes used (pipeline.geometry.FairingParams)."""
    sys.path.insert(0, CFD)
    from pipeline.geometry import FairingParams
    T, WALL = 0.100, 0.010
    rows = [("bare", "Bare", "square corners", 100.0, None, BARE),
            ("R2", "R2", "45 µm shoulders", 100.0, 45.0, R2C),
            ("O3b_02", "O3b_02", "48.6 µm shoulders", 115.4, 48.6, OPT)]
    f = fig(780, 360)
    for i, (key, title, sub, w_um, r_um, col) in enumerate(rows):
        cx = (i + 0.5) / 3
        ax = f.add_axes([i / 3 + 0.01, 0.17, 1 / 3 - 0.02, 0.52])
        W = w_um / 1e3
        y = np.linspace(-0.0002, W + 0.0002, 3000); dist = np.minimum(y, W - y)
        if r_um is None:
            t = np.where((y >= 0) & (y <= W), T, 0.0)
        else:
            p = FairingParams(style="round", radius_um=r_um, width_um=w_um)
            t = np.where((y >= 0) & (y <= W), p.thickness(dist, T), 0.0)
        h = np.maximum((t - WALL) * 1e3, 0)
        x = (y - W / 2) * 1e3
        ax.fill_between(x, 0, h, color=col, lw=0)
        ax.plot(x, h, color=INK, lw=1.4)
        ax.axhspan(-12, 0, color="#EBD3CF", lw=0); ax.axhline(0, color=RED, lw=2)
        ax.set_xlim(-72, 72); ax.set_ylim(-12, 95); ax.set_aspect("equal"); ax.axis("off")
        f.text(cx, 0.90, title, ha="center", fontsize=23, weight=700, color=OPT if key == "O3b_02" else INK)
        f.text(cx, 0.78, sub, ha="center", fontsize=18, color=MUTE)
        f.text(cx, 0.04, f"{w_um:g} µm wide", ha="center", fontsize=18, color=INK)
    save(f, "strut_profiles")


# ---------------------------------------------------------------------------------------------
STRUCT = {  # crush resistance (crown unit, kPa) and crimp result, from 4_structural/strength, crimp_expand, round3 README
    "R2_big_round": (73.0, True), "F2_faired": (17.3, True), "F1_rounded": (85.4, True),
    "O3b_02": (97.0, True), "O3b_01": (93.0, True), "O3_24": (95.8, True),
    "H2_round_bigfillet": (233.0, False), "H1_hybrid": (163.4, False), "O1_17": (266.0, False),
}
LABEL = {"R2_big_round": "R2  big rounded shoulders", "F2_faired": "F2  tapered sides", "F1_rounded": "F1  small rounded edges",
         "O3b_02": "O3b_02  rounded, 115 µm wide", "O3b_01": "O3b_01  rounded, 119 µm, short taper",
         "O3_24": "O3_24  rounded, 119 µm, taper", "H2_round_bigfillet": "H2  rounded + base fillet",
         "H1_hybrid": "H1  small rounded + base fillet", "O1_17": "O1_17  fillet + taper"}


def platelet_bars():
    s = pd.read_csv(f"{CFD}/results/3_lad_waveform/fixed_model_medium/platelet_summary.csv").set_index("design")
    # O3b_02 has 10 rest-flow runs after Run B (sensitivity/summary.csv on blob/o3b02-sensitivity-2026-12-16)
    rb = pd.read_csv(io.BytesIO(git_show("blob/o3b02-sensitivity-2026-12-16", "cfd/results/3_lad_waveform/sensitivity/summary.csv")))
    r10 = rb[(rb.variant == "baseline") & (rb.design == "O3b_02")].iloc[0]
    s.loc["O3b_02", ["adhered_mean", "adhered_sd", "seeds"]] = [r10.adhered_mean, r10.adhered_sd, r10.seeds]
    b = s.loc["bare"]
    rows = []
    for d in STRUCT:
        r = s.loc[d]
        p, lo, hi = pct_ci(r.adhered_mean, r.adhered_sd, r.seeds, b.adhered_mean, b.adhered_sd, b.seeds)
        crush, crimp = STRUCT[d]
        status = "pass" if (crimp and crush >= 92.7) else ("weak" if crimp else "collide")
        rows.append((d, p, lo, hi, status, int(r.seeds)))
    rows.sort(key=lambda r: r[1])
    f = fig(1720, 720)
    ax = f.add_axes([0.335, 0.15, 0.44, 0.78])
    f.text(0.785, 0.965, "Structural tests", fontsize=19, weight=700, color=INK, va="center")
    f.text(0.325, 0.965, "Design", fontsize=19, weight=700, color=INK, va="center", ha="right")
    col = {"pass": OPT, "weak": R2C, "collide": "#C4C9CF"}
    ax.set_xlim(-28, 0.5); ax.set_ylim(-0.6, len(rows) - 0.4)
    for i, (d, p, lo, hi, st, n) in enumerate(rows):
        yy = len(rows) - 1 - i
        ax.barh(yy, p, color=col[st], height=0.66, hatch="//" if st == "collide" else None, edgecolor="white" if st == "collide" else col[st], lw=0)
        ax.plot([lo, hi], [yy, yy], color=INK, lw=1.6); ax.plot([lo, lo], [yy - .15, yy + .15], color=INK, lw=1.6); ax.plot([hi, hi], [yy - .15, yy + .15], color=INK, lw=1.6)
        ax.text(lo - 0.6, yy, minus(f"{p:.1f}%"), va="center", ha="right", fontsize=22, weight=700 if st == "pass" else 400, color=INK)
        f.text(0.325, ax.transData.transform((0, yy))[1] / f.dpi / f.get_figheight(), LABEL[d], ha="right", va="center", fontsize=21,
               weight=700 if d == "O3b_02" else 400, color=OPT if d == "O3b_02" else INK, transform=f.transFigure)
        verdict = {"pass": "passes both", "weak": f"too weak ({STRUCT[d][0]:.0f} kPa)", "collide": "collides when crimped"}[st]
        f.text(0.785, ax.transData.transform((0, yy))[1] / f.dpi / f.get_figheight(), verdict, ha="left", va="center", fontsize=19,
               color=OPT if st == "pass" else MUTE, transform=f.transFigure)
    ax.axvline(0, color=INK, lw=1.4)
    ax.set_xlim(-28, 0.5); ax.set_ylim(-0.6, len(rows) - 0.4); ax.set_yticks([])
    ax.set_xticks([-25, -20, -15, -10, -5, 0]); ax.set_xticklabels([minus(f"{v}%") if v else "0" for v in [-25, -20, -15, -10, -5, 0]])
    ax.xaxis.grid(True, color=GRID, lw=1); ax.set_axisbelow(True)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    ax.set_xlabel("Platelets stuck to the stent, change from bare (95% confidence interval)", fontsize=21)
    # the drawn order is fixed now; recompute label positions after layout
    save(f, "platelet_bars")
    return rows


# ---------------------------------------------------------------------------------------------
def tradeoff():
    sc = []
    for p in glob.glob(f"{CFD}/opt/results/round3/screen/*.json"):
        d = json.load(open(p)); sc.append((d["name"], d["lowshear_wall_plus_strut_mm2"], d["crush_kPa"], d["metal_change_pct"]))
    full = []
    for p in glob.glob(f"{CFD}/opt/results/round3/full/O3*.json"):
        if p.endswith("_flow.json"): continue
        d = json.load(open(p)); full.append((d["name"], d["lowshear_wall_plus_strut_mm2"], d["crush_kPa"], d["metal_change_pct"]))
    f = fig(1720, 660)
    ax = f.add_axes([0.085, 0.16, 0.62, 0.81])
    ax.axhspan(92.7, 140, color="#EAF1F8", lw=0, zorder=0)
    ax.axhline(92.7, color=OPT, lw=1.6, ls=(0, (5, 4)), zorder=1)
    ax.text(3.47, 94.6, "as strong as bare (92.7 kPa)", ha="right", fontsize=19, color=OPT)
    for n, x, y, m in sc:
        if n in ("bare", "R2_big_round"): continue
        ok = y >= 92.7 and m <= 10
        ax.scatter(x, y, s=150, color="white", edgecolor=OPT if ok else "#A3ABB4", lw=2.2, zorder=3)
    for n, x, y, m in full:
        ax.scatter(x, y, s=260, marker="D", color=OPT if n == "O3b_02" else "#5F86AD", edgecolor="white", lw=1.4, zorder=4)
    ax.scatter(3.37, 92.7, s=360, color=BARE, edgecolor="white", lw=1.5, zorder=5)
    ax.scatter(2.78, 73.0, s=360, color=R2C, edgecolor="white", lw=1.5, zorder=5)
    ax.annotate("Bare", (3.37, 92.7), xytext=(3.30, 80), fontsize=22, weight=700, color=INK, arrowprops=dict(arrowstyle="-", color=MUTE, lw=1.2))
    ax.annotate("R2", (2.78, 73.0), xytext=(2.86, 62), fontsize=22, weight=700, color=INK, arrowprops=dict(arrowstyle="-", color=MUTE, lw=1.2))
    o = [r for r in full if r[0] == "O3b_02"][0]
    ax.annotate("O3b_02", (o[1], o[2]), xytext=(2.30, 118), fontsize=22, weight=700, color=OPT, arrowprops=dict(arrowstyle="-", color=OPT, lw=1.4))
    ax.text(2.25, 19, "long side tapers: less slow flow, but weak", fontsize=19, color=MUTE)
    ax.set_xlim(1.95, 3.5); ax.set_ylim(15, 135)
    ax.set_xlabel("Slow-flow area, wall + strut (mm²)   ← better", fontsize=21)
    ax.set_ylabel("Crush resistance (kPa)   better →", fontsize=21)
    ax.grid(True, color=GRID, lw=1); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    # legend
    lx = 0.74
    items = [("o", "white", "#A3ABB4", "Screened shape, fails a limit"), ("o", "white", OPT, "Screened shape, meets crush\nand metal limits"),
             ("D", "#5F86AD", "white", "Full evaluation\n(medium mesh, 5 platelet runs)"), ("D", OPT, "white", "Chosen design O3b_02")]
    for i, (mk, fc, ec, t) in enumerate(items):
        yy = 0.88 - i * 0.15
        f.lines.append(matplotlib.lines.Line2D([lx], [yy], marker=mk, markersize=15 if mk == "o" else 14, markerfacecolor=fc, markeredgecolor=ec, markeredgewidth=2.2, transform=f.transFigure, ls=""))
        f.text(lx + 0.022, yy, t, va="center", fontsize=19, color=INK, linespacing=1.15)
    f.text(lx, 0.04, "Screen: steady flow, coarse mesh\nand coarse crown test (27 shapes).\nMetal limit: at most +10% vs bare.", fontsize=19, color=MUTE, va="bottom", linespacing=1.25)
    save(f, "tradeoff")


# ---------------------------------------------------------------------------------------------
def tawss_maps(designs=(("bare", "Bare strut"), ("R2_big_round", "R2: rounded shoulders"))):
    LAD = f"{CFD}/results/3_lad_waveform/platelet_comparison_medium_lad"
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("w", ["#D9E3EC", "#0B4F8A"])
    n = len(designs)
    f = fig(1700, 520)
    summ = pd.read_csv(f"{CFD}/results/3_lad_waveform/fixed_model_medium/flow_summary.csv").set_index("design")
    for i, (d, name) in enumerate(designs):
        ax = f.add_axes([0.005 + i * (0.86 / n), 0.02, 0.86 / n - 0.01, 0.80])
        s = pd.read_csv(f"{LAD}/{d}/surface_tawss_osi_rrt.csv")
        w = s[(s.surface == "arteryWall") & (s.x_mm > 1.0) & (s.x_mm < 4.0)]; st = s[s.surface == "stent"]
        th = np.arctan2(w.z_mm, w.y_mm); x, c = w.x_mm.values, (1.59 * th).values
        tri = matplotlib.tri.Triangulation(x, c)
        P = np.c_[x, c][tri.triangles]; edge = np.max(np.linalg.norm(P - np.roll(P, 1, axis=1), axis=2), axis=1)
        tri.set_mask(edge > 0.12)
        v = np.clip(w.TAWSS_Pa.values, 0, 1.6)
        ax.tricontourf(tri, v, levels=np.r_[0.4, np.linspace(0.55, 1.6, 8)], cmap=cmap, extend="max")
        ax.tricontourf(tri, v, levels=[0, 0.4], colors=[RED])
        ths = np.arctan2(st.z_mm, st.y_mm); ax.scatter(st.x_mm, 1.59 * ths, color="#2B3440", s=0.9, lw=0, rasterized=True)
        ax.set_xlim(1.0, 4.0); ax.set_ylim(-0.55, 2.78); ax.set_aspect("equal"); ax.axis("off")
        sfa = summ.loc[d, "slow_flow_area_mm2"]
        f.text(0.005 + i * (0.86 / n) + (0.86 / n - 0.01) / 2, 0.90, f"{name}", ha="center", fontsize=24, weight=700)
        f.text(0.005 + i * (0.86 / n) + (0.86 / n - 0.01) / 2, 0.835, f"slow-flow area {sfa:.2f} mm²", ha="center", fontsize=20, color=MUTE)
    # key
    kx = 0.885
    f.patches.append(matplotlib.patches.Rectangle((kx, 0.62), 0.02, 0.07, color=RED, transform=f.transFigure))
    f.text(kx + 0.03, 0.655, "below 0.4 Pa\n(slow flow)", va="center", fontsize=18, linespacing=1.1)
    f.patches.append(matplotlib.patches.Rectangle((kx, 0.44), 0.02, 0.07, color="#6F93B8", transform=f.transFigure))
    f.text(kx + 0.03, 0.475, "healthy\nwall shear", va="center", fontsize=18, linespacing=1.1)
    f.patches.append(matplotlib.patches.Rectangle((kx, 0.28), 0.02, 0.07, color="#2B3440", transform=f.transFigure))
    f.text(kx + 0.03, 0.315, "strut", va="center", fontsize=18)
    f.text(kx, 0.10, "flow →", fontsize=20, color=MUTE)
    save(f, "tawss_maps")


# ---------------------------------------------------------------------------------------------
def deposition():
    base = f"{CFD}/results/3_lad_waveform/fixed_model_medium"
    s = pd.read_csv(f"{base}/platelet_summary.csv").set_index("design")
    f = fig(1700, 470)
    for i, (d, name) in enumerate([("bare", "Bare strut"), ("O3b_02", "O3b_02")]):
        ax = f.add_axes([0.01 + i * 0.5, 0.02, 0.48, 0.78])
        a = pd.read_csv(f"{base}/{d}/seed1/adhered_platelets.csv")
        th = np.arctan2(a.z_mm, a.y_mm)
        lum = a.site == "stent_luminal"
        ax.scatter(a.x_mm[~lum], 1.59 * th[~lum], s=3.2, color="#7E8792", lw=0, rasterized=True)
        ax.scatter(a.x_mm[lum], 1.59 * th[lum], s=3.2, color=RED, lw=0, rasterized=True)
        ax.set_xlim(1.2, 3.85); ax.set_ylim(-0.6, 2.7); ax.set_aspect("equal"); ax.axis("off")
        f.text(0.01 + i * 0.5 + 0.24, 0.90, f"{name}: {s.loc[d,'adhered_mean']:,.0f} ± {s.loc[d,'adhered_sd']:,.0f} platelets", ha="center", fontsize=23, weight=700)
    save(f, "deposition")


def maps4():
    LAD = f"{CFD}/results/3_lad_waveform/platelet_comparison_medium_lad"
    base = f"{CFD}/results/3_lad_waveform/fixed_model_medium"
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("w", ["#D9E3EC", "#0B4F8A"])
    summ = pd.read_csv(f"{CFD}/results/3_lad_waveform/fixed_model_medium/flow_summary.csv").set_index("design")
    ps = pd.read_csv(f"{base}/platelet_summary.csv").set_index("design")
    f = fig(1720, 560)
    W = 0.235; X = [0.0, 0.245, 0.52, 0.765]
    panels = [("tawss", "bare", "Bare"), ("tawss", "R2_big_round", "R2"), ("plt", "bare", "Bare"), ("plt", "O3b_02", "O3b_02")]
    for x0, (kind, d, name) in zip(X, panels):
        ax = f.add_axes([x0, 0.02, W, 0.76])
        if kind == "tawss":
            s_ = pd.read_csv(f"{LAD}/{d}/surface_tawss_osi_rrt.csv")
            w = s_[(s_.surface == "arteryWall") & (s_.x_mm > 1.0) & (s_.x_mm < 4.0)]; st = s_[s_.surface == "stent"]
            th = np.arctan2(w.z_mm, w.y_mm); x, c = w.x_mm.values, (1.59 * th).values
            tri = matplotlib.tri.Triangulation(x, c)
            P = np.c_[x, c][tri.triangles]; edge = np.max(np.linalg.norm(P - np.roll(P, 1, axis=1), axis=2), axis=1)
            tri.set_mask(edge > 0.12)
            v = np.clip(w.TAWSS_Pa.values, 0, 1.6)
            ax.tricontourf(tri, v, levels=np.r_[0.4, np.linspace(0.55, 1.6, 8)], cmap=cmap, extend="max")
            ax.tricontourf(tri, v, levels=[0, 0.4], colors=[RED])
            ths = np.arctan2(st.z_mm, st.y_mm); ax.scatter(st.x_mm, 1.59 * ths, color="#2B3440", s=0.9, lw=0, rasterized=True)
            sub = f"slow-flow area {summ.loc[d, 'slow_flow_area_mm2']:.2f} mm²"
        else:
            a = pd.concat([pd.read_csv(f"{base}/{d}/seed{k}/adhered_platelets.csv") for k in range(1, 6)])
            th = np.arctan2(a.z_mm, a.y_mm)
            ax.scatter(a.x_mm, 1.59 * th, s=1.6, color="#7A1F17", lw=0, alpha=0.85, rasterized=True)
            sub = f"{ps.loc[d, 'adhered_mean']:,.0f} ± {ps.loc[d, 'adhered_sd']:,.0f} platelets"
        ax.set_xlim(1.25, 3.75); ax.set_ylim(-0.45, 2.7); ax.set_aspect("equal"); ax.axis("off")
        f.text(x0 + W / 2, 0.905, name, ha="center", fontsize=24, weight=700, color=OPT if d == "O3b_02" else INK)
        f.text(x0 + W / 2, 0.835, sub, ha="center", fontsize=19.5, color=MUTE)
    f.lines.append(matplotlib.lines.Line2D([0.5075, 0.5075], [0.06, 0.96], color=GRID, lw=2, transform=f.transFigure))
    save(f, "maps4")


def maps2():
    LAD = f"{CFD}/results/3_lad_waveform/platelet_comparison_medium_lad"
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("w", ["#D9E3EC", "#0B4F8A"])
    summ = pd.read_csv(f"{CFD}/results/3_lad_waveform/fixed_model_medium/flow_summary.csv").set_index("design")
    f = fig(820, 600)
    for i, (d, name) in enumerate([("bare", "Bare"), ("R2_big_round", "R2")]):
        x0 = i * 0.5 + 0.01
        ax = f.add_axes([x0, 0.02, 0.48, 0.78])
        s_ = pd.read_csv(f"{LAD}/{d}/surface_tawss_osi_rrt.csv")
        w = s_[(s_.surface == "arteryWall") & (s_.x_mm > 1.0) & (s_.x_mm < 4.0)]; st = s_[s_.surface == "stent"]
        th = np.arctan2(w.z_mm, w.y_mm); x, c = w.x_mm.values, (1.59 * th).values
        tri = matplotlib.tri.Triangulation(x, c)
        P = np.c_[x, c][tri.triangles]; edge = np.max(np.linalg.norm(P - np.roll(P, 1, axis=1), axis=2), axis=1)
        tri.set_mask(edge > 0.12)
        v = np.clip(w.TAWSS_Pa.values, 0, 1.6)
        ax.tricontourf(tri, v, levels=np.r_[0.4, np.linspace(0.55, 1.6, 8)], cmap=cmap, extend="max")
        ax.tricontourf(tri, v, levels=[0, 0.4], colors=[RED])
        ths = np.arctan2(st.z_mm, st.y_mm); ax.scatter(st.x_mm, 1.59 * ths, color="#2B3440", s=0.7, lw=0, rasterized=True)
        ax.set_xlim(1.25, 3.75); ax.set_ylim(-0.45, 2.7); ax.set_aspect("equal"); ax.axis("off")
        f.text(x0 + 0.24, 0.905, name, ha="center", fontsize=23, weight=700)
        f.text(x0 + 0.24, 0.835, f"slow-flow area {summ.loc[d, 'slow_flow_area_mm2']:.2f} mm²", ha="center", fontsize=18, color=MUTE)
    save(f, "maps2")


def crush():
    """Crush resistance at 10% squeeze: standard crown unit (4_structural/strength, round3 full) and whole ring (ring_contact)."""
    rc = pd.read_csv(f"{CFD}/results/4_structural/ring_contact/summary.csv").set_index("design")
    unit_std = {"bare": 92.7, "R2_big_round": 73.0, "O3b_02": 97.0}
    names = {"bare": "Bare", "R2_big_round": "R2", "O3b_02": "O3b_02"}
    cols = {"bare": BARE, "R2_big_round": R2C, "O3b_02": OPT}
    f = fig(860, 600)
    ax = f.add_axes([0.13, 0.13, 0.85, 0.84])
    ds = list(unit_std)
    for i, d in enumerate(ds):
        for j, (val, lab) in enumerate([(unit_std[d], "crown unit"), (rc.loc[d, "ring_crush_10pct_kPa"], "whole ring")]):
            xx = i + (j - 0.5) * 0.38
            ax.bar(xx, val, width=0.34, color=cols[d], alpha=1.0 if j == 1 else 0.55, lw=0)
            ax.text(xx, val + 2.5, f"{val:.1f}", ha="center", fontsize=19, weight=700 if d == "O3b_02" else 400)
            ax.text(xx, 6, "unit" if j == 0 else "ring", ha="center", fontsize=19, color="white" if (d == "O3b_02" or j == 1) else INK)
    ax.axhline(92.7, color=INK, lw=1.2, ls=(0, (4, 4)))
    ax.set_xticks(range(len(ds))); ax.set_xticklabels([names[d] for d in ds], fontsize=21)
    for t, d in zip(ax.get_xticklabels(), ds):
        if d == "O3b_02": t.set_color(OPT); t.set_fontweight(700)
    ax.set_ylim(0, 155); ax.set_ylabel("Crush resistance (kPa)")
    ax.yaxis.grid(True, color=GRID); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    save(f, "crush")


VARIANTS = [("baseline", "Baseline"), ("hyperemia", "Hyperemia (3x flow)"), ("newtonian", "Newtonian blood"),
            ("embed25", "Strut 25 µm into wall"), ("embed50", "Strut 50 µm into wall"), ("kinetics_x0.5", "Adhesion rates x0.5"),
            ("kinetics_x2", "Adhesion rates x2"), ("actradius_5", "Activation radius 5 µm"), ("actradius_20", "Activation radius 20 µm"),
            ("ito_drift", "Diffusion drift term")]


def forest(o3=None):
    if o3 is None and os.path.exists("/workspace/poster/runb.json"):
        o3 = {k: tuple(v) for k, v in json.load(open("/workspace/poster/runb.json")).items()}
    """R2 (and O3b_02 where given: {variant: (mean, sd, n, bare_mean, bare_sd, bare_n)}) vs bare in each sensitivity variant."""
    sm = pd.read_csv(f"{CFD}/results/3_lad_waveform/sensitivity/summary.csv")
    f = fig(780, 500)
    ax = f.add_axes([0.40, 0.16, 0.57, 0.83])
    n = len(VARIANTS)
    ax.set_ylim(-0.7, n - 0.3); ax.set_xlim(-42, 0.5)
    for i, (v, lab) in enumerate(VARIANTS):
        yy = n - 1 - i
        g = sm[sm.variant == v].set_index("design")
        b, r = g.loc["bare"], g.loc["R2_big_round"]
        p, lo, hi = pct_ci(r.adhered_mean, r.adhered_sd, r.seeds, b.adhered_mean, b.adhered_sd, b.seeds)
        dy = 0.17 if o3 else 0
        ax.plot([lo, hi], [yy + dy] * 2, color=R2C, lw=2.4); ax.scatter(p, yy + dy, s=110, color=R2C, zorder=3)
        if o3 and v in o3:
            m, sd, k, bm, bsd, bk = o3[v]
            p2, lo2, hi2 = pct_ci(m, sd, k, bm, bsd, bk)
            ax.plot([lo2, hi2], [yy - dy] * 2, color=OPT, lw=2.4); ax.scatter(p2, yy - dy, s=120, marker="D", color=OPT, zorder=3)
        f.text(0.385, ax.transData.transform((0, yy))[1] / f.dpi / f.get_figheight(), lab, ha="right", va="center", fontsize=18.5, transform=f.transFigure)
        if i % 2 == 0: ax.axhspan(yy - 0.5, yy + 0.5, color="#F4F2EE", lw=0, zorder=0)
    ax.axvline(0, color=INK, lw=1.3)
    ax.set_yticks([]); ax.set_xticks([-40, -30, -20, -10, 0]); ax.set_xticklabels(["−40%", "−30%", "−20%", "−10%", "0"], fontsize=18)
    ax.set_xlabel("Platelets vs bare (95% confidence interval)", fontsize=18)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    save(f, "forest")


TOL = [("O3b_02", "As designed", "passes"), ("O3t_s38", "Shoulder 38.6 (−10)", "balloon pressure"), ("O3t_s58", "Shoulder 58.6 (+10)", "crush"),
       ("O3t_w110", "Width 110.4 (−5)", "crush"), ("O3t_w120", "Width 120.4 (+5)", "metal, crimp, balloon"),
       ("O3t_s38w110", "Width −5, shoulder −10", "passes"), ("O3t_s58w120", "Width +5, shoulder +10", "crimp strain")]


def tolerance():
    """Run C tolerance check: cfd/opt/results/round3/tolerance/summary.csv on blob/structural-closeout-2026-12-16 (48bfd54)."""
    t = pd.read_csv(io.BytesIO(git_show("blob/structural-closeout-2026-12-16", "cfd/opt/results/round3/tolerance/summary.csv"))).set_index("design")
    bare = t.loc["bare", "crush_screen_kPa"]
    f = fig(780, 430)
    ax = f.add_axes([0.32, 0.21, 0.25, 0.69])
    n = len(TOL); ax.set_ylim(-0.6, n - 0.4); ax.set_xlim(85, 111)
    ax.axvline(bare, color=INK, lw=1.4, ls=(0, (4, 3)))
    f.text(0.655, 0.95, "kPa", fontsize=18, weight=700, color=INK, va="center", ha="right")
    f.text(0.70, 0.95, "Fails", fontsize=18, weight=700, color=INK, va="center")
    f.text(ax.transData.transform((bare, 0))[0] / f.dpi / f.get_figwidth(), 0.95, f"bare {bare:.1f}", fontsize=17, color=INK, va="center", ha="center")
    for i, (d, lab, fails) in enumerate(TOL):
        c = t.loc[d, "crush_screen_kPa"]; ok = t.loc[d, "fails"] == "none"
        yy = n - 1 - i
        col = OPT if ok else RED
        ax.plot([bare, c], [yy, yy], color=col, lw=2.2, alpha=0.45)
        ax.scatter(c, yy, s=130, color=col, marker="D" if i == 0 else "o", zorder=3)
        ymid = ax.transData.transform((0, yy))[1] / f.dpi / f.get_figheight()
        f.text(0.305, ymid, lab, ha="right", va="center", fontsize=17.5, weight=700 if i == 0 else 400, transform=f.transFigure)
        f.text(0.655, ymid, f"{c:.1f}", ha="right", va="center", fontsize=17.5, weight=700, color=col, transform=f.transFigure)
        f.text(0.70, ymid, "none" if ok else fails, ha="left", va="center", fontsize=17.5, color=OPT if ok else RED, transform=f.transFigure)
    ax.set_yticks([]); ax.set_xticks([90, 100, 110]); ax.tick_params(labelsize=17)
    ax.set_xlabel("Crush, screening test", fontsize=17.5)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    save(f, "tolerance")


def mesh():
    """Design vs bare on coarse (10 um), medium (7.5 um) and fine5 (5 um) meshes: Run A, mesh_convergence/gci.csv."""
    raw = git_show("blob/gci-5um-2026-12-16", "cfd/results/3_lad_waveform/mesh_convergence/gci.csv")
    g = pd.read_csv(io.BytesIO(raw))
    sizes = {"coarse": 10, "medium": 7.5, "fine": 5}
    f = fig(780, 350)
    panels = [("platelet_ratio_vs_bare", "Platelets vs bare"), ("slow_flow_area_mm2", "Slow-flow area vs bare")]
    for k, (q, title) in enumerate(panels):
        ax = f.add_axes([0.12 + k * 0.47, 0.24, 0.38, 0.60])
        for d, col, mk in (("R2_big_round", R2C, "o"), ("O3b_02", OPT, "D")):
            if q == "platelet_ratio_vs_bare":
                r = g[(g.design == d) & (g.quantity == q)].iloc[0]
                ys = [100 * (r[f"phi_{m}"] - 1) for m in ("coarse", "medium", "fine")]
                es = [100 * 1.96 * r[f"sem_{m if m != 'fine' else 'fine5'}"] for m in ("coarse", "medium", "fine")]
            else:
                r = g[(g.design == d) & (g.quantity == q)].iloc[0]; b = g[(g.design == "bare") & (g.quantity == q)].iloc[0]
                ys = [100 * (r[f"phi_{m}"] / b[f"phi_{m}"] - 1) for m in ("coarse", "medium", "fine")]; es = None
            xs = [sizes[m] for m in ("coarse", "medium", "fine")]
            ax.plot(xs, ys, color=col, lw=2.4, marker=mk, ms=9 if mk == "D" else 10, zorder=3)
            if es: ax.errorbar(xs, ys, yerr=es, fmt="none", ecolor=col, elinewidth=1.6, capsize=4, zorder=2)
            ax.text(4.3, ys[-1] + (1.3 if d == "O3b_02" and q != "platelet_ratio_vs_bare" else 0) * -1, minus(f"{ys[-1]:.1f}%"), va="center", ha="left", fontsize=19, color=col, weight=700)
        ax.set_xlim(10.8, 1.2); ax.set_xticks([10, 7.5, 5]); ax.set_xticklabels(["10", "7.5", "5"], fontsize=19)
        ax.set_ylim(-28, 0); ax.set_yticks([-25, -20, -15, -10, -5, 0]); ax.set_yticklabels(["−25%", "−20%", "−15%", "−10%", "−5%", "0"], fontsize=18)
        ax.axhline(0, color=INK, lw=1.2); ax.yaxis.grid(True, color=GRID); ax.set_axisbelow(True)
        for sp in ("top", "right"): ax.spines[sp].set_visible(False)
        ax.set_title(title, fontsize=18.5, weight=700, loc="left", pad=10)
        ax.set_xlabel("cell size at strut (µm)", fontsize=19)
    save(f, "mesh")


if __name__ == "__main__":
    names = sys.argv[1:] or ["stent_hero", "strut_profiles", "platelet_bars", "tradeoff", "tawss_maps"]
    for n in names:
        globals()[n]()
