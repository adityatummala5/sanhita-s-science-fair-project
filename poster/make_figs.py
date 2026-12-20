"""DentiFlow ISEF poster figures, 18 December 2026 update (crown-tip fix, extra seeds, round 4).
Every number is read from the repository's result files on main (checkout at REPO).

Run from anywhere: python3 poster/make_figs.py [names...]   (needs matplotlib, pandas, scipy, trimesh, shapely;
fonts: Source Sans 3 static TTFs in poster/fonts/, e.g. from https://cdn.jsdelivr.net/fontsource/fonts/source-sans-3@latest/latin-400-normal.ttf, -600-, -700-)
"""
import glob, io, json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines
from matplotlib import font_manager
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE); CFD = f"{REPO}/cfd"; OUT = os.path.join(HERE, "figs")
LAD = f"{CFD}/results/3_lad_waveform"; R4 = f"{CFD}/opt/results/round4"
os.makedirs(OUT, exist_ok=True)
for f in glob.glob(os.path.join(HERE, "fonts", "*.ttf")):
    font_manager.fontManager.addfont(f)
FAM = "Source Sans 3 ExtraLight"     # the static Source Sans 3 files register under this family name

INK, MUTE, GRID, PAPER = "#17212B", "#5E6A78", "#E4E1DA", "#FFFFFF"
BARE, R2C, OPT, NEW, RED, AMBER = "#8C939D", "#7BAAD0", "#4F86B8", "#0B4F8A", "#B42318", "#B86E00"
plt.rcParams.update({
    "font.family": [FAM, "DejaVu Sans"], "font.size": 21, "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": "#9AA3AD", "axes.linewidth": 1.2,
    "xtick.major.width": 1.2, "ytick.major.width": 1.2, "axes.unicode_minus": False,
})
DPI = 288


def fig(w, h):
    return plt.figure(figsize=(w / 96, h / 96))


def save(f, name):
    f.savefig(f"{OUT}/{name}.png", dpi=DPI, facecolor=PAPER); plt.close(f); print("wrote", name)


def minus(s):
    return s.replace("-", "−")


def seeds(folder):
    v = []
    for p in sorted(glob.glob(f"{folder}/seed*/summary.json")):
        s = json.load(open(p))
        if s.get("parcel_weight_platelets") == 8.0:
            v.append(s["platelets_adhered_to_stent"])
    return np.array(v, float)


def pct_ci(a, b):
    """Percent difference of mean(a) from mean(b), Welch 95% interval."""
    mA, mB = a.mean(), b.mean(); sA, sB = a.std(ddof=1), b.std(ddof=1); nA, nB = len(a), len(b)
    se = np.sqrt(sA ** 2 / nA + sB ** 2 / nB)
    df = se ** 4 / ((sA ** 2 / nA) ** 2 / (nA - 1) + (sB ** 2 / nB) ** 2 / (nB - 1))
    t = stats.t.ppf(0.975, df); d = mA - mB
    return 100 * d / mB, 100 * (d - t * se) / mB, 100 * (d + t * se) / mB


STR = pd.read_csv(f"{R4}/summary_strength.csv").drop_duplicates("design").set_index("design")
OLD_STR = pd.read_csv(f"{CFD}/results/4_structural/strength/summary.csv").set_index("design")   # fixed-model crown runs, 18 Dec
CRUSH = {d: STR.loc[d, "crush_vs_bare_pct"] for d in STR.index}
for d in ("F1_rounded", "F2_faired", "H1_hybrid", "H2_round_bigfillet", "T2_long_taper"):
    CRUSH[d] = OLD_STR.loc[d, "radial_strength_vs_bare_pct"]
# crimp: (crimps to 1.1 mm, crimp strain vs bare %) with the fixed model; fillet designs collide
CRIMP = {d: (bool(STR.loc[d, "crimps_to_1p1"]), STR.loc[d, "strain_crimp_vs_bare_pct"]) for d in STR.index}
CRIMP.update({"F1_rounded": (True, -0.6), "F2_faired": (True, 76.4), "H1_hybrid": (False, None),
              "H2_round_bigfillet": (False, None), "O1_17": (False, None)})
LABEL = {"R4_TVW120_90": "TVW120_90  85 µm thick, wide crowns", "R4_T70W126": "T70W126  70 µm thick, 126 wide",
         "R4_TW118": "TW118  80 µm thick, 118 wide", "R2_big_round": "R2  big rounded shoulders",
         "F2_faired": "F2  tapered sides", "R4_DVW118_90": "DVW118_90  dome, wide crowns", "O1_17": "O1_17  fillet + taper",
         "O3b_02": "O3b_02  rounded, 115 µm wide", "H2_round_bigfillet": "H2  rounded + base fillet",
         "F1_rounded": "F1  small rounded edges", "H1_hybrid": "H1  small rounded + base fillet"}


def verdict(d):
    c = CRUSH.get(d); ok, cs = CRIMP.get(d, (None, None))
    if ok is False:
        return "collide", "collides when crimped"
    if c is not None and c < 0:
        return "weak", minus(f"too weak ({c:.0f}% crush)")
    if cs is not None and cs > 10:
        return "strain", f"crimp strain +{cs:.0f}%"
    pr = STR.loc[d, "pressure_vs_bare_pct"] if d in STR.index else None
    if pr is not None and pr > 10:
        return "pass", f"passes; balloon pressure +{pr:.0f}%"
    return "pass", "passes crush and crimp"


def platelet_bars():
    b = seeds(f"{LAD}/fixed_model_medium/bare")
    rows = []
    for d in LABEL:
        a = seeds(f"{LAD}/fixed_model_medium/{d}")
        p, lo, hi = pct_ci(a, b); st, txt = verdict(d)
        rows.append((d, p, lo, hi, st, txt, len(a)))
    rows.sort(key=lambda r: r[1])
    f = fig(1720, 690)
    ax = f.add_axes([0.345, 0.14, 0.40, 0.79])
    f.text(0.755, 0.965, "Structural tests (fixed crown model)", fontsize=19, weight=700, va="center")
    f.text(0.335, 0.965, "Design", fontsize=19, weight=700, va="center", ha="right")
    col = {"pass": NEW, "strain": "#E8C27A", "weak": R2C, "collide": "#C4C9CF"}
    n = len(rows); ax.set_xlim(-44, 0.5); ax.set_ylim(-0.6, n - 0.4)
    for i, (d, p, lo, hi, st, txt, k) in enumerate(rows):
        yy = n - 1 - i
        ax.barh(yy, p, color=col[st], height=0.66, hatch="//" if st == "collide" else None,
                edgecolor="white" if st == "collide" else col[st], lw=0)
        for x0, x1 in ((lo, hi),):
            ax.plot([x0, x1], [yy, yy], color=INK, lw=1.6)
            ax.plot([x0, x0], [yy - .15, yy + .15], color=INK, lw=1.6); ax.plot([x1, x1], [yy - .15, yy + .15], color=INK, lw=1.6)
        ax.text(lo - 0.6, yy, minus(f"{p:.1f}%"), va="center", ha="right", fontsize=21, weight=700 if st == "pass" else 400)
        ymid = ax.transData.transform((0, yy))[1] / f.dpi / f.get_figheight()
        lead = d == "R4_TVW120_90"
        f.text(0.335, ymid, LABEL[d], ha="right", va="center", fontsize=20, weight=700 if lead else 400, color=NEW if lead else INK)
        f.text(0.755, ymid, txt, ha="left", va="center", fontsize=19, color=NEW if st == "pass" else MUTE)
    ax.axvline(0, color=INK, lw=1.4); ax.set_yticks([])
    ticks = [-40, -30, -20, -10, 0]
    ax.set_xticks(ticks); ax.set_xticklabels([minus(f"{v}%") if v else "0" for v in ticks])
    ax.xaxis.grid(True, color=GRID, lw=1); ax.set_axisbelow(True)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    ax.set_xlabel("Platelets stuck to the stent, change from bare (95% confidence interval)", fontsize=20)
    save(f, "platelet_bars_1218")
    return rows


def strength_vs_platelets():
    """Fig. 4: crush vs bare (fixed crown model) against platelets vs bare (medium mesh)."""
    b = seeds(f"{LAD}/fixed_model_medium/bare")
    pts = []
    for d in LABEL:
        if d not in CRUSH: continue
        a = seeds(f"{LAD}/fixed_model_medium/{d}")
        pts.append((d, CRUSH[d], pct_ci(a, b)[0], verdict(d)[0]))
    f = fig(1720, 560)
    ax = f.add_axes([0.075, 0.17, 0.64, 0.80])
    ax.axvspan(0, 75, ymin=0, ymax=1, color="#EAF1F8", lw=0, zorder=0)
    ax.axvline(0, color=INK, lw=1.4, ls=(0, (5, 4)))
    ax.axhline(0, color=INK, lw=1.0)
    sty = {"pass": dict(marker="D", s=330, color=NEW, edgecolor="white"), "strain": dict(marker="o", s=260, color="#E8C27A", edgecolor=AMBER),
           "weak": dict(marker="o", s=260, color=R2C, edgecolor="white"), "collide": dict(marker="s", s=220, color="#C4C9CF", edgecolor="white")}
    ax.scatter([0], [0], s=330, color=BARE, edgecolor="white", zorder=4)
    ax.annotate("Bare", (0, 0), xytext=(-12, -4.5), fontsize=21, weight=700)
    short = {"R4_TVW120_90": "TVW120_90", "R4_T70W126": "T70W126", "R4_TW118": "TW118", "R2_big_round": "R2", "F2_faired": "F2",
             "R4_DVW118_90": "DVW118_90", "O1_17": "O1_17", "O3b_02": "O3b_02", "H2_round_bigfillet": "H2", "F1_rounded": "F1", "H1_hybrid": "H1"}
    off = {"R4_TVW120_90": (-27, -0.8), "R4_T70W126": (3.5, -1.4), "R4_TW118": (-17, 0.6), "R2_big_round": (-11, -1.8), "F2_faired": (3, 1.2),
           "R4_DVW118_90": (3, 0.9), "O3b_02": (3, 0.9), "H2_round_bigfillet": (-8, 1.6), "F1_rounded": (-9, 1.4), "H1_hybrid": (3, 0.9)}
    for d, x, y, st in pts:
        ax.scatter(x, y, zorder=5, lw=1.8, **sty[st])
        dx, dy = off.get(d, (3, 0.8))
        ax.text(x + dx, y + dy, short[d], fontsize=20, weight=700 if d == "R4_TVW120_90" else 400, color=NEW if d == "R4_TVW120_90" else INK)
    ax.set_xlim(-80, 72); ax.set_ylim(-37, 3)
    ax.set_xlabel("Crush resistance vs bare (crown unit, fixed model)   stronger →", fontsize=20)
    ax.set_ylabel("Platelets vs bare   ← fewer", fontsize=20)
    ax.set_yticks([-30, -20, -10, 0]); ax.set_yticklabels(["−30%", "−20%", "−10%", "0"])
    ax.set_xticks([-75, -50, -25, 0, 25, 50]); ax.set_xticklabels(["−75%", "−50%", "−25%", "0", "+25%", "+50%"])
    ax.grid(True, color=GRID, lw=1); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    lx = 0.75
    items = [("D", NEW, "white", "Crimps to 1.1 mm, strain within\n10% of bare, at least as strong"),
             ("o", "#E8C27A", AMBER, "Crimp strain more than\n10% above bare"),
             ("o", R2C, "white", "Weaker than bare"), ("s", "#C4C9CF", "white", "Base fillets collide\nwhen crimped")]
    for i, (mk, fc, ec, t) in enumerate(items):
        yy = 0.86 - i * 0.17
        f.lines.append(matplotlib.lines.Line2D([lx], [yy], marker=mk, markersize=15, markerfacecolor=fc, markeredgecolor=ec,
                                               markeredgewidth=2, transform=f.transFigure, ls=""))
        f.text(lx + 0.022, yy, t, va="center", fontsize=19, linespacing=1.15)
    f.text(lx, 0.05, "Shaded: at least as strong as bare.\nPlatelets: medium mesh, 5 to 10 runs.", fontsize=18, color=MUTE, linespacing=1.25)
    save(f, "strength_vs_platelets_1218")


def crush():
    """Crown unit (fixed model, standard mesh) and whole ring with contact (40 um, 2 layers)."""
    ds = [("bare", "Bare", BARE), ("R2_big_round", "R2", R2C), ("O3b_02", "O3b_02", OPT), ("R4_TVW120_90", "TVW120_90", NEW)]
    ring = {d: json.load(open(f"{CFD}/results/4_structural/ring_round4/{d}_h0.04_nz2/ring/ring.json"))["radial_strength_kPa"] for d, _, _ in ds}
    f = fig(860, 540)
    ax = f.add_axes([0.12, 0.12, 0.86, 0.85])
    bare_u = STR.loc["bare", "crush_kPa"]
    for i, (d, name, c) in enumerate(ds):
        for j, (val, lab) in enumerate([(STR.loc[d, "crush_kPa"], "unit"), (ring[d], "ring")]):
            xx = i + (j - 0.5) * 0.38
            ax.bar(xx, val, width=0.34, color=c, alpha=0.55 if j == 0 else 1.0, lw=0)
            ax.text(xx, val + 3, f"{val:.1f}", ha="center", fontsize=19, weight=700 if d == "R4_TVW120_90" else 400)
            ax.text(xx, 8, lab, ha="center", fontsize=18, color="white" if (j == 1 or d in ("O3b_02", "R4_TVW120_90")) else INK)
    ax.axhline(bare_u, color=INK, lw=1.2, ls=(0, (4, 4)))
    ax.set_xticks(range(len(ds))); ax.set_xticklabels([n for _, n, _ in ds], fontsize=20)
    for t, (d, _, _) in zip(ax.get_xticklabels(), ds):
        if d == "R4_TVW120_90": t.set_color(NEW); t.set_fontweight(700)
    ax.set_ylim(0, 235); ax.set_ylabel("Crush resistance (kPa)")
    ax.yaxis.grid(True, color=GRID); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    save(f, "crush_1218")


def mesh():
    ci = pd.read_csv(f"{LAD}/mesh_convergence/seed_ratio_ci.csv")
    sizes = {"coarse": 10, "medium": 7.5, "fine5": 5}
    def slow(mesh, d):
        for base in ("round4_flow_cases", "s12_flow_cases"):
            for m in ((mesh, mesh + "_c1map") if mesh == "medium" else (mesh,)):
                p = f"{LAD}/{base}/{m}/{d}/metrics.json"
                if os.path.exists(p):
                    j = json.load(open(p))
                    return j["wall_stented_lowWSS_area_mm2"] + j["stent_lowWSS_area_mm2"] if "stent_lowWSS_area_mm2" in j else None
        return None
    f = fig(780, 360)
    for k, title in enumerate(["Platelets vs bare", "Slow-flow area vs bare"]):
        ax = f.add_axes([0.11 + k * 0.51, 0.24, 0.34, 0.60])
        for d, col, mk in (("R2_big_round", R2C, "o"), ("O3b_02", OPT, "s"), ("R4_TVW120_90", NEW, "D")):
            xs = [sizes[m] for m in sizes]
            if k == 0:
                r = ci[ci.design == d].set_index("mesh")
                ys = [r.loc[m, "vs_bare_pct"] for m in sizes]
                lo = [r.loc[m, "vs_bare_pct"] - r.loc[m, "ci95_lo_pct"] for m in sizes]
                hi = [r.loc[m, "ci95_hi_pct"] - r.loc[m, "vs_bare_pct"] for m in sizes]
                ax.errorbar(xs, ys, yerr=[lo, hi], fmt="none", ecolor=col, elinewidth=1.6, capsize=4, zorder=2)
            else:
                g = pd.read_csv(f"{LAD}/mesh_convergence/gci.csv")
                ys = []
                for m, gm in (("coarse", "coarse"), ("medium", "medium"), ("fine5", "fine")):
                    if d == "R4_TVW120_90":
                        s4 = pd.read_csv(f"{R4}/summary_mesh_platelets.csv").set_index(["mesh", "design"])
                        ys.append(s4.loc[(m, d), "slow_flow_vs_bare_pct"])
                    else:
                        r = g[(g.design == d) & (g.quantity == "slow_flow_area_mm2")].iloc[0]
                        bb = g[(g.design == "bare") & (g.quantity == "slow_flow_area_mm2")].iloc[0]
                        ys.append(100 * (r[f"phi_{gm}"] / bb[f"phi_{gm}"] - 1))
            ax.plot(xs, ys, color=col, lw=2.4, marker=mk, ms=9, zorder=3)
            dy = {(1, "R2_big_round"): 1.6, (1, "O3b_02"): -1.6}.get((k, d), 0)
            ax.text(4.3, ys[-1] + dy, minus(f"{ys[-1]:.1f}%"), va="center", ha="left", fontsize=18, color=col, weight=700)
        ax.set_xlim(10.8, 0.6); ax.set_xticks([10, 7.5, 5]); ax.set_xticklabels(["10", "7.5", "5"], fontsize=18)
        ax.set_ylim(-35, 0); ax.set_yticks([-30, -20, -10, 0]); ax.set_yticklabels(["−30%", "−20%", "−10%", "0"], fontsize=17)
        ax.axhline(0, color=INK, lw=1.2); ax.yaxis.grid(True, color=GRID); ax.set_axisbelow(True)
        for sp in ("top", "right"): ax.spines[sp].set_visible(False)
        ax.set_title(title, fontsize=18.5, weight=700, loc="left", pad=10)
        ax.set_xlabel("cell size at strut (µm)", fontsize=18)
    save(f, "mesh_1218")


TOLV = [("R4_TVW120_90", "As designed"), ("R4t_c117.5", "Crowns −2.5"), ("R4t_c122.5", "Crowns +2.5"), ("R4_TVW115_90", "Crowns −5"),
        ("R4t_a85", "Arms −5"), ("R4t_a95", "Arms +5"), ("R4t_t80", "Thickness −5"), ("R4t_t90", "Thickness +5"),
        ("R4t_r33", "Shoulders −5"), ("R4t_r43", "Shoulders +5"), ("R4t_w-2.5", "All widths −2.5"), ("R4t_EP2.5", "2.5 µm off every face")]


def tolerance():
    f = fig(780, 430)
    ax = f.add_axes([0.33, 0.19, 0.36, 0.73])
    rows = [(lab, STR.loc[d, "crush_vs_bare_pct"], STR.loc[d, "strain_crimp_vs_bare_pct"]) for d, lab in TOLV]
    n = len(rows); ax.set_ylim(-0.6, n - 0.4); ax.set_xlim(-14, 19)
    ax.axvline(0, color=INK, lw=1.4, ls=(0, (4, 3)))
    f.text(0.81, 0.96, "Crimp strain", fontsize=17, weight=700, ha="center", va="center")
    f.text(ax.transData.transform((0, 0))[0] / f.dpi / f.get_figwidth(), 0.96, "bare", fontsize=17, ha="center", va="center")
    for i, (lab, c, cs) in enumerate(rows):
        yy = n - 1 - i; col = NEW if c >= 0 else RED
        ax.plot([0, c], [yy, yy], color=col, lw=2.2, alpha=0.45)
        ax.scatter(c, yy, s=120, color=col, marker="D" if i == 0 else "o", zorder=3)
        ymid = ax.transData.transform((0, yy))[1] / f.dpi / f.get_figheight()
        f.text(0.315, ymid, lab, ha="right", va="center", fontsize=16, weight=700 if i == 0 else 400)
        f.text(0.81, ymid, minus(f"{cs + 0.0:+.1f}%".replace("-0.0", "0.0").replace("+0.0", "0.0")), ha="center", va="center", fontsize=16, color=MUTE)
    ax.set_yticks([]); ax.set_xticks([-10, 0, 10]); ax.set_xticklabels(["−10%", "0", "+10%"], fontsize=16)
    ax.set_xlabel("Crush vs bare (crown unit)", fontsize=17)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    save(f, "tolerance_1218")


def strut_profiles():
    sys.path.insert(0, CFD)
    from pipeline.geometry import FairingParams
    WALL = 0.010
    rows = [("Bare", "square corners", 100.0, None, 0.100, BARE, "100 µm wide"),
            ("R2", "45 µm shoulders", 100.0, 45.0, 0.100, R2C, "100 µm wide"),
            ("O3b_02", "48.6 µm shoulders", 115.4, 48.6, 0.100, OPT, "115.4 µm wide"),
            ("TVW120_90", "38 µm shoulders,\n85 µm thick", 90.0, 38.0, 0.085, NEW, "90 µm mid-arm,\n120 µm at crowns")]
    f = fig(832, 380)
    for i, (title, sub, w_um, r_um, T, col, foot) in enumerate(rows):
        cx = (i + 0.5) / 4
        ax = f.add_axes([i / 4 + 0.005, 0.22, 1 / 4 - 0.01, 0.44])
        W = w_um / 1e3
        y = np.linspace(-0.0002, W + 0.0002, 3000); dist = np.minimum(y, W - y)
        if r_um is None:
            t = np.where((y >= 0) & (y <= W), T, 0.0)
        else:
            p = FairingParams(style="round", radius_um=r_um, width_um=w_um)
            t = np.where((y >= 0) & (y <= W), p.thickness(dist, T), 0.0)
        h = np.maximum((t - WALL) * 1e3, 0); x = (y - W / 2) * 1e3
        ax.fill_between(x, 0, h, color=col, lw=0); ax.plot(x, h, color=INK, lw=1.3)
        ax.axhspan(-12, 0, color="#EBD3CF", lw=0); ax.axhline(0, color=RED, lw=2)
        ax.set_xlim(-66, 66); ax.set_ylim(-12, 95); ax.set_aspect("equal"); ax.axis("off")
        lead = title == "TVW120_90"
        f.text(cx, 0.91, title, ha="center", fontsize=21, weight=700, color=NEW if lead else INK)
        f.text(cx, 0.83, sub, ha="center", va="top", fontsize=15, color=MUTE, linespacing=1.05)
        f.text(cx, 0.03, foot, ha="center", fontsize=16, linespacing=1.1)
    save(f, "strut_profiles_1218")


VARIANTS = [("baseline", "Baseline"), ("hyperemia", "Hyperemia (3x flow)"), ("newtonian", "Newtonian blood"),
            ("embed25", "Strut 25 µm into wall"), ("embed50", "Strut 50 µm into wall"), ("kinetics_x0.5", "Adhesion rates x0.5"),
            ("kinetics_x2", "Adhesion rates x2"), ("actradius_5", "Activation radius 5 µm"), ("actradius_20", "Activation radius 20 µm"),
            ("ito_drift", "Diffusion drift term")]


def forest():
    """Fig. 6: R2 and O3b_02 vs bare under each sensitivity change (sensitivity/summary.csv)."""
    sm = pd.read_csv(f"{LAD}/sensitivity/summary.csv")
    def ci(r, b):
        sA, sB, nA, nB = r.adhered_sd, b.adhered_sd, r.seeds, b.seeds
        se = np.sqrt(sA ** 2 / nA + sB ** 2 / nB); df = se ** 4 / ((sA ** 2 / nA) ** 2 / (nA - 1) + (sB ** 2 / nB) ** 2 / (nB - 1))
        t = stats.t.ppf(0.975, df); d = r.adhered_mean - b.adhered_mean
        return 100 * d / b.adhered_mean, 100 * (d - t * se) / b.adhered_mean, 100 * (d + t * se) / b.adhered_mean
    f = fig(780, 500)
    ax = f.add_axes([0.40, 0.16, 0.57, 0.83])
    n = len(VARIANTS); ax.set_ylim(-0.7, n - 0.3); ax.set_xlim(-42, 0.5)
    for i, (v, lab) in enumerate(VARIANTS):
        yy = n - 1 - i
        g = sm[sm.variant == v].set_index("design")
        if i % 2 == 0: ax.axhspan(yy - 0.5, yy + 0.5, color="#F4F2EE", lw=0, zorder=0)
        for d, col, mk, dy in (("R2_big_round", R2C, "o", 0.17), ("O3b_02", OPT, "s", -0.17)):
            if d not in g.index: continue
            p, lo, hi = ci(g.loc[d], g.loc["bare"])
            ax.plot([lo, hi], [yy + dy] * 2, color=col, lw=2.4); ax.scatter(p, yy + dy, s=110, marker=mk, color=col, zorder=3)
        f.text(0.385, ax.transData.transform((0, yy))[1] / f.dpi / f.get_figheight(), lab, ha="right", va="center", fontsize=18.5)
    ax.axvline(0, color=INK, lw=1.3)
    ax.set_yticks([]); ax.set_xticks([-40, -30, -20, -10, 0]); ax.set_xticklabels(["−40%", "−30%", "−20%", "−10%", "0"], fontsize=18)
    ax.set_xlabel("Platelets vs bare (95% confidence interval)", fontsize=18)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    save(f, "forest_1218")


# Every strut shape run in full, colored by its structural verdict (as in platelet_bars).
GALLERY = [  # (label, sub, FairingParams kwargs, thickness um, verdict, footnote)
    ("Bare", "square corners", None, 100, "bare", "100 µm wide"),
    ("F1", "small rounded edges", dict(style="round", radius_um=25), 100, "weak", "100 µm wide"),
    ("R2", "big rounded shoulders", dict(style="round", radius_um=45), 100, "weak", "100 µm wide"),
    ("F2", "tapered sides", dict(style="taper", taper_um=40, edge_thickness_um=7), 100, "strain", "100 µm wide"),
    ("T2", "long taper", dict(style="taper", taper_um=60, edge_thickness_um=7), 100, "strain", "100 µm wide"),
    ("H1", "rounded + base fillet", dict(style="round", radius_um=25, fillet_um=30), 100, "collide", "100 µm + fillet"),
    ("H2", "rounded + big fillet", dict(style="round", radius_um=45, fillet_um=50), 100, "collide", "100 µm + fillet"),
    ("O1_17", "fillet + taper", dict(style="combo", radius_um=35.33, taper_um=27.91, edge_thickness_um=25, fillet_um=57.63), 100, "collide", "100 µm + fillet"),
    ("O3b_02", "rounded, widened", dict(style="combo", radius_um=48.6, taper_um=0, edge_thickness_um=25, width_um=115.4), 100, "strain", "115.4 µm wide"),
    ("TW118", "thin, uniform", dict(style="round", radius_um=30, width_um=118), 80, "strain", "118 µm wide, 80 thick"),
    ("T70W126", "thinnest, uniform", dict(style="round", radius_um=25, width_um=126), 70, "strain", "126 µm wide, 70 thick"),
    ("DVW118_90", "dome, wide crowns", dict(style="round", radius_um=50, width_um=90), 100, "pass", "118 → 90 µm wide"),
    ("TVW120_90", "thin, wide crowns", dict(style="round", radius_um=38, width_um=90), 85, "pass", "120 → 90 µm, 85 thick"),
]


def gallery(cols=5, w=1720, name="strut_gallery", fs=1.0, ratio=0.80):
    sys.path.insert(0, CFD)
    from pipeline.geometry import FairingParams
    WALL = 0.010
    col = {"bare": BARE, "pass": NEW, "strain": "#E8C27A", "weak": R2C, "collide": "#C4C9CF"}
    rows_n = -(-len(GALLERY) // cols)
    cw = w / cols; ch = cw * ratio
    f = fig(w, rows_n * ch)
    H = rows_n * ch
    for i, (lab, sub, kw, T_um, st, foot) in enumerate(GALLERY):
        r, c = divmod(i, cols)
        n_in_row = min(cols, len(GALLERY) - r * cols)
        x0 = (c + (cols - n_in_row) / 2) * cw; y0 = H - (r + 1) * ch
        T = T_um / 1e3
        W = (kw or {}).get("width_um", 100.0) / 1e3
        y = np.linspace(-0.07, W + 0.07, 4000)
        d_in = np.minimum(y, W - y)
        if kw is None:
            t = np.where(d_in >= 0, T, 0.0)
        else:
            p = FairingParams(**kw)
            t = np.where(d_in >= 0, p.thickness(np.maximum(d_in, 0), T), 0.0)
            if p.fillet_um > 0:
                d_out = -d_in + p.fillet_overlap_um / 1e3
                tf = np.where(d_out > 0, p.fillet_thickness(d_out, WALL), np.where(d_in <= 0.010, WALL + p.fillet_um / 1e3, 0.0))
                t = np.maximum(t, tf)
        h = np.maximum((t - WALL) * 1e3, 0); x = (y - W / 2) * 1e3
        ax = f.add_axes([(x0 + cw * 0.04) / w, (y0 + ch * 0.20) / H, cw * 0.92 / w, ch * 0.50 / H])
        ax.fill_between(x, 0, h, color=col[st], lw=0, hatch="//" if st == "collide" else None, edgecolor="white")
        ax.plot(x, h, color=INK, lw=1.2)
        ax.axhspan(-10, 0, color="#EBD3CF", lw=0); ax.axhline(0, color=RED, lw=1.8)
        ax.set_xlim(-125, 125); ax.set_ylim(-10, 95); ax.set_aspect("equal", adjustable="box"); ax.axis("off")
        lead = lab == "TVW120_90"
        cx = (x0 + cw / 2) / w
        f.text(cx, (y0 + ch * 0.92) / H, lab, ha="center", va="center", fontsize=21 * fs, weight=700, color=NEW if lead else INK)
        f.text(cx, (y0 + ch * 0.80) / H, sub, ha="center", va="center", fontsize=16 * fs, color=MUTE)
        f.text(cx, (y0 + ch * 0.10) / H, foot, ha="center", va="center", fontsize=16 * fs)
    save(f, name)


def gallery_slides():
    gallery(7, 1696, "strut_gallery", fs=1.15, ratio=1.0)


def gallery_poster():
    gallery(4, 832, "strut_gallery_poster", fs=0.7, ratio=0.74)


if __name__ == "__main__":
    for n in sys.argv[1:] or ["strut_profiles", "platelet_bars", "strength_vs_platelets", "crush", "mesh", "tolerance",
                              "forest", "gallery_slides", "gallery_poster"]:
        globals()[n]()
