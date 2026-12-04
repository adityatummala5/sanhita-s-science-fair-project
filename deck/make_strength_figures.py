"""Pictures for the strength-test slides of the DentiFlow deck.

crown_unit.png         one ring of the stent unrolled flat, with the crown unit the strength model uses
crown_sections.png     the seven strut cross-sections as the strength model builds them
crown_strain_maps.png  permanent strain in the crown after expansion, all seven designs

Run from the repo root after cfd/strength/summarize.py:  python deck/make_strength_figures.py
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely.affinity import scale, translate

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CFD = os.path.join(ROOT, "cfd"); OUT = os.path.join(ROOT, "deck", "figures")
RUNS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(CFD, "strength", "runs")
sys.path.insert(0, os.path.join(CFD, "strength"))
import crown_fea as cf

INK, MUTE, RED, BLUE, STEEL = "#1D2330", "#6B7280", "#A8322D", "#2F5D8A", "#B4BCC7"
plt.rcParams.update({"font.family": "Arial", "font.size": 13, "text.color": INK})
DES = ["bare", "F1_rounded", "F2_faired", "H1_hybrid", "R2_big_round", "H2_round_bigfillet", "T2_long_taper"]
SHORT = {"bare": "Bare", "F1_rounded": "F1", "F2_faired": "F2", "H1_hybrid": "H1", "R2_big_round": "R2", "H2_round_bigfillet": "H2", "T2_long_taper": "T2"}


def fill(ax, geom, **kw):
    for g in getattr(geom, "geoms", [geom]):
        x, y = g.exterior.xy; ax.fill(x, y, **kw)


def crown_unit():
    F, dom, H, phi = cf.footprint(cf.design_params("bare"))
    fig, ax = plt.subplots(figsize=(9, 4.6))
    # one period of the ring = the unit and its mirror image; repeat around the ring
    from shapely.geometry import box
    period = dom.union(scale(dom, 1, -1, origin=(0, 0)))
    for k in range(-1, 3):
        fill(ax, translate(period, 0, 2 * cf.DS * k), color=STEEL, lw=0)
    fill(ax, dom, color=RED, lw=0)
    for s_ in (0, cf.DS):
        ax.plot([-0.2, 1.35], [s_, s_], color=INK, lw=1, ls=(0, (4, 3)))
    ax.text(1.37, 0, "mirror plane through\none crown tip", va="center", fontsize=11, color=INK)
    ax.text(1.37, cf.DS, "mirror plane through\nthe next crown tip", va="center", fontsize=11, color=INK)
    ax.annotate("", xy=(0.62, cf.DS + 0.16), xytext=(0.62, cf.DS + 0.42), arrowprops=dict(arrowstyle="<->", color=BLUE, lw=2))
    ax.text(0.68, cf.DS + 0.29, "ring opens and closes\naround the artery", color=BLUE, fontsize=11, va="center")
    ax.text(0.55, -0.42, "along the artery  →", ha="center", fontsize=11, color=MUTE)
    ax.set_xlim(-0.25, 1.95); ax.set_ylim(-0.55, 1.35); ax.set_aspect("equal"); ax.axis("off")
    fig.savefig(os.path.join(OUT, "crown_unit.png"), dpi=200, bbox_inches="tight", transparent=True); plt.close(fig)


def sections():
    fig, axs = plt.subplots(1, 7, figsize=(15, 2.3))
    ys = np.linspace(-0.11, 0.11, 2001)
    for ax, d in zip(axs, DES):
        H, grow = cf.profile_fn(cf.design_params(d))
        di = np.maximum(cf.W / 2 - np.abs(ys), 0); do = np.maximum(np.abs(ys) - cf.W / 2, 0)
        z = H(di, do); z = np.where((do > 0) & (do > grow + 1e-9), np.nan, z)
        ax.fill_between(ys * 1000, 0, z * 1000, where=~np.isnan(z), color=STEEL, lw=0)
        ax.set_xlim(-110, 110); ax.set_ylim(-5, 110); ax.set_aspect("equal"); ax.axis("off"); ax.set_title(SHORT[d], fontsize=14)
    fig.savefig(os.path.join(OUT, "crown_sections.png"), dpi=200, bbox_inches="tight", transparent=True); plt.close(fig)


def strain_maps():
    fig, axs = plt.subplots(1, 7, figsize=(15, 3.9))
    for ax, d in zip(axs, DES):
        z = np.load(os.path.join(RUNS, f"{d}_h0.015_nz3", "peeq_crown.npz"))
        sc = ax.scatter(z["xy"][:, 1] * 1000, z["xy"][:, 0] * 1000, c=z["peeq"] * 100, s=2.4, cmap="magma_r", vmin=0, vmax=40, linewidths=0)
        ax.set_aspect("equal"); ax.axis("off"); ax.set_title(SHORT[d], fontsize=15)
    cb = fig.colorbar(sc, ax=axs, fraction=0.012, pad=0.01); cb.set_label("Permanent stretch, %", fontsize=12)
    fig.savefig(os.path.join(OUT, "crown_strain_maps.png"), dpi=200, bbox_inches="tight", transparent=True); plt.close(fig)


if __name__ == "__main__":
    crown_unit(); sections(); strain_maps(); print("strength figures written to", OUT)
