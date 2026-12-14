#!/usr/bin/env python3
"""Design sheets for the denticle geometries used in the platelet comparison.

For each design (Sanhita's CAD, D3_short, D4_dense, plus the bare 100 um stent for scale) it
crops the same straight strut segment from the CFD geometry (geometry_out/<design>.stl) and
writes to results/1_denticles_generic_waveform/denticle_designs/:

  designs_3d.png              3D renders of the same strut patch, coloured by height
  single_denticle.png         one denticle per design: 3D close-up, top view, two cross-sections
  profiles.png                cross-sections through a denticle along and across the strut
  turntable_<design>.gif      rotating view of the strut patch
  <design>_strut_patch.stl    the cropped patch (watertight, mm, local frame: x along strut, z = height)
  <design>_single_denticle.stl
  design_specs.csv            measured dimensions and shape statistics

Usage (from cfd/; needs a display, so wrap in xvfb-run on a headless machine):
  xvfb-run -a python3 render_designs.py
"""
from __future__ import annotations

import csv
import io
import json
import os

import manifold3d as mf
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pyvista as pv  # noqa: E402
import trimesh  # noqa: E402
from PIL import Image  # noqa: E402
from scipy.cluster.hierarchy import fcluster, linkage  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
GEO = os.path.join(HERE, "geometry_out")
OUT = os.path.join(HERE, "results", "1_denticles_generic_waveform", "denticle_designs")
R_LUM = 1.50                      # luminal (inner) surface of the 100 um strut, mm

DESIGNS = ["student_sector", "D3_short", "D4_dense", "bare"]
LABEL = {"student_sector": "Sanhita's denticles (her CAD)", "D3_short": "D3 short (parametric, 25 µm)",
         "D4_dense": "D4 dense (parametric, 65 µm spacing)", "bare": "bare stent (100 µm strut, reference)"}
# straight strut segment of ring 1 (unrolled coords x, s = R*theta in mm), same for every design
P0, P1 = np.array([1.38, 0.600]), np.array([2.36, 1.010])
CENTRE_FRAC, HALF_LEN, HALF_WID = 0.5, 0.21, 0.10


# ---------------------------------------------------------------- geometry helpers
def _to3d(x, s, r):
    th = s / R_LUM
    return np.array([x, r * np.cos(th), r * np.sin(th)])


_Y_OFFSET = None


def _strut_offset():
    """Distance (mm, along b) from the nominal crop line to the bare strut's centreline."""
    global _Y_OFFSET
    if _Y_OFFSET is None:
        _Y_OFFSET = 0.0
        v = crop(trimesh.load(os.path.join(GEO, "bare.stl"))).vertices
        top = v[(v[:, 2] > -0.005) & (np.abs(v[:, 0]) < 0.05)]
        _Y_OFFSET = 0.5 * (top[:, 1].min() + top[:, 1].max())
    return _Y_OFFSET


def local_frame():
    """Origin on the strut centreline at its luminal surface, t along the strut (positive = downstream),
    n = into the lumen, b = across the strut."""
    c2 = P0 + CENTRE_FRAC * (P1 - P0)
    o = _to3d(c2[0], c2[1], R_LUM)
    d2 = (P1 - P0) / np.linalg.norm(P1 - P0)
    t = _to3d(c2[0] + 1e-3 * d2[0], c2[1] + 1e-3 * d2[1], R_LUM) - o
    radial = np.array([0.0, o[1], o[2]]) / np.hypot(o[1], o[2])
    n = -radial                                           # toward the vessel axis = "up" off the strut
    t -= n * (t @ n)
    t /= np.linalg.norm(t)
    b = np.cross(n, t)
    if _Y_OFFSET is None:
        _strut_offset()
    return o + _Y_OFFSET * b, t, b, n


def crop(mesh: trimesh.Trimesh, half=(HALF_LEN, HALF_WID), depth=(-0.12, 0.08)) -> trimesh.Trimesh:
    """Watertight intersection of the stent with an oriented box, returned in the local frame
    (x along strut, y across, z height above the 100 um strut surface; mm)."""
    o, t, b, n = local_frame()
    R = np.c_[t, b, n]                                        # local -> global rotation
    v = (mesh.vertices - o) @ R                               # global -> local
    m = mf.Manifold(mf.Mesh(vert_properties=v.astype(np.float32), tri_verts=mesh.faces.astype(np.uint32)))
    box = mf.Manifold.cube([2 * half[0], 2 * half[1], depth[1] - depth[0]]).translate([-half[0], -half[1], depth[0]])
    out = (m ^ box).to_mesh()
    return trimesh.Trimesh(np.asarray(out.vert_properties)[:, :3], np.asarray(out.tri_verts), process=True)


def height_um(local_v: np.ndarray) -> np.ndarray:
    """Height above the (curved) 100 um strut surface, from true radius, in um."""
    o, t, b, n = local_frame()
    g = o + local_v @ np.c_[t, b, n].T
    return (R_LUM - np.hypot(g[:, 1], g[:, 2])) * 1e3


def heightmap(patch: trimesh.Trimesh, step=0.002, half_w=0.044):
    """Top-surface height (um above the bare strut) seen from the lumen, on a step-mm grid over the
    strut top: x along strut, y across. Ray-cast straight down, so undercuts are hidden as in a photo."""
    xs = np.arange(-HALF_LEN + 0.005, HALF_LEN - 0.005, step)
    ys = np.arange(-half_w, half_w + 1e-9, step)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    o = np.c_[X.ravel(), Y.ravel(), np.full(X.size, 0.07)]
    loc, ir, _ = patch.ray.intersects_location(o, np.tile([0, 0, -1.0], (len(o), 1)), multiple_hits=False)
    Z = np.zeros(X.size)
    Z[ir] = np.clip(height_um(loc), 0, None)
    return xs, ys, Z.reshape(X.shape)


def pitch_um(Z, step_um=2.0):
    """Denticle repeat distance along the strut, from the autocorrelation of the height profile."""
    from scipy.signal import find_peaks
    f = Z.mean(1) - Z.mean()
    if not f.any():
        return np.nan
    ac = np.correlate(f, f, "full")[len(f) - 1:]
    ac /= ac[0]
    pk, _ = find_peaks(ac, prominence=0.05)
    return float(pk[0] * step_um) if len(pk) else np.nan


def central_crown(xs, ys, Z, thr=2.0):
    """Bounding box (mm) of the raised region, as seen from the lumen, that holds the highest
    point within 50 um of the patch centre."""
    from scipy import ndimage
    lab, _ = ndimage.label(Z > thr)
    near = np.abs(xs) < 0.05
    i, j = np.unravel_index(np.argmax(np.where(near[:, None], Z, 0)), Z.shape)
    m = lab == lab[i, j]
    ii, jj = np.where(m)
    return (xs[ii].min(), xs[ii].max()), (ys[jj].min(), ys[jj].max()), float(Z[m].max())


def flow_dir_local():
    o, t, b, n = local_frame()
    f = np.array([1.0, 0, 0])
    return np.array([f @ t, f @ b])


# ---------------------------------------------------------------- measurements
def design_params(d: str):
    """DenticleParams of a parametric design (None for imported / bare designs)."""
    import sys
    sys.path.insert(0, os.path.join(HERE, "pipeline"))
    import geometry as geo
    cfg = json.load(open(os.path.join(HERE, "config", "experiment.json")))
    des = next(x for x in cfg["designs"] if x["name"] == d)
    return geo.DenticleParams(**des.get("params", {})) if des["type"] == "parametric" else None


def specs(d: str, full: trimesh.Trimesh, patch: trimesh.Trimesh) -> dict:
    meta = json.load(open(os.path.join(GEO, f"{d}.json")))
    fc = full.triangles_center
    rc = np.hypot(fc[:, 1], fc[:, 2])
    nrm = full.face_normals
    radial = (nrm[:, 1] * fc[:, 1] + nrm[:, 2] * fc[:, 2]) / rc
    den = rc < R_LUM - 5e-4
    a = full.area_faces
    A = a[den].sum()
    row = {"design": d, "label": LABEL[d], "max_height_um": round(meta.get("max_protrusion_um", 0.0), 1),
           "strut_volume_mm3": round(meta["volume_mm3"], 4)}
    if A == 0:
        return row | {"denticles_in_sector": 0}
    xs, ys, Z = heightmap(patch)
    pitch = pitch_um(Z)
    p = design_params(d)
    if p is not None:
        row |= {"source": "parametric (pipeline/geometry.py)", "denticles_in_sector": meta["n_denticles"],
                "spacing_along_strut_um": p.spacing_um, "denticle_length_um": p.length_um,
                "denticle_width_um": p.width_um, "design_height_um": p.height_um,
                "riblets_per_denticle": p.n_ridges, "orientation": "along strut"}
    else:
        (x0, x1), (y0, y1), hmax = central_crown(xs, ys, Z)
        row |= {"source": "Sanhita's CAD (measured from the mesh)", "denticles_in_sector": "",
                "spacing_along_strut_um": round(pitch, 1),
                "denticle_length_um": round((x1 - x0) * 1e3, 1), "denticle_width_um": round((y1 - y0) * 1e3, 1),
                "design_height_um": round(hmax, 1), "riblets_per_denticle": "",
                "orientation": "~13 deg off the strut, toward the flow (flow is 23 deg off); weakly defined"}
    row |= {"denticle_surface_mm2": round(float(A), 3),
            "surface_facing_lumen_pct": round(100 * a[den & (radial < -0.5)].sum() / A, 1),
            "undercut_surface_pct": round(100 * a[den & (radial > 0.2)].sum() / A, 1),
            "upstream_facing_pct": round(100 * a[den & (nrm[:, 0] < -0.5)].sum() / A, 1),
            "measured_spacing_um": round(pitch, 1),
            "strut_top_covered_pct": round(100 * float((Z > 2.0).mean()), 1)}
    return row


# ---------------------------------------------------------------- rendering
def _pv(m: trimesh.Trimesh, flat: bool):
    pm = pv.wrap(m)
    h = m.vertices[:, 2] * 1e3 if flat else height_um(m.vertices)
    pm["h"] = np.clip(h, 0, 45)
    return pm


def _render(m, cam, size=(900, 560), flat=False, flow=None):
    p = pv.Plotter(off_screen=True, window_size=size)
    p.set_background("white")
    p.add_mesh(_pv(m, flat), scalars="h", cmap="viridis", clim=(0, 45), smooth_shading=True,
               specular=0.35, specular_power=20, show_scalar_bar=False)
    if flow is not None:
        lo, hi = m.bounds
        start = np.array([lo[0] + 0.02 * (hi[0] - lo[0]) / 0.42, hi[1] + 0.03 * (hi[0] - lo[0]) / 0.42, hi[2]])
        p.add_mesh(pv.Arrow(start=start, direction=[flow[0], flow[1], 0], scale=0.22 * (hi[0] - lo[0]),
                            shaft_radius=0.04, tip_radius=0.1), color="crimson")
    p.camera_position = cam
    p.enable_anti_aliasing("ssaa")
    img = p.screenshot(return_img=True)
    p.close()
    return Image.fromarray(img)


def _cam(m, az=-55, el=38, dist=0.62):
    c = np.asarray(m.bounds).mean(0)
    az, el = np.radians(az), np.radians(el)
    eye = c + dist * np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
    return [tuple(eye), tuple(c), (0, 0, 1)]


def _section(m: trimesh.Trimesh, origin, normal):
    s = m.section(plane_origin=origin, plane_normal=normal)
    return [] if s is None else [np.asarray(e) for e in s.discrete]


def _colorbar(fig, rect):
    cax = fig.add_axes(rect)
    sm = plt.cm.ScalarMappable(cmap="viridis", norm=plt.Normalize(0, 45))
    fig.colorbar(sm, cax=cax, label="height above the bare strut surface (µm)")


def single_denticle(d: str, patch: trimesh.Trimesh) -> trimesh.Trimesh | None:
    """One denticle on a short piece of strut, local frame (x along strut, y across, z height; mm).
    Parametric designs: the exact template from pipeline/geometry.py on a flat strut block.
    Sanhita's CAD: the crown nearest the patch centre, cut out of the real geometry."""
    p = design_params(d)
    if p is not None:
        import geometry as geo
        lv, lf = geo.denticle_local(p)
        L = p.length_um / 1e3
        den = mf.Manifold(mf.Mesh(vert_properties=lv.astype(np.float32), tri_verts=lf.astype(np.uint32)))
        block = mf.Manifold.cube([L + 0.04, 0.10, 0.02]).translate([-(L + 0.04) / 2, -0.05, -0.02])
        out = (den + block).to_mesh()
        return trimesh.Trimesh(np.asarray(out.vert_properties)[:, :3], np.asarray(out.tri_verts), process=True)
    xs, ys, Z = heightmap(patch)
    if Z.max() < 3:
        return None
    (x0, x1), _, _ = central_crown(xs, ys, Z)
    cx, hl = 0.5 * (x0 + x1), 0.5 * (x1 - x0) + 0.010
    m = mf.Manifold(mf.Mesh(vert_properties=(patch.vertices - [cx, 0, 0]).astype(np.float32),
                            tri_verts=patch.faces.astype(np.uint32)))
    box = mf.Manifold.cube([2 * hl, 2 * HALF_WID, 0.04 + 0.06]).translate([-hl, -HALF_WID, -0.04])
    out = (m ^ box).to_mesh()
    tm = trimesh.Trimesh(np.asarray(out.vert_properties)[:, :3], np.asarray(out.tri_verts), process=True)
    return tm


def main():
    os.makedirs(OUT, exist_ok=True)
    patches, ones, rows = {}, {}, []
    for d in DESIGNS:
        full = trimesh.load(os.path.join(GEO, f"{d}.stl"))
        patch = crop(full)
        patches[d] = patch
        ones[d] = single_denticle(d, patch)
        patch.export(os.path.join(OUT, f"{d}_strut_patch.stl"))
        if ones[d] is not None:
            ones[d].export(os.path.join(OUT, f"{d}_single_denticle.stl"))
        rows.append(specs(d, full, patch))
        print(d, "patch", len(patch.faces), "faces, watertight", patch.is_watertight)

    order = ["design", "label", "source", "max_height_um", "design_height_um", "denticle_length_um",
             "denticle_width_um", "spacing_along_strut_um", "measured_spacing_um", "strut_top_covered_pct", "riblets_per_denticle",
             "orientation", "denticles_in_sector", "denticle_surface_mm2", "surface_facing_lumen_pct",
             "undercut_surface_pct", "upstream_facing_pct", "strut_volume_mm3"]
    with open(os.path.join(OUT, "design_specs.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=order)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in order})

    flow = flow_dir_local()
    # ---- 1. strut patches, same camera --------------------------------------
    cam = _cam(patches["bare"], az=-60, el=35, dist=0.60)
    fig, axs = plt.subplots(2, 2, figsize=(16, 10.5))
    for ax, d in zip(axs.ravel(), DESIGNS):
        ax.imshow(_render(patches[d], cam, flow=flow))
        ax.set_axis_off()
        ax.set_title(LABEL[d], fontsize=14)
    fig.suptitle("The same 0.42 mm strut segment cut from each CFD geometry. True scale; red arrow = blood-flow "
                 "direction (the strut runs at ~23° to the vessel axis)", fontsize=12)
    plt.tight_layout(rect=(0, 0, 0.93, 0.97))
    _colorbar(fig, [0.94, 0.25, 0.012, 0.5])
    fig.savefig(os.path.join(OUT, "designs_3d.png"), dpi=110)
    plt.close(fig)

    # ---- 2. single denticle sheet --------------------------------------------
    tex = [d for d in DESIGNS if ones[d] is not None]
    fig = plt.figure(figsize=(19, 4.4 * len(tex)))
    gs = fig.add_gridspec(len(tex), 4, width_ratios=[1.3, 1.05, 1.1, 1.1], wspace=0.28, hspace=0.5)
    for i, d in enumerate(tex):
        m = ones[d]
        v, tri = m.vertices, m.faces
        ax = fig.add_subplot(gs[i, 0])
        ax.imshow(_render(m, _cam(m, az=-65, el=30, dist=0.30), size=(720, 520), flat=True))
        ax.set_axis_off()
        ax.set_title(f"{LABEL[d]}\n3D close-up of one denticle", fontsize=11, loc="left")
        ax = fig.add_subplot(gs[i, 1])
        hc = v[tri, 2].mean(1) * 1e3
        top = m.face_normals[:, 2] > 0.05
        sel = (hc > 2.0) & top
        ax.tripcolor(v[:, 0] * 1e3, v[:, 1] * 1e3, tri[sel], facecolors=hc[sel], cmap="viridis",
                     vmin=0, vmax=45, shading="flat")
        ax.set_aspect("equal")
        ax.set_xlim(v[:, 0].min() * 1e3, v[:, 0].max() * 1e3)
        ax.set_ylim(-55, 55)
        ax.set_xlabel("along strut (µm)  → downstream end of strut")
        ax.set_ylabel("across strut (µm)")
        ax.set_title("top view (looking out from the lumen)", fontsize=10)
        x0, y0 = v[:, 0].min() * 1e3 + 8, 45
        ax.annotate("", xy=(x0 + 35 * flow[0], y0 + 35 * flow[1]), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", color="crimson", lw=2))
        ax.text(x0, y0 + 4, "flow", color="crimson", fontsize=8)
        peak = v[np.argmax(v[:, 2])]
        for j, (normal, xi, lab) in enumerate((((0, 1, 0), 0, "along strut"), ((1, 0, 0), 1, "across strut"))):
            ax = fig.add_subplot(gs[i, 2 + j])
            for e in _section(m, peak, normal):
                ax.fill(e[:, xi] * 1e3, e[:, 2] * 1e3, color="0.6", ec="k", lw=0.8)
            ax.axhline(0, color="tab:blue", ls="--", lw=0.9)
            ax.set_aspect("equal")
            ax.set_ylim(-12, 52)
            ax.set_xlim(-75 if xi == 0 else -55, 75 if xi == 0 else 55)
            ax.set_xlabel(f"{lab} (µm)")
            ax.set_ylabel("height (µm)")
            note = ("\ncrown looks detached: its stalk is outside this cut" if (d == "student_sector" and xi == 1)
                    else "")
            ax.set_title(f"cut {lab} through the highest point\n(dashed = bare strut surface, lumen above){note}",
                         fontsize=9)
    _colorbar(fig, [0.915, 0.3, 0.008, 0.4])
    fig.savefig(os.path.join(OUT, "single_denticle.png"), dpi=100, bbox_inches="tight")
    plt.close(fig)

    # ---- 3. crest profiles along the strut, all designs ----------------------
    col = {"student_sector": "tab:orange", "D3_short": "tab:green", "D4_dense": "tab:blue", "bare": "0.4"}
    fig, axs = plt.subplots(2, 1, figsize=(15, 7.5))
    for d in DESIGNS:
        xs, ys, Z = heightmap(patches[d])
        axs[0].plot(xs * 1e3, Z.max(1), color=col[d], lw=1.4, label=LABEL[d])
        for k, e in enumerate(_section(patches[d], (0, 0, 0), (0, 1, 0))):
            axs[1].plot(e[:, 0] * 1e3, height_um(e), color=col[d], lw=1.1, label=LABEL[d] if k == 0 else None)
    axs[0].set_title("crest line: highest point across the strut width, along the strut", fontsize=10, loc="left")
    axs[1].set_title("cut along the strut centreline (shows the stalks under Sanhita's crowns)", fontsize=10,
                     loc="left")
    for ax in axs:
        ax.set_xlabel("along strut (µm)  → downstream")
        ax.set_ylabel("height above bare strut (µm)")
        ax.set_aspect("equal")
        ax.set_ylim(-5, 50)
        ax.set_xlim(-HALF_LEN * 1e3, HALF_LEN * 1e3)
        ax.axhline(0, color="k", lw=0.5, ls=":")
    axs[0].legend(fontsize=9, loc="upper right", ncol=2)
    plt.tight_layout()
    fig.savefig(os.path.join(OUT, "profiles.png"), dpi=110)
    plt.close(fig)

    # ---- 4. turntables ---------------------------------------------------------
    for d in DESIGNS[:3]:
        frames = []
        for az in np.linspace(0, 360, 36, endpoint=False):
            im = _render(patches[d], _cam(patches["bare"], az=az - 60, el=32, dist=0.58), size=(720, 460), flow=flow)
            frames.append(im.convert("RGB").quantize(colors=128, method=Image.Quantize.MEDIANCUT))
        frames[0].save(os.path.join(OUT, f"turntable_{d}.gif"), save_all=True, append_images=frames[1:],
                       duration=110, loop=0, optimize=True)
    print("written to", OUT)


if __name__ == "__main__":
    main()
