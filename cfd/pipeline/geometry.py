"""Geometry stage: build clean, watertight stent surfaces and the artery lumen.

All geometry is in millimetres (the units of the CAD files). The mesh is
converted to metres after meshing (see case.py).

Coordinate system (same as the repo STL files):
    x      = stent axis = flow direction
    (y, z) = cross-section; theta = atan2(z, y)
    Strut luminal (inner) surface at r = 1.50 mm, abluminal (outer) at r = 1.60 mm.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import manifold3d as mf
import numpy as np
import trimesh
from scipy.spatial import cKDTree
from shapely import contains_xy
from shapely.geometry import Polygon
from shapely.ops import unary_union

R_LUMINAL = 1.50   # strut inner radius (mm)
R_ABLUMINAL = 1.60  # strut outer radius (mm)

# Map extrusion frame (u, v, w) -> STL frame (x=w, y=u, z=v)
_W_TO_X = np.array([[0.0, 0.0, 1.0, 0.0],
                    [1.0, 0.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0, 0.0]])


# --------------------------------------------------------------------------
# trimesh <-> manifold helpers
# --------------------------------------------------------------------------
def to_manifold(tm: trimesh.Trimesh) -> mf.Manifold:
    mesh = mf.Mesh(vert_properties=np.asarray(tm.vertices, dtype=np.float32),
                   tri_verts=np.asarray(tm.faces, dtype=np.uint32))
    m = mf.Manifold(mesh)
    if m.status() != mf.Error.NoError:
        raise ValueError(f"mesh is not a valid closed manifold: {m.status()}")
    return m


def to_trimesh(m: mf.Manifold) -> trimesh.Trimesh:
    mesh = m.to_mesh()
    return trimesh.Trimesh(vertices=np.asarray(mesh.vert_properties)[:, :3],
                           faces=np.asarray(mesh.tri_verts), process=False)


def load_solid(path: str) -> mf.Manifold:
    """Load an STL made of (possibly overlapping, possibly inside-out) closed
    bodies and return their boolean union as one valid solid."""
    tm = trimesh.load(path, process=True)
    bodies = tm.split(only_watertight=False)
    parts = []
    for b in bodies:
        if not b.is_watertight:
            raise ValueError(f"{path}: a body is not watertight; cannot repair automatically")
        if b.volume < 0:          # repo stent files are inside-out
            b.invert()
        parts.append(to_manifold(b))
    return mf.Manifold.batch_boolean(parts, mf.OpType.Add)


def _cross_section(contours) -> mf.CrossSection:
    """CrossSection from contours with the Positive fill rule: an explicit argument in manifold3d 3.x,
    the only (default) rule in 4.x, which dropped FillRule."""
    if hasattr(mf, "FillRule"):
        return mf.CrossSection(contours, fillrule=mf.FillRule.Positive)
    return mf.CrossSection(contours)


def drop_fragments(m: mf.Manifold, min_volume: float) -> tuple[mf.Manifold, int]:
    """Remove disconnected pieces smaller than min_volume (mm^3)."""
    pieces = m.decompose()
    keep = [p for p in pieces if p.volume() >= min_volume]
    dropped = len(pieces) - len(keep)
    return mf.Manifold.batch_boolean(keep, mf.OpType.Add), dropped


# --------------------------------------------------------------------------
# Sector window (the region of the stent that is simulated)
# --------------------------------------------------------------------------
@dataclass
class Window:
    x0: float = 1.253          # matches stent_denticle_CFD_sector.stl
    x1: float = 3.760
    theta0_deg: float = -20.0
    theta1_deg: float = 100.0

    def solid(self, r_out: float = 2.5, n_arc: int = 480) -> mf.Manifold:
        t = np.radians(np.linspace(self.theta0_deg, self.theta1_deg, n_arc))
        poly = [(0.0, 0.0)] + [(r_out * math.cos(a), r_out * math.sin(a)) for a in t]
        cs = mf.CrossSection([poly])
        ext = mf.Manifold.extrude(cs, self.x1 - self.x0)
        return ext.transform(_W_TO_X).translate((self.x0, 0.0, 0.0))


# --------------------------------------------------------------------------
# Parametric shark-denticle generator
# --------------------------------------------------------------------------
@dataclass
class DenticleParams:
    """Dimensions in micrometres. Defaults are measured from Sanhita's
    stent_denticle_CFD_sector.stl (footprint ~100 x 73 um, height ~43 um,
    spacing ~81 um along the strut)."""
    length_um: float = 100.0     # streamwise footprint length
    width_um: float = 70.0       # spanwise footprint width
    height_um: float = 43.0      # crown height above the strut surface
    n_ridges: int = 3            # longitudinal riblets on the crown
    ridge_depth: float = 0.35    # groove depth as a fraction of local height (0 = smooth)
    spacing_um: float = 85.0     # min centre-to-centre spacing along struts
    orientation: str = "strut"   # 'strut' (along strut), 'flow' (axial), 'reverse' or 'helix'
    helix_deg: float = 0.0       # orientation='helix': every denticle at this angle to the vessel axis
                                 # (same sense everywhere, so the texture forms a helix around the lumen)
    trim_to_strut: bool = False  # cut denticles to the strut's footprint (no overhang past the strut edge)
    periodic: bool = False       # make the texture periodic across the sector's side planes (cyclic sides)
    embed_um: float = 5.0        # how far the base is sunk into the strut (for a clean union)
    grid: tuple = (28, 18)       # surface resolution of each denticle (streamwise, spanwise)


def denticle_local(p: DenticleParams) -> tuple[np.ndarray, np.ndarray]:
    """Closed triangle mesh of one denticle in local coords (a, b, c) in mm:
    a = streamwise, b = spanwise, c = height (outward from strut surface).
    Shield-shaped crown, blunt upstream edge, pointed downstream tip, ridges."""
    L, W, H = p.length_um / 1e3, p.width_um / 1e3, p.height_um / 1e3
    e = p.embed_um / 1e3
    nu, nv = p.grid
    P, Q = np.meshgrid(np.linspace(0.0, 1.0, nu), np.linspace(-1.0, 1.0, nv), indexing="ij")

    width = np.maximum(0.06, np.sin(np.pi * np.clip(P, 0, 1) ** 0.8) ** 0.55)  # shield outline
    env_s = np.sin(np.pi * P ** 0.85) ** 0.5 * (0.55 + 0.45 * P)                 # rises downstream
    env_s /= env_s.max()
    env_q = np.sqrt(np.clip(1.0 - Q ** 2, 0.0, 1.0))
    if p.n_ridges > 0 and p.ridge_depth > 0:
        ridge = 1.0 - p.ridge_depth * np.sin(np.pi * (p.n_ridges * (Q + 1.0) / 2.0 - 0.5)) ** 2
    else:
        ridge = np.ones_like(Q)

    a = L * (P - 0.5)
    b = 0.5 * W * Q * width
    c_top = H * env_s * env_q * ridge
    top = np.stack([a, b, c_top], -1).reshape(-1, 3)
    bot = np.stack([a, b, np.full_like(a, -e)], -1).reshape(-1, 3)
    verts = np.vstack([top, bot])
    nt = nu * nv

    def idx(i, j, base=0):
        return base + i * nv + j

    faces = []
    for i in range(nu - 1):
        for j in range(nv - 1):
            a0, a1, a2, a3 = idx(i, j), idx(i + 1, j), idx(i + 1, j + 1), idx(i, j + 1)
            faces += [(a0, a1, a2), (a0, a2, a3)]                      # top (normal +c)
            b0, b1, b2, b3 = (k + nt for k in (a0, a1, a2, a3))
            faces += [(b0, b2, b1), (b0, b3, b2)]                      # bottom (normal -c)
    ring = ([idx(i, 0) for i in range(nu)] + [idx(nu - 1, j) for j in range(1, nv)]
            + [idx(i, nv - 1) for i in range(nu - 2, -1, -1)] + [idx(0, j) for j in range(nv - 2, 0, -1)])
    for k in range(len(ring)):
        t0, t1 = ring[k], ring[(k + 1) % len(ring)]
        faces += [(t0, t1 + nt, t1), (t0, t0 + nt, t1 + nt)]
    tm = trimesh.Trimesh(verts, np.array(faces), process=True)
    if tm.volume < 0:
        tm.invert()
    assert tm.is_watertight, "denticle template is not watertight"
    return np.asarray(tm.vertices), np.asarray(tm.faces)


def _luminal_polygon(stent: trimesh.Trimesh, r_luminal: float | None = None) -> Polygon:
    """Unrolled (x, s = R*theta) outline of the strut luminal surface (at r_luminal, default
    R_LUMINAL; pass the inner radius for thickened struts)."""
    r_lum = R_LUMINAL if r_luminal is None else r_luminal
    fc = stent.triangles_center
    rc = np.hypot(fc[:, 1], fc[:, 2])
    n = stent.face_normals
    radial = (n[:, 1] * fc[:, 1] + n[:, 2] * fc[:, 2]) / rc
    sel = (np.abs(rc - r_lum) < 2e-3) & (radial < -0.98)
    tri = stent.vertices[stent.faces[sel]]
    s = R_LUMINAL * np.arctan2(tri[..., 2], tri[..., 1])
    polys = [Polygon(np.c_[tri[k, :, 0], s[k]]) for k in range(len(tri))]
    return unary_union([p.buffer(1e-5) for p in polys if p.area > 0])


def place_denticles(stent: trimesh.Trimesh, p: DenticleParams, win: Window,
                    grid_step: float = 0.002) -> np.ndarray:
    """Return (N, 3) array of (x, s, phi): denticle centres on the strut
    centreline (unrolled coords, mm) and their orientation angle phi (rad)."""
    poly = _luminal_polygon(stent)
    minx, mins, maxx, maxs = poly.bounds
    X, S = np.meshgrid(np.arange(minx, maxx, grid_step), np.arange(mins, maxs, grid_step), indexing="ij")
    X, S = X.ravel(), S.ravel()
    inside = contains_xy(poly, X, S)
    X, S = X[inside], S[inside]
    # distance to the strut edge; keep the centreline band
    bnd = np.asarray(poly.boundary.segmentize(grid_step / 2).coords if poly.geom_type == "Polygon"
                     else np.vstack([np.asarray(g.boundary.segmentize(grid_step / 2).coords) for g in poly.geoms]))
    d, _ = cKDTree(bnd).query(np.c_[X, S])
    band = d >= 0.8 * np.percentile(d, 99)
    C = np.c_[X[band], S[band]]
    # keep only centres inside the window (denticles straddling the edge get clipped later)
    s0, s1 = R_LUMINAL * math.radians(win.theta0_deg), R_LUMINAL * math.radians(win.theta1_deg)
    C = C[(C[:, 0] > win.x0) & (C[:, 0] < win.x1) & (C[:, 1] > s0) & (C[:, 1] < s1)]
    # greedy Poisson-disk selection along the band
    sp = p.spacing_um / 1e3
    if p.periodic:
        # distances wrap around the sector's circumferential period, so spacing is also
        # respected across the seam where the cyclic side planes meet
        per = s1 - s0
        Cw = np.c_[C[:, 0] - win.x0, np.mod(C[:, 1] - s0, per)]
        sel_tree = cKDTree(Cw, boxsize=[1e3, per])
    else:
        Cw = C
        sel_tree = cKDTree(C)
    order = np.lexsort((C[:, 1], C[:, 0]))
    taken = np.zeros(len(C), bool)
    blocked = np.zeros(len(C), bool)
    for k in order:
        if blocked[k]:
            continue
        taken[k] = True
        blocked[sel_tree.query_ball_point(Cw[k], sp)] = True
    centres = C[taken]
    tree = cKDTree(C)
    # local strut direction from centreline points nearby (PCA)
    out = []
    for cx, cs in centres:
        if p.orientation == "helix":
            out.append((cx, cs, math.radians(p.helix_deg)))
            continue
        nb = C[tree.query_ball_point((cx, cs), 0.06)]
        if p.orientation == "flow" or len(nb) < 3:
            phi = 0.0
        else:
            w, V = np.linalg.eigh(np.cov((nb - nb.mean(0)).T))
            dvec = V[:, np.argmax(w)]
            if dvec[0] < 0:
                dvec = -dvec               # always point downstream
            phi = math.atan2(dvec[1], dvec[0])
        if p.orientation == "reverse":
            phi += math.pi
        out.append((cx, cs, phi))
    return np.array(out)


def build_denticles(placements: np.ndarray, p: DenticleParams) -> list[mf.Manifold]:
    lv, lf = denticle_local(p)
    a, b, c = lv[:, 0], lv[:, 1], lv[:, 2]
    parts = []
    for cx, cs, phi in placements:
        x = cx + a * math.cos(phi) - b * math.sin(phi)
        s = cs + a * math.sin(phi) + b * math.cos(phi)
        r = R_LUMINAL - c                    # crown points inward, into the lumen
        th = s / R_LUMINAL
        v = np.c_[x, r * np.cos(th), r * np.sin(th)]
        parts.append(to_manifold(trimesh.Trimesh(v, lf, process=False)))
    return parts


# --------------------------------------------------------------------------
# High-level builders
# --------------------------------------------------------------------------
@dataclass
class StentResult:
    mesh: trimesh.Trimesh
    info: dict = field(default_factory=dict)


def bare_sector(stent_stl: str, win: Window) -> StentResult:
    full = load_solid(stent_stl)
    cut = full ^ win.solid()            # boolean intersection
    cut, dropped = drop_fragments(cut, 1e-3)
    tm = to_trimesh(cut)
    return StentResult(tm, {"source": stent_stl, "fragments_removed": dropped})


def thickened_sector(bare: StentResult, added_um: float) -> StentResult:
    """Height-matched control: the same bare stent with every strut made
    `added_um` thicker, by moving the luminal face radially inward. The
    abluminal face (r = 1.60 mm, in the artery wall) and strut paths are unchanged."""
    v = bare.mesh.vertices.copy()
    r = np.hypot(v[:, 1], v[:, 2])
    t = R_ABLUMINAL - R_LUMINAL
    h = added_um / 1e3
    r_new = R_ABLUMINAL - (R_ABLUMINAL - r) * (t + h) / t
    v[:, 1:] *= (r_new / r)[:, None]
    tm = trimesh.Trimesh(v, bare.mesh.faces.copy(), process=False)
    assert tm.is_watertight
    return StentResult(tm, {"strut_thickness_um": 1e3 * t + added_um, "added_um": added_um})


@dataclass
class FairingParams:
    """Faired (streamlined) strut cross-section. Dimensions in micrometres.
    The strut footprint and the 100 um thickness at the centreline are unchanged;
    only the luminal edges are reshaped, so the comparison isolates shape from height.
      style='round': quarter-circle shoulder of radius `radius_um` on every luminal edge;
                     the side wall below it stays vertical.
      style='taper': smooth cosine taper over `taper_um` from the edge to the full
                     thickness; at the edge the strut is `edge_thickness_um` thick, i.e.
                     below the artery wall (10 um), so it meets the wall with no step.
    fillet_um > 0 adds a concave base fillet of that radius OUTSIDE the footprint, on every
    strut side: it curves from the side wall down to the artery wall and meets it tangentially,
    so there is no 90 deg corner at the strut base. This adds metal and widens the footprint.
    Outside the footprint the fillet reaches only 3 um into the artery wall.
    It starts `fillet_overlap_um` inside the footprint, so it meets the side wall at a ~160 deg
    angle rather than tangentially, which keeps the boolean union robust.
    inset_fillet_um > 0 carves a concave base fillet of that radius INTO the strut instead, so
    the footprint stays 100 um wide: within inset_fillet_um of the edge the strut is no thicker
    than a quarter circle that leaves the artery wall tangentially at the original edge and
    turns vertical inset_fillet_um inside it, where a vertical side wall rises to the rest of
    the profile. It removes metal and leaves the crimped footprint as bare's (optimizer round 2).
    width_um sets the strut width (optimizer round 3). At the nominal 100 um the strut is the CAD
    strut reshaped in place, exactly as before. At any other width the footprint is the CAD
    footprint offset by (width_um - 100) / 2 on each side (about the strut centreline, rounded at
    corners), and the strut is rebuilt as a solid over that footprint whose thickness follows
    thickness(d), with d the distance to the new edge (see widened_sector). Thickness stays 100 um."""
    style: str = "round"
    radius_um: float = 25.0
    taper_um: float = 40.0
    edge_thickness_um: float = 7.0
    fillet_um: float = 0.0
    fillet_overlap_um: float = 2.0
    inset_fillet_um: float = 0.0
    refine_um: float = 5.0        # surface resolution of the reshaped strut
    width_um: float = 100.0       # strut width; 100 = the CAD strut (W_NOMINAL_UM). With width_arm_um set,
                                  # this is the width at the crowns
    thickness_um: float = 100.0   # strut thickness, abluminal to luminal (round 4). The abluminal face stays
                                  # 10 um inside the artery wall, so the strut protrudes thickness_um - 10 um
    width_arm_um: float = 0.0     # round 4: > 0 makes the width vary along each ring, width_um at the crowns
                                  # and width_arm_um at the middle of every arm (see strut_width_at_x)
    # round 5, shark-denticle relief carved into the luminal face (see denticle_relief_um); 0 = smooth
    groove_um: float = 0.0        # depth of a groove running parallel to each strut edge
    groove_width_um: float = 30.0
    groove_pos_um: float = 25.0   # distance of the groove's middle from the strut edge
    scale_um: float = 0.0         # height of the step at the trailing edge of each overlapping scale
    scale_n: int = 10             # scales per ring length (about 111 um each)
    scale_bow_um: float = 35.0    # how far a scale's trailing edge sweeps back from its tip to the strut edge

    def fillet_thickness(self, d_out_mm: np.ndarray, t_wall_mm: float) -> np.ndarray:
        """Strut thickness (from the abluminal face) of the base fillet at distance d_out outside
        its start line: a quarter circle from t_wall + r_f down to t_wall (the artery wall), then
        sloping on below the wall so the fillet's outer edge is buried and never coincides with it."""
        rf = self.fillet_um / 1e3
        d = np.asarray(d_out_mm)
        u = np.clip(d, 0.0, rf)
        h = rf - np.sqrt(np.maximum(rf ** 2 - (rf - u) ** 2, 0.0))
        below = 0.2 * np.maximum(d - rf, 0.0)
        return np.maximum(t_wall_mm + h - below, 8e-3)

    def thickness(self, d_mm: np.ndarray, t_full_mm: float) -> np.ndarray:
        out = self._core_thickness(d_mm, t_full_mm)
        if self.inset_fillet_um > 0:
            out = np.minimum(out, inset_fillet_thickness(d_mm, self.inset_fillet_um / 1e3, t_full_mm / 10.0))
        return out

    def _core_thickness(self, d_mm: np.ndarray, t_full_mm: float) -> np.ndarray:
        d = np.maximum(d_mm, 0.0)
        if self.style == "round":
            rc = self.radius_um / 1e3
            u = np.minimum(d, rc)
            return t_full_mm - rc + np.sqrt(np.maximum(rc ** 2 - (rc - u) ** 2, 0.0))
        if self.style == "taper":
            L, e = self.taper_um / 1e3, self.edge_thickness_um / 1e3
            return e + (t_full_mm - e) * 0.5 * (1.0 - np.cos(np.pi * np.minimum(d / L, 1.0)))
        if self.style == "combo":       # rounded shoulders and a side taper together: the thinner of the two
            out = np.full_like(np.asarray(d, dtype=float), t_full_mm)
            if self.radius_um > 0:
                out = np.minimum(out, FairingParams(style="round", radius_um=self.radius_um).thickness(d_mm, t_full_mm))
            if self.taper_um > 0:
                out = np.minimum(out, FairingParams(style="taper", taper_um=self.taper_um,
                                                    edge_thickness_um=self.edge_thickness_um).thickness(d_mm, t_full_mm))
            return out
        raise ValueError(f"unknown fairing style {self.style}")


SCALE_DROP_UM = 8.0      # axial length of the drop behind each scale


def denticle_relief_um(d_um, u, w_um, q: dict):
    """Depth (um) carved out of the luminal face for a denticle-shaped strut (round 5), at distance d_um
    from the strut edge, fractional ring position u (0 to 1, apex to apex) and local strut width w_um.
      grooves: a cosine groove at a fixed distance from each edge, so on every crown the grooves are
        concentric arcs; they leave two side ridges and a middle keel, a denticle's three riblets.
      scales: the crown of each scale climbs downstream by scale_um and drops at a trailing edge that
        points downstream (swept back toward the strut edges), like overlapping denticles.
    Metal is only removed, so the strut is never thicker than the smooth one it is based on."""
    d_um, u, w_um = (np.asarray(v, dtype=float) for v in (d_um, u, w_um))
    out = np.zeros(np.broadcast(d_um, u, w_um).shape)
    g, gw = q.get("groove_um", 0.0), q.get("groove_width_um", 30.0)
    if g > 0:
        z = np.clip(np.abs(d_um - q.get("groove_pos_um", 25.0)) / (gw / 2), 0.0, 1.0)
        out = out + g * 0.5 * (1.0 + np.cos(np.pi * z))
    h = q.get("scale_um", 0.0)
    if h > 0:
        n = q.get("scale_n", 10); L = 1e3 * RING_LEN_MM / n
        c = np.clip(1.0 - d_um / (w_um / 2), 0.0, 1.0)                 # 0 centreline, 1 strut edge
        xi = np.mod(u * n + q.get("scale_bow_um", 35.0) / L * c ** 2, 1.0)
        f = 1.0 - SCALE_DROP_UM / L
        out = out + h * np.where(xi < f, 1.0 - xi / f, (xi - f) / (1.0 - f))
    return out


def inset_fillet_thickness(d_mm, rf_mm: float, t_wall_mm: float) -> np.ndarray:
    """Upper bound on strut thickness from an inset base fillet of radius rf: t_wall at the edge
    (flush with the artery wall), a concave quarter circle up to t_wall + rf at d = rf, and no
    limit beyond (the side wall there is vertical)."""
    d = np.maximum(np.asarray(d_mm, dtype=float), 0.0)
    u = np.minimum(d, rf_mm)
    h = t_wall_mm + rf_mm - np.sqrt(np.maximum(rf_mm ** 2 - u ** 2, 0.0))
    return np.where(d < rf_mm, h, np.inf)


W_NOMINAL_UM = 100.0   # strut width of stent fr.stl: the largest distance to a strut edge is 50 um


def faired_sector(stent_stl: str, bare: StentResult, p: FairingParams, win: Window) -> StentResult:
    """Bare sector with faired struts. Every vertex is moved radially within its own
    strut column: r = R_ABLUMINAL - xi * T(d), where xi is its original fractional depth
    (0 = abluminal, 1 = luminal) and T(d) the new local thickness as a function of the
    in-plane distance d to the strut edge. The abluminal face and footprint are unchanged.
    A width other than the nominal 100 um goes to widened_sector instead."""
    if abs(p.width_um - W_NOMINAL_UM) > 1e-9 or abs(p.thickness_um - 100.0) > 1e-9 or p.width_arm_um > 0 \
            or p.groove_um > 0 or p.scale_um > 0:
        return widened_sector(stent_stl, bare, p, win)
    # strut edges from a padded window, so the sector's cut lines are not mistaken for edges
    pad = Window(win.x0 - 0.3, win.x1 + 0.3, win.theta0_deg - 20.0, win.theta1_deg + 20.0)
    padded = to_trimesh(load_solid(stent_stl) ^ pad.solid())
    poly = _luminal_polygon(padded)
    gs = list(poly.geoms) if poly.geom_type != "Polygon" else [poly]
    rings = [r for g in gs for r in [g.exterior, *g.interiors]]
    edge_pts = np.vstack([np.asarray(r.segmentize(2.5e-4).coords) for r in rings])
    tree = cKDTree(edge_pts)
    t_full = R_ABLUMINAL - R_LUMINAL

    def warp(v: np.ndarray) -> np.ndarray:
        v = np.array(v, dtype=np.float64)
        r = np.hypot(v[:, 1], v[:, 2])
        th = np.arctan2(v[:, 2], v[:, 1])
        d, _ = tree.query(np.c_[v[:, 0], R_LUMINAL * th])
        xi = np.clip((R_ABLUMINAL - r) / t_full, 0.0, 1.0)
        r_new = R_ABLUMINAL - xi * p.thickness(d, t_full)
        r_new = np.where(r > R_ABLUMINAL, r, r_new)        # leave the abluminal facets alone
        v[:, 1] = r_new * np.cos(th)
        v[:, 2] = r_new * np.sin(th)
        return v

    m = to_manifold(bare.mesh).refine_to_length(p.refine_um / 1e3)
    m = m.warp_batch(warp).simplify(2e-4)
    if m.status() != mf.Error.NoError:
        raise ValueError(f"faired strut is not a valid solid: {m.status()}")
    info = {"fairing": p.__dict__}
    if p.fillet_um > 0:
        band = _fillet_band(poly, tree, p)
        m = (m + band) ^ win.solid()
        m, info["fragments_removed"] = drop_fragments(m, 1e-3)
        m = m.simplify(2e-4)
        if m.status() != mf.Error.NoError:
            raise ValueError(f"filleted strut is not a valid solid: {m.status()}")
        wall_r = R_ABLUMINAL - (R_ABLUMINAL - R_LUMINAL) / 10.0      # artery wall, 10 um above abluminal
        foot = poly.buffer((p.fillet_um - p.fillet_overlap_um) / 1e3)
        info["footprint_change_pct"] = 100.0 * (foot.area / poly.area - 1.0)
        info["artery_wall_r_mm"] = wall_r
    tm = to_trimesh(m)
    info["volume_change_pct"] = 100.0 * (tm.volume / bare.mesh.volume - 1.0)
    return StentResult(tm, info)


# Round 4 (18 Dec 2026): strut width that varies along each ring. Measured on stent fr.stl (unrolled
# luminal footprint, cfd/opt/round4_measure.py): the crown apexes on the strut centreline of the ring
# that starts in the CFD sector are at x = 1.3249 mm (left crowns) and 2.4357 mm (right crowns); rings
# repeat every 1.2530 mm. u = (x - left apex) / ring length runs 0 to 1 across a ring.
RING_X0_MM, RING_LEN_MM, RING_PITCH_MM = 1.3249, 1.1108, 1.2530
CROWN_ZONE_U = 0.08      # u within this of a ring end keeps the crown width (the crown arc ends near
                         # u = 0.04; the extra ~50 um covers the start of the arm, where the bending
                         # moment is still above 85% of the crown's)


def strut_width_at_u(u, w_crown_um: float, w_arm_um: float):
    """Strut width (um) at fractional ring position u: w_crown in the crown zones (u < CROWN_ZONE_U or
    u > 1 - CROWN_ZONE_U, and outside the ring, i.e. at the connectors), falling linearly to w_arm at
    the middle of the arm (u = 0.5). The crown's bending moment falls linearly from the crown to zero
    at mid-arm, so the arm needs less width there for the same stress."""
    u = np.asarray(u, dtype=float)
    a = np.clip((np.abs(u - 0.5)) / (0.5 - CROWN_ZONE_U), 0.0, 1.0)
    w = w_arm_um + (w_crown_um - w_arm_um) * a
    return np.where((u < 0.0) | (u > 1.0), w_crown_um, w)


def ring_u(x_mm):
    """Fractional ring position u (0 left crown apex, 1 right) of axial position x (mm) of stent fr.stl."""
    x = np.asarray(x_mm, dtype=float)
    k = np.floor((x - RING_X0_MM) / RING_PITCH_MM)
    return (x - RING_X0_MM - k * RING_PITCH_MM) / RING_LEN_MM


def strut_width_at_x(x_mm, w_crown_um: float, w_arm_um: float):
    """strut_width_at_u at axial position x (mm) of the CFD geometry (stent fr.stl rings)."""
    return strut_width_at_u(ring_u(x_mm), w_crown_um, w_arm_um)


def level_set_polygon(xs, ys, f):
    """Polygon {f <= 0} from a field f sampled on the grid xs (columns) by ys (rows): marching squares
    (skimage) at level 0, with the grid border forced outside so every contour closes; rings are
    combined by even-odd fill (symmetric difference), which gives holes their right sense."""
    from skimage import measure
    from shapely.geometry import Polygon
    g = np.array(f, dtype=float)
    g[0, :] = g[-1, :] = g[:, 0] = g[:, -1] = abs(np.nanmax(g)) + 1.0
    out = None
    for c in measure.find_contours(g, 0.0):
        if len(c) < 4:
            continue
        ring = Polygon(np.c_[np.interp(c[:, 1], np.arange(len(xs)), xs), np.interp(c[:, 0], np.arange(len(ys)), ys)]).buffer(0)
        if ring.area <= 0:
            continue
        out = ring if out is None else out.symmetric_difference(ring)
    return out


def variable_width_footprint(poly0, w_crown_um: float, w_arm_um: float, step_mm: float = 0.002):
    """CAD footprint poly0 (100 um struts) re-drawn with the round 4 variable width: a point belongs to
    the strut if its signed distance to poly0's edge (positive outside) is at most (w(x) - 100) / 2,
    with w(x) from strut_width_at_x at the point's own axial position. For a 100 um strut that is the
    same as 'within w(x) / 2 of the centreline', the rule crown_fea.footprint uses."""
    import shapely
    x0, y0, x1, y1 = poly0.bounds
    pad = max(w_crown_um, 100.0) / 2e3 + 4 * step_mm
    xs = np.arange(x0 - pad, x1 + pad, step_mm); ys = np.arange(y0 - pad, y1 + pad, step_mm)
    X, Y = np.meshgrid(xs, ys)
    gs = list(poly0.geoms) if poly0.geom_type != "Polygon" else [poly0]
    rings = [r for g in gs for r in [g.exterior, *g.interiors]]
    tree = cKDTree(np.vstack([np.asarray(r.segmentize(2.5e-4).coords) for r in rings]))
    dist, _ = tree.query(np.c_[X.ravel(), Y.ravel()], workers=-1)
    inside = shapely.contains_xy(poly0, X.ravel(), Y.ravel())
    sd = np.where(inside, -dist, dist).reshape(X.shape)
    half_extra = (strut_width_at_x(X, w_crown_um, w_arm_um) - W_NOMINAL_UM) / 2e3
    return level_set_polygon(xs, ys, sd - half_extra)


def _strut_footprint(stent_stl: str, win: Window, width_um: float, width_arm_um: float = 0.0):
    """Unrolled strut footprint (x, s = R_LUMINAL * theta) over a window padded past the sector,
    offset to strut width width_um, a KD-tree of points on its edges (2.5e-4 mm apart), and the
    nominal (CAD) footprint."""
    pad = Window(win.x0 - 0.3, win.x1 + 0.3, win.theta0_deg - 20.0, win.theta1_deg + 20.0)
    padded = to_trimesh(load_solid(stent_stl) ^ pad.solid())
    poly0 = poly = _luminal_polygon(padded)
    dw = (width_um - W_NOMINAL_UM) / 2e3
    if width_arm_um > 0:
        poly = variable_width_footprint(poly0, width_um, width_arm_um).simplify(2e-4)
    elif abs(dw) > 0:
        poly = poly.buffer(dw, quad_segs=16).simplify(2e-4)
    gs = list(poly.geoms) if poly.geom_type != "Polygon" else [poly]
    rings = [r for g in gs for r in [g.exterior, *g.interiors]]
    edge_pts = np.vstack([np.asarray(r.segmentize(2.5e-4).coords) for r in rings])
    return poly, cKDTree(edge_pts), poly0


def widened_sector(stent_stl: str, bare: StentResult, p: FairingParams, win: Window,
                   depth_mm: float = 0.01, reference: bool = False) -> StentResult:
    """Sector with struts of width p.width_um (optimizer round 3). The CAD footprint (stent fr.stl,
    100 um struts) is offset by (width - 100) / 2 on each side and the strut is rebuilt as a height
    field over it: the footprint is extruded, refined to p.refine_um and every vertex lifted to
    r = R_ABLUMINAL - zeta * T(d), with zeta its fractional height (0 abluminal, 1 luminal), d its
    distance to the new strut edge and T = p.thickness. The side walls stay radial, the abluminal
    face stays at R_ABLUMINAL (10 um inside the artery wall) and the thickness at the centreline
    stays 100 um. Outside base fillets (p.fillet_um) are added around the new footprint.
    Called with p.width_um = 100 it rebuilds the CAD strut the same way (used only as a check of
    this builder and as the metal reference; faired_sector keeps the original in-place reshaping
    at 100 um). info["volume_change_pct"] is against bare rebuilt by this builder (see below)."""
    from shapely.geometry.polygon import orient
    poly, tree, poly0 = _strut_footprint(stent_stl, win, p.width_um, p.width_arm_um)
    gs = list(poly.geoms) if poly.geom_type != "Polygon" else [poly]
    contours = []
    for g in gs:
        g = orient(g, 1.0)                                  # exterior CCW, holes CW
        contours += [np.asarray(g.exterior.coords)[:-1]] + [np.asarray(r.coords)[:-1] for r in g.interiors]
    cs = _cross_section([c.tolist() for c in contours])
    m = mf.Manifold.extrude(cs, depth_mm).refine_to_length(p.refine_um / 1e3)
    t_full = p.thickness_um / 1e3          # 100 um (R_ABLUMINAL - R_LUMINAL) unless round 4 sets it

    def warp(v: np.ndarray) -> np.ndarray:
        v = np.array(v, dtype=np.float64)
        x, s, zeta = v[:, 0], v[:, 1], np.clip(v[:, 2] / depth_mm, 0.0, 1.0)
        d, _ = tree.query(np.c_[x, s])
        T = p.thickness(d, t_full)
        if p.groove_um > 0 or p.scale_um > 0:
            w = strut_width_at_x(x, p.width_um, p.width_arm_um or p.width_um)
            T = T - denticle_relief_um(1e3 * d, ring_u(x), w, p.__dict__) / 1e3
        r = R_ABLUMINAL - zeta * T
        th = s / R_LUMINAL
        return np.c_[x, r * np.cos(th), r * np.sin(th)]

    m = m.warp_batch(warp)
    if m.status() != mf.Error.NoError:
        raise ValueError(f"widened strut is not a valid solid: {m.status()}")
    info = {"fairing": dict(p.__dict__), "builder": "widened_sector",
            "footprint_change_pct": 100.0 * (poly.area / poly0.area - 1.0)}
    if p.fillet_um > 0:
        m = m + _fillet_band(poly, tree, p)
    m = m ^ win.solid()
    m, info["fragments_removed"] = drop_fragments(m, 1e-3)
    m = m.simplify(2e-4)
    if m.status() != mf.Error.NoError:
        raise ValueError(f"widened strut is not a valid solid: {m.status()}")
    tm = to_trimesh(m)
    info["volume_change_vs_cad_bare_pct"] = 100.0 * (tm.volume / bare.mesh.volume - 1.0)
    if reference:
        return StentResult(tm, info)
    # The CAD struts' side walls lean slightly (the strut keeps about the same width in mm through
    # its thickness), while the rebuilt walls are radial, as a laser cut through the tube makes
    # them; that alone adds about 2.7% metal at 100 um. Metal change is therefore measured against
    # bare rebuilt the same way, so it compares shapes, not the two ways of building them.
    key = (stent_stl, win.x0, win.x1, win.theta0_deg, win.theta1_deg, p.refine_um)
    if key not in _REBUILT_BARE_VOLUME:
        ref = FairingParams(style="combo", radius_um=0.0, taper_um=0.0, width_um=W_NOMINAL_UM, refine_um=p.refine_um)
        _REBUILT_BARE_VOLUME[key] = widened_sector(stent_stl, bare, ref, win, reference=True).mesh.volume
    info["rebuilt_bare_volume_mm3"] = _REBUILT_BARE_VOLUME[key]
    info["volume_change_pct"] = 100.0 * (tm.volume / _REBUILT_BARE_VOLUME[key] - 1.0)
    return StentResult(tm, info)


_REBUILT_BARE_VOLUME = {}


def _fillet_band(poly, tree: cKDTree, p: FairingParams, depth_mm: float = 0.01) -> mf.Manifold:
    """Solid band around every strut edge, from 10 um inside the footprint to fillet + 15 um
    outside it, whose luminal surface is the base fillet (FairingParams.fillet_thickness).
    Built flat in unrolled (x, s) coordinates, extruded, refined and wrapped onto the cylinder."""
    from shapely.geometry.polygon import orient
    rf, ov = p.fillet_um / 1e3, p.fillet_overlap_um / 1e3
    band = poly.buffer(rf + 0.015).difference(poly.buffer(-0.010)).simplify(2e-4)
    gs = list(band.geoms) if band.geom_type != "Polygon" else [band]
    contours = []
    for g in gs:
        g = orient(g, 1.0)                                  # exterior CCW, holes CW
        contours += [np.asarray(g.exterior.coords)[:-1]] + [np.asarray(r.coords)[:-1] for r in g.interiors]
    cs = _cross_section([c.tolist() for c in contours])
    m = mf.Manifold.extrude(cs, depth_mm).refine_to_length(p.refine_um / 1e3)
    t_wall = (R_ABLUMINAL - R_LUMINAL) / 10.0                # 10 um: struts sit this far into the wall
    t_in = t_wall + rf                                       # inside the footprint: buried in the strut
    eps = 7e-3          # band floor 3 um inside the artery wall: the fillet adds no buried flange

    def warp(v: np.ndarray) -> np.ndarray:
        v = np.array(v, dtype=np.float64)
        x, s, wn = v[:, 0], v[:, 1], v[:, 2] / depth_mm
        d, _ = tree.query(np.c_[x, s])
        inside = contains_xy(poly, x, s)
        d_out = np.where(inside, -d, d) + ov
        T = np.where(d_out <= 0.0, t_in, p.fillet_thickness(d_out, t_wall))
        r = (R_ABLUMINAL - eps) - wn * (T - eps)
        th = s / R_LUMINAL
        return np.c_[x, r * np.cos(th), r * np.sin(th)]

    out = m.warp_batch(warp)
    if out.status() != mf.Error.NoError:
        raise ValueError(f"fillet band is not a valid solid: {out.status()}")
    return out


def faired_full_stent(stent_stl: str, p: FairingParams) -> StentResult:
    """The whole stent (all rings, 360 deg) with faired struts, for CAD export.
    Same vertex mapping as faired_sector, but the distance to the strut edge is measured
    in 3D to the mesh edges where the luminal face meets a strut side, projected onto the
    luminal cylinder. That avoids the theta = +-180 deg seam of the unrolled polygon."""
    full = to_trimesh(load_solid(stent_stl))
    fc = full.triangles_center
    rc = np.hypot(fc[:, 1], fc[:, 2])
    nrm = full.face_normals
    radial = (nrm[:, 1] * fc[:, 1] + nrm[:, 2] * fc[:, 2]) / rc
    lum = (np.abs(rc - R_LUMINAL) < 2e-3) & (radial < -0.98)
    # the union of the CAD's 64 overlapping bodies leaves ~2,400 sliver triangles (< 4 um2) lying in
    # the luminal face with meaningless normals; classify them by position, or they become false edges
    vr = np.hypot(full.vertices[:, 1], full.vertices[:, 2])
    lum |= np.all(np.abs(vr[full.faces] - R_LUMINAL) < 1e-3, axis=1)
    adj = full.face_adjacency
    border = lum[adj[:, 0]] != lum[adj[:, 1]]
    segs = full.vertices[full.face_adjacency_edges[border]]            # (n, 2, 3)
    n_sub = np.maximum(2, np.ceil(np.linalg.norm(segs[:, 1] - segs[:, 0], axis=1) / 2.5e-4).astype(int))
    pts = np.vstack([np.linspace(a, b, k) for (a, b), k in zip(segs, n_sub)])
    pts[:, 1:] *= (R_LUMINAL / np.hypot(pts[:, 1], pts[:, 2]))[:, None]
    tree = cKDTree(pts)
    t_full = R_ABLUMINAL - R_LUMINAL

    def warp(v: np.ndarray) -> np.ndarray:
        v = np.array(v, dtype=np.float64)
        r = np.hypot(v[:, 1], v[:, 2])
        q = v.copy()
        q[:, 1:] *= (R_LUMINAL / r)[:, None]
        d, _ = tree.query(q)
        xi = np.clip((R_ABLUMINAL - r) / t_full, 0.0, 1.0)
        r_new = np.where(r > R_ABLUMINAL, r, R_ABLUMINAL - xi * p.thickness(d, t_full))
        v[:, 1:] *= (r_new / r)[:, None]
        return v

    m = to_manifold(full).refine_to_length(p.refine_um / 1e3).warp_batch(warp).simplify(2e-4)
    if m.status() != mf.Error.NoError:
        raise ValueError(f"faired stent is not a valid solid: {m.status()}")
    tm = to_trimesh(m)
    return StentResult(tm, {"fairing": p.__dict__,
                            "volume_change_pct": 100.0 * (tm.volume / full.volume - 1.0)})


def denticle_sector(bare: StentResult, p: DenticleParams, win: Window) -> StentResult:
    pl = place_denticles(bare.mesh, p, win)
    pl_all = pl
    if p.periodic:
        # copies of the denticles near one side plane, rotated by one sector period, so a
        # denticle cut by one side continues on the other (requires a periodic stent, which
        # stent fr.stl is for a 120 deg sector)
        per = R_LUMINAL * math.radians(win.theta1_deg - win.theta0_deg)
        s0, s1 = R_LUMINAL * math.radians(win.theta0_deg), R_LUMINAL * math.radians(win.theta1_deg)
        reach = 0.6 * math.hypot(p.length_um, p.width_um) / 1e3
        lo = pl[pl[:, 1] < s0 + reach].copy()
        hi = pl[pl[:, 1] > s1 - reach].copy()
        lo[:, 1] += per
        hi[:, 1] -= per
        pl_all = np.vstack([pl, lo, hi])
    dent = build_denticles(pl_all, p)
    if p.trim_to_strut:
        # the strut extruded inward past the crown height: same (x, theta) footprint as the strut
        foot = to_manifold(thickened_sector(bare, p.height_um + 20.0).mesh)
        dent = [mf.Manifold.batch_boolean(dent, mf.OpType.Add) ^ foot]
    solid = mf.Manifold.batch_boolean([to_manifold(bare.mesh)] + dent, mf.OpType.Add)
    solid = solid ^ win.solid()
    solid, dropped = drop_fragments(solid, 1e-3)
    tm = to_trimesh(solid)
    return StentResult(tm, {"n_denticles": int(len(pl)), "fragments_removed": dropped,
                            "params": p.__dict__})


def imported_sector(stl: str) -> StentResult:
    """Use an existing textured-sector STL as-is (after cleaning)."""
    tm = trimesh.load(stl, process=True)
    bodies = tm.split(only_watertight=False)
    keep, dropped = [], 0
    for b in bodies:
        if b.is_watertight and abs(b.volume) >= 1e-3:
            if b.volume < 0:
                b.invert()
            keep.append(to_manifold(b))
        else:
            dropped += 1
    solid = mf.Manifold.batch_boolean(keep, mf.OpType.Add)
    return StentResult(to_trimesh(solid), {"source": stl, "fragments_removed": dropped})


def lumen_surface(win: Window, x_start: float, x_end: float, radius: float,
                  n_arc: int = 241, n_ax: int = 60, n_rad: int = 30) -> dict[str, trimesh.Trimesh]:
    """Wedge-shaped artery lumen, returned as separate named patches so
    snappyHexMesh can assign boundary types: wall, symA, symB, caps."""
    th = np.radians(np.linspace(win.theta0_deg, win.theta1_deg, n_arc))
    xs = np.linspace(x_start, x_end, n_ax)
    # curved artery wall
    TH, XX = np.meshgrid(th, xs, indexing="ij")
    V = np.c_[XX.ravel(), radius * np.cos(TH).ravel(), radius * np.sin(TH).ravel()]
    F = []
    for i in range(n_arc - 1):
        for j in range(n_ax - 1):
            a0, a1, a2, a3 = i * n_ax + j, (i + 1) * n_ax + j, (i + 1) * n_ax + j + 1, i * n_ax + j + 1
            F += [(a0, a2, a1), (a0, a3, a2)]
    wall = trimesh.Trimesh(V, F, process=True)

    def plane(theta):
        rr = np.linspace(0.0, radius, n_rad)
        R_, X_ = np.meshgrid(rr, xs, indexing="ij")
        v = np.c_[X_.ravel(), (R_ * math.cos(theta)).ravel(), (R_ * math.sin(theta)).ravel()]
        f = []
        for i in range(n_rad - 1):
            for j in range(n_ax - 1):
                a0, a1, a2, a3 = i * n_ax + j, (i + 1) * n_ax + j, (i + 1) * n_ax + j + 1, i * n_ax + j + 1
                f += [(a0, a1, a2), (a0, a2, a3)]
        return trimesh.Trimesh(v, f, process=True)

    def cap(x):
        v = [(x, 0.0, 0.0)] + [(x, radius * math.cos(t), radius * math.sin(t)) for t in th]
        f = [(0, k, k + 1) for k in range(1, n_arc)]
        return trimesh.Trimesh(np.array(v), f, process=True)

    caps = trimesh.util.concatenate([cap(x_start), cap(x_end)])
    return {"wall": wall, "symA": plane(th[0]), "symB": plane(th[-1]), "caps": caps}


def write_multisolid_stl(path: str, patches: dict[str, trimesh.Trimesh]) -> None:
    """ASCII STL with one named 'solid' per region (snappyHexMesh regions)."""
    with open(path, "w") as fh:
        for name, m in patches.items():
            fh.write(f"solid {name}\n")
            for tri, n in zip(m.triangles, m.face_normals):
                fh.write(f" facet normal {n[0]:.6e} {n[1]:.6e} {n[2]:.6e}\n  outer loop\n")
                for v in tri:
                    fh.write(f"   vertex {v[0]:.8e} {v[1]:.8e} {v[2]:.8e}\n")
                fh.write("  endloop\n endfacet\n")
            fh.write(f"endsolid {name}\n")


def describe(tm: trimesh.Trimesh) -> dict:
    v = tm.vertices
    r = np.hypot(v[:, 1], v[:, 2])
    return {"triangles": int(len(tm.faces)), "watertight": bool(tm.is_watertight),
            "volume_mm3": float(tm.volume), "area_mm2": float(tm.area),
            "x_range": [float(v[:, 0].min()), float(v[:, 0].max())],
            "r_min_mm": float(r.min()), "r_max_mm": float(r.max()),
            "max_protrusion_um": float((R_LUMINAL - r.min()) * 1e3)}
