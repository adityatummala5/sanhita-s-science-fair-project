#!/usr/bin/env python3
"""Strength test of one stent crown unit for each strut design (CalculiX, L605 cobalt-chromium).

Model: the repeating unit of one zig-zag ring, from the apex of one crown to the apex of the
next crown on the other side of the ring (half a crown, one straight arm, half a crown). Both
apex cross-sections are symmetry planes of the ring, so they stay flat and keep their
orientation; the hoop displacement of the ring is applied as a displacement of one apex plane
relative to the other. The unit is flattened (no cylinder curvature). The strut cross-section
of each design is the one the CFD geometry uses (FairingParams in pipeline/geometry.py), swept
along the crown path.

Load history (one job, large deformation and plasticity):
  1 crimp      close the ring from 3.2 mm to 2.0 mm diameter
  2 expand     open it to 3.5 mm
  3 release    let go; the elastic springback is the recoil
  4 crush      push it closed by 10% of the released diameter (radial strength)
plus a small linear-elastic job for stiffness and stress concentration.

Run from cfd/:  python3 strength/crown_fea.py --design bare --h 0.015 --out strength/runs
Needs gmsh (pip) and ccx (CalculiX 2.x) on the PATH.
"""
import argparse, json, math, os, subprocess, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CFD = os.path.dirname(HERE)

# ---------------------------------------------------------------- geometry (mm)
W = 0.100          # nominal strut width: the largest distance to the strut edge in stent fr.stl is 50 um
                   # (a design's params.width_um overrides it, see strut_width; optimizer round 3)
T = 0.100          # strut thickness (R_ABLUMINAL - R_LUMINAL in pipeline/geometry.py)
T_WALL = 0.010     # depth the CFD strut sits in the artery wall; the base fillets start here
RHO = 0.075        # crown centre-line radius (inner edge radius about 25 um, measured from stent fr.stl)
DX = 1.12          # axial distance between the crown-arc centres on the two sides of a ring
DS = 2 * math.pi * 1.5 / 18   # hoop distance apex to apex: 9 crowns per side of a ring, at r = 1.5 mm
R_MEAN = 1.55      # mean strut radius at the 3.2 mm nominal diameter
PITCH = 20.1 / 16  # stent length per ring (16 rings over 20.1 mm)
D_NOM = 3.2
CRIMP_MM, EXPAND_MM, CRUSH = 2.0, 3.5, 0.10

# ---------------------------------------------------------------- material: L605, annealed stent tubing
# E 243 GPa, nu 0.30: Hashim et al. 2022, Appl Bionics Biomech 2022:7232809 (and the Fort Wayne Metals
# L-605 data sheet). Yield 80 ksi = 552 MPa, tensile strength 160 ksi = 1103 MPa, elongation 45%:
# Minitubes L605 stent tubing data sheet, annealed condition. Hardening: linear in true stress from
# yield to the tensile strength converted to true stress at an assumed 40% uniform elongation.
E_MPA, NU = 243000.0, 0.30
SY = 552.0
SU_TRUE = 1103.0 * 1.40
EP_U = math.log(1.40) - SU_TRUE / E_MPA
FRACTURE_TRUE_STRAIN = math.log(1.45)

# Outline vertices this close to a crown-tip plane are moved onto it, so the whole cut face gets the
# symmetry condition. Until 18 Dec 2026 the tolerance was 0.01 um, while shapely's buffer leaves the
# outer corner of the cut about 0.5 um off the plane: the outer half of each crown-tip face was then
# left free, which softened every crown and crimp result run before that date. 1 um fixes it;
# DENTIFLOW_APEX_SNAP_UM=0.01 reproduces the earlier runs.
APEX_SNAP_UM = float(os.environ.get("DENTIFLOW_APEX_SNAP_UM", "1.0"))


def design_params(name):
    cfg = json.load(open(os.path.join(CFD, "config", "experiment.json")))
    for d in cfg["designs"]:
        if d["name"] == name:
            return d
    raise KeyError(name)


def strut_width(d):
    """Strut width (mm) of a design entry: params.width_um if set, else the nominal W. The strut
    widens or narrows symmetrically about the crown path; its thickness stays T."""
    w_um = d.get("params", {}).get("width_um") if d["type"] != "bare" else None
    return W if w_um is None else w_um / 1e3


def strut_thickness(d):
    """Strut thickness (mm): params.thickness_um if set (round 4), else T."""
    t_um = d.get("params", {}).get("thickness_um") if d["type"] != "bare" else None
    return T if t_um is None else t_um / 1e3


def strut_width_arm(d):
    """Width (mm) at mid-arm of a round 4 variable-width strut (params.width_arm_um), else None."""
    w = d.get("params", {}).get("width_arm_um", 0.0) if d["type"] != "bare" else 0.0
    return w / 1e3 if w and w > 0 else None


def profile_fn(d):
    """Strut thickness H(d_in, d_out) as in FairingParams (pipeline/geometry.py): d_in is the
    distance inside the strut footprint to its edge, d_out the distance outside it (0 inside)."""
    if d["type"] == "bare":
        return (lambda di, do: np.where(do > 0, 0.0, T)), 0.0
    Tt = strut_thickness(d)                 # this design's thickness (round 4; else the module T)
    p = d["params"]
    style, rf = p.get("style", "round"), p.get("fillet_um", 0.0) / 1e3
    ov = p.get("fillet_overlap_um", 2.0) / 1e3
    rnd = lambda di, rc: Tt - rc + np.sqrt(np.maximum(rc ** 2 - (rc - np.minimum(di, rc)) ** 2, 0.0))
    tap = lambda di, L, e: e + (Tt - e) * 0.5 * (1 - np.cos(np.pi * np.minimum(di / L, 1.0)))
    if style == "round":
        rc = p.get("radius_um", 25.0) / 1e3
        core = lambda di: rnd(di, rc)
    elif style == "taper":
        L, e = p.get("taper_um", 40.0) / 1e3, p.get("edge_thickness_um", 7.0) / 1e3
        core = lambda di: tap(di, L, e)
    else:                                   # combo: the thinner of the rounded and the tapered profile
        rc, L, e = p.get("radius_um", 0.0) / 1e3, p.get("taper_um", 0.0) / 1e3, p.get("edge_thickness_um", 7.0) / 1e3
        core = lambda di: np.minimum(rnd(di, rc) if rc > 0 else np.full_like(di, Tt, dtype=float),
                                     tap(di, L, e) if L > 0 else np.full_like(di, Tt, dtype=float))
    ri = p.get("inset_fillet_um", 0.0) / 1e3          # inset base fillet (round 2), inside the footprint
    def H(di, do):
        h = np.where(do > 0, 0.0, core(di))
        if ri > 0:
            u = np.minimum(di, ri)
            hi = T_WALL + ri - np.sqrt(np.maximum(ri ** 2 - u ** 2, 0.0))
            h = np.where((do <= 0) & (di < ri), np.minimum(h, hi), h)
        if rf > 0:
            u = np.clip(np.where(do > 0, ov + do, ov - di), 0.0, rf)
            hf = T_WALL + rf - np.sqrt(np.maximum(rf ** 2 - (rf - u) ** 2, 0.0))
            h = np.maximum(h, hf)
        return h
    return H, (rf - ov if rf > 0 else 0.0)


def path_points():
    """Crown path in the flattened (x axial, s hoop) plane: apex A, tangent point on crown A, tangent
    point on crown B, apex B. Crown A arc centre at (0, 0) (apex pointing -x), crown B centre at (DX, DS)."""
    D = math.hypot(DX, DS)
    phi = math.atan2(DS, DX) - math.asin(2 * RHO / D)       # arm direction (internal tangent)
    th1, th2 = phi + math.pi / 2, phi - math.pi / 2
    return th1, th2, math.degrees(phi)


def footprint(d):
    """Strut footprint of the unit with its mirror images across both symmetry planes (so the
    cut lines are not strut edges), and the meshed domain (footprint plus fillets, clipped)."""
    from shapely.geometry import LineString, box
    from shapely.affinity import scale
    th1, th2, phi = path_points()
    a1 = np.linspace(math.pi, th1, 80)
    a2 = np.linspace(th2, 0.0, 80)
    pts = [(RHO * math.cos(t), RHO * math.sin(t)) for t in a1] + [(DX + RHO * math.cos(t), DS + RHO * math.sin(t)) for t in a2]
    line = LineString(pts)
    mA = scale(line, 1, -1, origin=(0, 0)); mB = scale(line, 1, -1, origin=(0, DS))
    if strut_width_arm(d) is None:
        F = line.union(mA).union(mB).buffer(strut_width(d) / 2, cap_style=2, quad_segs=32)
    else:
        F = variable_footprint(line.union(mA).union(mB), strut_width(d) * 1e3, strut_width_arm(d) * 1e3)
    H, grow = profile_fn(d)
    dom = (F.buffer(grow, quad_segs=32) if grow > 0 else F).simplify(2e-4).intersection(box(-1, 0, 2, DS))
    return F, dom, H, phi


def variable_footprint(lines, w_crown_um, w_arm_um, step=0.001):
    """Round 4 variable-width footprint: points within w(x) / 2 of the crown path (and its mirror
    images), w from pipeline/geometry.strut_width_at_u with u = (x + RHO) / (DX + 2 RHO), the apex
    to apex position of x across this unit. Drawn as a level set on a 1 um grid."""
    import shapely, sys
    sys.path.insert(0, os.path.join(CFD, "pipeline"))
    import geometry as geo
    xs = np.arange(-RHO - 0.12, DX + RHO + 0.12, step); ys = np.arange(-0.15, DS + 0.15, step)
    X, Y = np.meshgrid(xs, ys)
    dist = shapely.distance(lines, shapely.points(X.ravel(), Y.ravel())).reshape(X.shape)
    w = geo.strut_width_at_u((X + RHO) / (DX + 2 * RHO), w_crown_um, w_arm_um) / 1e3
    return geo.level_set_polygon(xs, ys, dist - w / 2).simplify(2e-4)


def build_mesh(d, h, nz, msh_path=None):
    """Quadratic tetrahedral mesh of the strut as a height field over its footprint: a 2D
    triangle mesh (gmsh) is extruded in nz layers, each prism split into three tetrahedra with a
    rule that keeps neighbouring faces conforming, and every vertex lifted to z = zeta * H(x, s)."""
    import gmsh, shapely, sys
    sys.path.insert(0, os.path.join(CFD, "pipeline"))
    import geometry as GEO
    F, dom, H, phi = footprint(d)
    grow = profile_fn(d)[1]
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add(d["name"])
    geo = gmsh.model.geo
    xy = np.asarray(dom.exterior.coords)[:-1].copy()
    snap = APEX_SNAP_UM / 1e3                                # snap the cut lines onto the symmetry planes
    xy[np.abs(xy[:, 1]) < snap, 1] = 0.0
    xy[np.abs(xy[:, 1] - DS) < snap, 1] = DS
    # the snap can fold an edge back along a plane (two near-plane vertices landing out of order);
    # rebuild the outline as a valid polygon and drop repeated and collinear vertices
    from shapely.geometry import Polygon as _Poly
    g = _Poly(xy).buffer(0)
    if g.geom_type != "Polygon":
        g = max(g.geoms, key=lambda q: q.area)
    g = shapely.simplify(g, 1e-7)
    xy = np.asarray(g.exterior.coords)[:-1].copy()
    keep = np.hypot(*(xy - np.roll(xy, -1, axis=0)).T) > 1e-6
    xy = xy[keep]
    pt = [geo.addPoint(x, s, 0) for x, s in xy]
    ln = [geo.addLine(pt[i], pt[(i + 1) % len(pt)]) for i in range(len(pt))]
    surf = geo.addPlaneSurface([geo.addCurveLoop(ln)])
    for i, c in enumerate(ln):
        seg = np.hypot(*(xy[(i + 1) % len(xy)] - xy[i]))
        geo.mesh.setTransfiniteCurve(c, max(2, int(math.ceil(seg / (h / 2.5))) + 1))
    geo.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMax", h); gmsh.option.setNumber("Mesh.MeshSizeMin", h / 3)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0); gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    # finer triangles near the strut edges, where the shape changes and the stress peaks
    fd = gmsh.model.mesh.field.add("Distance"); gmsh.model.mesh.field.setNumbers(fd, "CurvesList", ln); gmsh.model.mesh.field.setNumber(fd, "Sampling", 200)
    ft = gmsh.model.mesh.field.add("Threshold")
    for k, v in (("InField", fd), ("SizeMin", h / 2.5), ("SizeMax", h), ("DistMin", 0.004), ("DistMax", 0.03)):
        gmsh.model.mesh.field.setNumber(ft, k, v)
    gmsh.model.mesh.field.setAsBackgroundMesh(ft)
    gmsh.model.mesh.generate(2)
    nt, nc, _ = gmsh.model.mesh.getNodes()
    et, _, en = gmsh.model.mesh.getElements(2)
    tri = en[list(et).index(2)].reshape(-1, 3)
    if msh_path: gmsh.write(msh_path)
    gmsh.finalize()
    idx = {int(t): i for i, t in enumerate(nt)}
    P2 = nc.reshape(-1, 3)[:, :2]
    tri = np.vectorize(idx.get)(tri)
    # distance of every 2D point to the footprint edge, inside or outside
    def heights(xy2):
        pts_ = shapely.points(xy2[:, 0], xy2[:, 1])
        dist = shapely.distance(F.boundary, pts_); inside = shapely.contains(F, pts_) | (dist < 1e-7)
        if grow <= 0:                                        # no fillet: the meshed outline is the footprint
            inside = np.ones_like(inside)
        Z = H(np.where(inside, dist, 0.0), np.where(inside, 0.0, dist))
        q = d.get("params", {}) if d["type"] != "bare" else {}
        if q.get("groove_um", 0) > 0 or q.get("scale_um", 0) > 0:      # round 5 denticle-shaped struts
            u = (xy2[:, 0] + RHO) / (DX + 2 * RHO); wc = strut_width(d) * 1e3
            w = GEO.strut_width_at_u(u, wc, (strut_width_arm(d) or strut_width(d)) * 1e3)
            Z = Z - GEO.denticle_relief_um(1e3 * dist, u, w, q) / 1e3
        return np.maximum(Z, 2e-3)
    n2 = len(P2)
    # vertex nodes: layer k of 2D node i has id k*n2 + i
    tets = []
    for a, b, c in tri:
        v = sorted((a, b, c))
        for k in range(nz):
            lo, hi = k * n2, (k + 1) * n2
            A_, B_, C_ = v[0] + lo, v[1] + lo, v[2] + lo
            A2, B2, C2 = v[0] + hi, v[1] + hi, v[2] + hi
            tets += [(A_, B_, C_, C2), (A_, B_, B2, C2), (A_, A2, B2, C2)]
    tets = np.array(tets)
    # vertex coordinates in (x, s, zeta)
    V = np.vstack([np.c_[P2, np.full(n2, k / nz)] for k in range(nz + 1)])
    # midside nodes
    edges = {}
    order = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]   # CalculiX C3D10 edge order
    mids = []
    conn = np.zeros((len(tets), 10), dtype=np.int64)
    nv = len(V)
    for e_, t in enumerate(tets):
        conn[e_, :4] = t
        for j, (p, q) in enumerate(order):
            key = (min(t[p], t[q]), max(t[p], t[q]))
            m = edges.get(key)
            if m is None:
                m = nv + len(mids); edges[key] = m; mids.append(key)
            conn[e_, 4 + j] = m
    # lift the vertex nodes; midside nodes go halfway along straight edges, so no element is
    # inverted where the height changes abruptly (the side wall above a base fillet)
    Xv = np.c_[V[:, :2], V[:, 2] * heights(V[:, :2])]
    mids = np.array(mids)
    X = np.vstack([Xv, 0.5 * (Xv[mids[:, 0]] + Xv[mids[:, 1]])])
    # orient every tetrahedron positively
    p0, p1, p2, p3 = (X[conn[:, i]] for i in range(4))
    vol6 = np.einsum("ij,ij->i", np.cross(p1 - p0, p2 - p0), p3 - p0)
    neg = vol6 < 0
    conn[neg] = conn[neg][:, [0, 2, 1, 3, 6, 5, 4, 7, 9, 8]]
    volume = float(np.abs(vol6).sum() / 6)
    ntag = np.arange(1, len(X) + 1); etag = np.arange(1, len(conn) + 1)
    return ntag, X, etag, conn + 1, volume, dom.bounds, phi


GMSH2CCX = list(range(10))   # build_mesh writes CalculiX order directly


def write_inp(path, ntag, X, etag, conn, steps, linear=False, release_force=None, every_increment=False):
    sA = np.abs(X[:, 1]) < 1e-7
    sB = np.abs(X[:, 1] - DS) < 1e-7
    z0 = np.abs(X[:, 2]) < 1e-7
    nA, nB = ntag[sA], ntag[sB]
    assert len(nA) > 10 and len(nB) > 10, (len(nA), len(nB))
    xA = ntag[sA][np.argmin(np.abs(X[sA, 0] - (-RHO)) + np.abs(X[sA, 2]))]
    master = int(nB[0])
    with open(path, "w") as f:
        f.write("*NODE\n")
        for t, (x, y, z) in zip(ntag, X):
            f.write(f"{t},{x:.9g},{y:.9g},{z:.9g}\n")
        f.write("*ELEMENT,TYPE=C3D10,ELSET=EALL\n")
        for t, c in zip(etag, conn):
            f.write(f"{t}," + ",".join(str(c[i]) for i in GMSH2CCX) + "\n")
        def nset(name, ids):
            f.write(f"*NSET,NSET={name}\n")
            for i in range(0, len(ids), 12):
                f.write(",".join(str(v) for v in ids[i:i + 12]) + "\n")
        nset("NA", nA); nset("NB", nB); nset("NAZ", ntag[sA & z0]); nset("NBZ", ntag[sB & z0])
        nset("NX", [xA]); nset("NM", [master])
        f.write("*EQUATION\n")
        for n in nB:
            if n != master:
                f.write(f"2\n{n},2,1.,{master},2,-1.\n")
        f.write("*MATERIAL,NAME=L605\n*ELASTIC\n%g,%g\n" % (E_MPA, NU))
        if not linear:
            f.write("*PLASTIC\n%g,0.\n%g,%g\n" % (SY, SU_TRUE, EP_U))
        f.write("*SOLID SECTION,ELSET=EALL,MATERIAL=L605\n")
        if release_force:
            f.write("*AMPLITUDE,NAME=DOWN\n0.,1.,1.,0.\n")
        nset("NA1", [int(nA[0])])
        f.write("*BOUNDARY\nNA,2,2,0.\nNAZ,3,3,0.\nNBZ,3,3,0.\nNX,1,1,0.\n")
        base = "NAZ,3,3,0.\nNBZ,3,3,0.\nNX,1,1,0.\n"
        for i, (name, kind, val) in enumerate(steps):
            if linear:
                f.write("*STEP\n*STATIC\n")
            else:
                f.write("*STEP,NLGEOM,INC=2000\n*STATIC\n0.05,1.,1e-6,0.2\n")
            if kind == "disp":                      # move apex plane B, plane A held
                f.write(f"*BOUNDARY\nNM,2,2,{val:.9g}\n")
            elif kind == "release":                 # let plane B go
                f.write("*BOUNDARY,OP=NEW\nNA,2,2,0.\n" + base)
                if val:                             # or hand the end-of-expansion force over to a load ramped to zero
                    f.write(f"*CLOAD,AMPLITUDE=DOWN\nNM,2,{val:.9g}\n")
            elif kind == "crush":                   # hold B where it sprang back to, push plane A toward it
                f.write(f"*BOUNDARY,OP=NEW\nNA,2,2,{val:.9g}\n" + base + "*BOUNDARY,FIXED\nNM,2,2\n")
                if release_force:
                    f.write("*CLOAD,OP=NEW\nNM,2,0.\n")
            freq = 1 if (kind == "crush" or every_increment) else 10000
            f.write(f"*NODE PRINT,NSET=NA,TOTALS=ONLY,FREQUENCY={freq}\nRF\n*NODE PRINT,NSET=NM,FREQUENCY={freq}\nU\n*NODE PRINT,NSET=NA1,FREQUENCY={freq}\nU\n")
            if kind != "crush":
                f.write(f"*NODE FILE,FREQUENCY={freq}\nU\n*EL FILE,FREQUENCY={freq}\nS%s\n" % ("" if linear else ",PEEQ"))
            f.write("*END STEP\n")
    return master


def run_ccx(job, cwd, threads):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), CCX_NPROC_EQUATION_SOLVER=str(threads))
    t = time.time()
    try:
        r = subprocess.run(["ccx", "-i", job], cwd=cwd, env=env, capture_output=True, text=True,
                           timeout=float(os.environ.get("CCX_TIMEOUT_S", "5400")))
    except subprocess.TimeoutExpired:
        raise RuntimeError(f"ccx {job} took longer than CCX_TIMEOUT_S")
    open(os.path.join(cwd, job + ".log"), "w").write(r.stdout + r.stderr)
    if r.returncode != 0 or "Job finished" not in r.stdout:
        raise RuntimeError(f"ccx {job} failed:\n" + r.stdout[-3000:])
    return time.time() - t


def read_dat(path):
    """Per output increment: time, hoop force N = -(total reaction on apex plane A) (tension
    positive), and the hoop displacements of plane B (node NM) and plane A (node NA1)."""
    out, mode, cur = [], None, None
    for line in open(path):
        s = line.strip()
        if not s:
            continue
        if s.startswith("total force"):
            tm = float(s.split("time")[-1]); cur = {"t": tm}; out.append(cur); mode = "F"; continue
        if s.startswith("displacements"):
            mode = "UM" if "set NM " in s + " " else ("UA" if "set NA1" in s else None); continue
        if mode == "F":
            cur["N"] = -float(s.split()[1]); mode = None
        elif mode in ("UM", "UA") and s[0].isdigit():
            cur["uB" if mode == "UM" else "uA"] = float(s.split()[2])
            if mode == "UM":
                cur["uBx"] = float(s.split()[1])
            mode = None
    return out


def read_frd(path):
    """Nodal results blocks of a CalculiX .frd file: list of (name, {node: values})."""
    blocks, cur, name = [], None, None
    for line in open(path):
        if line.startswith(" -4"):
            name = line[5:13].strip(); cur = {}
        elif line.startswith(" -1") and cur is not None:
            nid = int(line[3:13]); vals = [float(line[13 + 12 * i:25 + 12 * i]) for i in range((len(line.rstrip()) - 13) // 12)]
            cur[nid] = vals
        elif line.startswith(" -3") and cur is not None:
            blocks.append((name, cur)); cur = None
    return blocks


def vonmises(s):
    sxx, syy, szz, sxy, syz, szx = s[:6]
    return math.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2) + 3 * (sxy ** 2 + syz ** 2 + szx ** 2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True)
    ap.add_argument("--h", type=float, default=0.010, help="largest in-plane element size, mm")
    ap.add_argument("--nz", type=int, default=6, help="element layers through the thickness")
    ap.add_argument("--out", default=os.path.join(HERE, "runs"))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--release-force", type=float, default=None,
                    help="release by ramping this hoop force (N, the end-of-expansion reaction) to zero instead of removing the support at once; used where the plain release does not converge")
    a = ap.parse_args()
    d = design_params(a.design)
    wd = os.path.join(a.out, f"{a.design}_h{a.h:g}_nz{a.nz}"); os.makedirs(wd, exist_ok=True)
    ntag, X, etag, conn, volume, bb, phi = build_mesh(d, a.h, a.nz, os.path.join(wd, "mesh2d.msh"))
    span0 = DS
    d_crimp = span0 * (CRIMP_MM / D_NOM - 1)
    d_expand = span0 * (EXPAND_MM / D_NOM - 1)
    res = {"design": a.design, "h_mm": a.h, "nodes": int(len(ntag)), "elements": int(len(etag)), "volume_mm3": volume,
           "strut_width_um": strut_width(d) * 1e3,
           "strut_width_arm_um": (strut_width_arm(d) or 0.0) * 1e3, "strut_thickness_um": strut_thickness(d) * 1e3,
           "apex_snap_um": APEX_SNAP_UM, "nz": a.nz, "arm_angle_deg": phi, "bbox": bb}
    # linear-elastic job: small hoop opening
    du = 1e-4
    write_inp(os.path.join(wd, "elastic.inp"), ntag, X, etag, conn, [("open", "disp", du)], linear=True)
    res["elastic_runtime_s"] = run_ccx("elastic", wd, a.threads)
    rec = read_dat(os.path.join(wd, "elastic.dat"))[-1]
    F = rec["N"]
    k = F / du                                              # N per mm of hoop displacement (one crown unit)
    blocks = read_frd(os.path.join(wd, "elastic.frd"))
    S = [b for b in blocks if b[0].startswith("STRESS")][-1][1]
    vm = np.array([vonmises(v) for v in S.values()])
    res.update(elastic_hoop_stiffness_N_per_mm=k,
               # hoop force N = p R L; hoop displacement per crown unit = DS * dD/D
               elastic_radial_stiffness_kPa_per_pct=k * (DS * 0.01) / (R_MEAN * PITCH) * 1e3,
               elastic_peak_vm_per_N=float(vm.max() / F), elastic_p999_vm_per_N=float(np.percentile(vm, 99.9) / F))
    # crimp, expand, release, crush in one job (the crush step overshoots to 12% and is read at 10%)
    d_push = 0.12 * (span0 + d_expand)
    steps = [("crimp", "disp", d_crimp), ("expand", "disp", d_expand), ("release", "release", a.release_force), ("crush", "crush", d_push)]
    write_inp(os.path.join(wd, "full.inp"), ntag, X, etag, conn, steps, release_force=a.release_force)
    try:
        res["full_runtime_s"] = run_ccx("full", wd, a.threads)
    except RuntimeError:
        if a.release_force:
            raise
        # the sudden release did not converge: rerun with the end-of-expansion force ramped to zero
        h2 = [h for h in read_dat(os.path.join(wd, "full.dat")) if abs(h["t"] - 2.0) < 1e-9]
        if not h2:
            raise
        a.release_force = h2[-1]["N"]; res["release_force_N"] = a.release_force
        steps = [("crimp", "disp", d_crimp), ("expand", "disp", d_expand), ("release", "release", a.release_force), ("crush", "crush", d_push)]
        write_inp(os.path.join(wd, "full.inp"), ntag, X, etag, conn, steps, release_force=a.release_force)
        res["full_runtime_s"] = run_ccx("full", wd, a.threads)
    hist = read_dat(os.path.join(wd, "full.dat"))
    end = {round(h["t"]): h for h in hist if abs(h["t"] - round(h["t"])) < 1e-9 and round(h["t"]) in (1, 2, 3)}
    u_exp, u_rel = end[2]["uB"], end[3]["uB"]
    span_rel = span0 + u_rel
    cr = [h for h in hist if h["t"] > 3 + 1e-9]
    frac = np.array([0.0] + [(span_rel - (span0 + h["uB"] - h["uA"])) / span_rel for h in cr])
    Ncr = np.array([0.0] + [-h["N"] for h in cr])          # compressive hoop force during the crush
    f10 = float(np.interp(CRUSH, frac, Ncr)) if frac.max() >= CRUSH else float("nan")
    blocks = read_frd(os.path.join(wd, "full.frd"))
    St = [b[1] for b in blocks if b[0].startswith("STRESS")]
    Pe = [b[1] for b in blocks if b[0].startswith("PE")]
    peak = lambda blk: float(max(vonmises(v) for v in blk.values()))
    peq = lambda blk: float(max(v[0] for v in blk.values()))
    R_dep = R_MEAN * (span_rel / span0)
    res.update(
        crimp_force_N=float(-end[1]["N"]), expand_force_N=float(end[2]["N"]),
        u_expand_mm=float(u_exp), u_released_mm=float(u_rel),
        recoil_pct=float(100 * (u_exp - u_rel) / (span0 + u_exp)),
        crush_force_10pct_N=f10,
        radial_strength_kPa=float(f10 / R_dep / PITCH * 1e3),
        peak_vm_MPa_by_step=[peak(b) for b in St], peak_peeq_by_step=[peq(b) for b in Pe],
        fracture_true_strain=FRACTURE_TRUE_STRAIN,
        crush_curve={"fraction": frac.tolist(), "force_N": Ncr.tolist()})
    json.dump(res, open(os.path.join(wd, "result.json"), "w"), indent=1)
    print(json.dumps({k_: v for k_, v in res.items() if k_ != "crush_curve"}, indent=1))


if __name__ == "__main__":
    main()
