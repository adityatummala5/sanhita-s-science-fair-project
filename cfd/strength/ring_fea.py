#!/usr/bin/env python3
"""Whole-ring crimp, expansion, recoil and crush with contact between neighbouring arms (CalculiX).

The crown-unit tests (crown_fea.py, crimp_expand.py) model one repeating unit with mirror planes
at the crown tips and no contact: a strut "collides" when it passes through a mirror plane. This
script builds the whole ring instead: the crown unit's mesh is mirrored and repeated 18 times
around the circumference (9 crowns per side), nodes on the crown-tip planes are merged, and the
flat unit is wrapped onto the cylinder (axial x, hoop angle theta = s / 1.5 mm, radius
r = 1.6 mm - z, so the strut base, z = 0, is the abluminal surface at 1.6 mm and the strut sides
are radial, as in a laser-cut tube). Neighbouring arms touch through surface-to-surface penalty
contact (frictionless), so no symmetry is imposed between units.

Loading. Every abluminal (z = 0) node gets a prescribed radial displacement in the local
cylindrical system while crimping and expanding, so the outer surface stays round, as inside a
crimper or on a balloon, while each node slides freely in the hoop and axial directions and the
arms can bend, twist and touch. Three abluminal crown-tip nodes (theta = 0, 120, 240 degrees,
mirror planes of the ring) are held in the hoop and axial directions (rigid-body motion only:
with the radial support gone after release, one axial anchor left the ring free to tilt).
  1 crimp    from 3.2 mm to the crimp diameter (default 1.1 mm)
  2 expand   to 3.4 mm
  3 release  contact is switched off (the arms are far apart at 3.4 mm) and the radial support is removed (if that jump does not converge, the end-of-expansion
             reactions are ramped to zero instead); the springback is the recoil
  4 crush    (second job) the three steps again, then every abluminal node is moved radially
             from its released position toward the axis by 12% of its radius (displacement
             control, read at 10%); the total radial force / (2 pi R L) is the crush pressure
             (the crown_fea definition). A pressure ramp stalled at the load peak, so it was dropped.
(A first version tied the abluminal nodes to control nodes with equations; CalculiX did not
converge with those, so the radial displacement is now prescribed node by node.)
Diameters are the crown_fea measure, D = 3.2 mm x (mean strut radius / 1.55 mm).

The script also runs the crown unit with the same mesh and load history (--reference), so the
ring and the unit are compared like for like.

Run from cfd/:
  python3 strength/ring_fea.py --design bare --h 0.04 --nz 2 --threads 16 --out /workspace/ring
  python3 strength/ring_fea.py --design bare --h 0.04 --nz 2 --reference --out /workspace/ring
"""
import argparse, json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); CFD = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(CFD, "opt"))
import crown_fea as cf

NU_UNITS = 18                       # crown units around the ring (9 crowns per side)
R_REF = cf.DS * NU_UNITS / (2 * math.pi)   # 1.5 mm: radius at which the unit's hoop length closes the ring
R_AB = 1.6                          # abluminal radius at 3.2 mm (R_MEAN + T / 2)
FACES = ((0, 1, 2), (0, 3, 1), (1, 3, 2), (2, 3, 0))   # C3D10 faces S1..S4 by vertex index
FACE_MID = ((4, 5, 6), (7, 8, 4), (8, 9, 5), (9, 7, 6))  # midside nodes of each face (edges 12,23,31 / 14,42,21 ...)


def load_extra_designs():
    try:
        import designs as dz, glob
        for f in sorted(glob.glob(os.path.join(CFD, "opt", "round*_candidates.json"))):
            dz.add_to_config([c["entry"] for c in json.load(open(f)) if "entry" in c])
    except (FileNotFoundError, ImportError):
        pass


def build_ring(d, h, nz):
    """Mesh of the whole ring. Returns cartesian coordinates, connectivity (0-based), the unit
    of each element, the flat coordinates (x, s_global, z) of each node, and the unit volume."""
    ntag, Xu, etag, connu, volume, bb, phi = cf.build_mesh(d, h, nz)
    connu = connu - 1
    nn = len(Xu)
    onA = np.abs(Xu[:, 1]) < 1e-7; onB = np.abs(Xu[:, 1] - cf.DS) < 1e-7
    gid = {}; flat = []
    def node_id(key, xyz):
        g = gid.get(key)
        if g is None:
            g = len(flat); gid[key] = g; flat.append(xyz)
        return g
    conn, unit = [], []
    for i in range(NU_UNITS):
        odd = i % 2 == 1
        s = (i + 1) * cf.DS - Xu[:, 1] if odd else i * cf.DS + Xu[:, 1]
        kA = (i + 1) % NU_UNITS if odd else i          # plane index of the unit's s = 0 face
        kB = i if odd else (i + 1) % NU_UNITS          # ... and of its s = DS face
        loc = np.empty(nn, dtype=np.int64)
        for j in range(nn):
            if onA[j]:
                key = ("p", kA, "A", j)
            elif onB[j]:
                key = ("p", kB, "B", j)
            else:
                key = ("u", i, j)
            loc[j] = node_id(key, (Xu[j, 0], s[j] % (NU_UNITS * cf.DS), Xu[j, 2]))
        c = loc[connu]
        if odd:                                         # the mirror image turns elements inside out
            c = c[:, [0, 2, 1, 3, 6, 5, 4, 7, 9, 8]]
        conn.append(c); unit.append(np.full(len(c), i))
    flat = np.array(flat); conn = np.vstack(conn); unit = np.concatenate(unit)
    th = flat[:, 1] / R_REF; r = R_AB - flat[:, 2]
    X = np.c_[flat[:, 0], r * np.cos(th), r * np.sin(th)]
    # check orientation in the cylinder
    p0, p1, p2, p3 = (X[conn[:, k]] for k in range(4))
    v6 = np.einsum("ij,ij->i", np.cross(p1 - p0, p2 - p0), p3 - p0)
    if (v6 > 0).sum() < len(v6) / 2:
        conn = conn[:, [0, 2, 1, 3, 6, 5, 4, 7, 9, 8]]; v6 = -v6
    assert (v6 > 0).all(), f"{(v6 <= 0).sum()} inverted elements in the ring"
    return X, conn, unit, flat, volume, float(np.abs(v6).sum() / 6)


def exterior_faces(conn):
    """Exterior faces (element index, face number 0..3)."""
    cnt = {}
    for e, c in enumerate(conn):
        for k, f in enumerate(FACES):
            key = tuple(sorted(c[list(f)]))
            cnt.setdefault(key, []).append((e, k))
    return [v[0] for v in cnt.values() if len(v) == 1]


def contact_faces(conn, flat, unit, flat_tol=0.9):
    """Faces that can touch a neighbour: exterior faces that are not the abluminal base (z = 0)
    and not nearly flat on top (|n_z| > flat_tol in the flat unit coordinates), split by unit parity.
    Designs with base fillets need flat_tol near 1, since their fillets meet at shallow slopes."""
    ext = exterior_faces(conn)
    even, odd = [], []
    for e, k in ext:
        v = conn[e, list(FACES[k])]
        P = flat[v].copy()
        if np.all(np.abs(P[:, 2]) < 1e-9):
            continue
        n = np.cross(P[1] - P[0], P[2] - P[0]); n /= np.linalg.norm(n) + 1e-30
        if abs(n[2]) > flat_tol:
            continue
        (odd if unit[e] % 2 else even).append((e, k))
    return even, odd


def bottom_faces(conn, flat):
    """Exterior faces on the abluminal base (all three vertices at z = 0)."""
    return [(e, k) for e, k in exterior_faces(conn) if np.all(np.abs(flat[conn[e, list(FACES[k])], 2]) < 1e-9)]


def face_area(X, conn, faces):
    A = 0.0
    for e, k in faces:
        p = X[conn[e, list(FACES[k])]]
        A += 0.5 * np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0]))
    return A


def anchors(flat):
    """Abluminal nodes at the inner edge of the crown tip on the planes theta = 0, 120 and 240
    degrees (mirror planes of the ring, where the hoop displacement is zero by symmetry)."""
    z0 = np.where(np.abs(flat[:, 2]) < 1e-9)[0]
    out = []
    for k in (0, 6, 12):
        cand = z0[np.abs(flat[z0, 1] - k * cf.DS) < 1e-7]
        out.append(int(cand[np.argmin(np.abs(flat[cand, 0] - (-cf.RHO if k % 2 == 0 else cf.DX + cf.RHO)))]))
    return out


def write_ring_inp(path, X, conn, flat, even, odd, steps, k_pen=1e7, release_loads=None, contact=True, p_face_max=0.0, crimp_out=True):
    """Abluminal (z = 0) nodes get a prescribed radial displacement (local cylindrical system)
    while crimping and expanding; they slide freely in hoop and axis. Three crown-tip nodes are
    held in the hoop direction and one axially (rigid-body motion only). Release removes the
    radial support (or ramps the end-of-expansion reactions, release_loads, to zero). Crush is a
    uniform pressure on the abluminal faces, ramped to p_face_max."""
    z0 = np.where(np.abs(flat[:, 2]) < 1e-9)[0]
    anc = anchors(flat)
    bot = bottom_faces(conn, flat)
    # nodes whose radial displacement measures the diameter: the abluminal anchors' planes, all 18
    probe = []
    for k in range(NU_UNITS):
        cand = z0[np.abs(flat[z0, 1] - k * cf.DS) < 1e-7]
        probe += [int(c) for c in cand[np.argsort(np.abs(flat[cand, 0] - flat[cand, 0].mean()))[:2]]]
    with open(path, "w") as f:
        f.write("*NODE\n")
        for i, (x, y, z) in enumerate(X):
            f.write(f"{i + 1},{x:.9g},{y:.9g},{z:.9g}\n")
        f.write("*ELEMENT,TYPE=C3D10,ELSET=EALL\n")
        for e, c in enumerate(conn):
            f.write(f"{e + 1}," + ",".join(str(v + 1) for v in c) + "\n")
        def nset(name, ids):
            f.write(f"*NSET,NSET={name}\n")
            for i in range(0, len(ids), 12):
                f.write(",".join(str(v) for v in ids[i:i + 12]) + "\n")
        nset("NZ0", [int(v) + 1 for v in z0]); nset("NANC", [v + 1 for v in anc]); nset("NAX", [v + 1 for v in anc])
        nset("NPROBE", [v + 1 for v in probe])
        f.write("*TRANSFORM,NSET=NZ0,TYPE=C\n0.,0.,0.,1.,0.,0.\n")
        def surf(name, faces):
            f.write(f"*SURFACE,NAME={name},TYPE=ELEMENT\n")
            for e, k in faces:
                f.write(f"{e + 1},S{k + 1}\n")
        surf("SEVEN", even); surf("SODD", odd)
        f.write("*MATERIAL,NAME=L605\n*ELASTIC\n%g,%g\n" % (cf.E_MPA, cf.NU))
        f.write("*PLASTIC\n%g,0.\n%g,%g\n" % (cf.SY, cf.SU_TRUE, cf.EP_U))
        f.write("*SOLID SECTION,ELSET=EALL,MATERIAL=L605\n")
        if contact:
            f.write(f"*SURFACE INTERACTION,NAME=SI\n*SURFACE BEHAVIOR,PRESSURE-OVERCLOSURE=LINEAR\n{k_pen:g}\n")
            f.write("*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE\nSODD,SEVEN\n")
        f.write("*AMPLITUDE,NAME=DOWN\n0.,1.,1.,0.\n")
        base = "NANC,2,2,0.\nNAX,3,3,0.\n"
        f.write("*BOUNDARY\n" + base)
        for i, (name, kind, val) in enumerate(steps):
            if name == "grip":
                f.write("*STEP,NLGEOM,INC=5000\n*STATIC\n1.,1.,1e-5,1.\n")
            elif kind in ("crush", "crush_disp"):
                f.write("*STEP,NLGEOM,INC=5000\n*STATIC\n0.02,1.,1e-5,0.05\n")
            else:
                f.write("*STEP,NLGEOM,INC=5000\n*STATIC\n0.02,1.,1e-7,0.05\n")
            if kind == "disp":
                f.write(f"*BOUNDARY\nNZ0,1,1,{val:.9g}\n")
            elif kind == "release":
                if contact:                         # arms are far apart at 3.4 mm: contact only matters
                    f.write("*MODEL CHANGE,TYPE=CONTACT PAIR,REMOVE\nSODD,SEVEN\n")   # while crimped
                f.write("*BOUNDARY,OP=NEW\n" + base)
                if release_loads is not None:
                    f.write("*CLOAD,AMPLITUDE=DOWN\n")
                    for n_, fr in release_loads:
                        f.write(f"{n_ + 1},1,{fr:.9g}\n")
            elif kind == "crush_disp":                       # per-node radial displacement (released state, shrunk)
                if release_loads is not None:
                    f.write(f"*CLOAD,OP=NEW\n{anc[0] + 1},1,0.\n")
                f.write("*BOUNDARY\n")
                for n_, u_ in val:
                    f.write(f"{n_ + 1},1,1,{u_:.9g}\n")
            elif kind == "crush":
                if release_loads is not None:               # drop the release loads
                    f.write(f"*CLOAD,OP=NEW\n{anc[0] + 1},1,0.\n")
                f.write("*DLOAD\n")
                for e, k in bot:
                    f.write(f"{e + 1},P{k + 1},{p_face_max:.9g}\n")
            f.write("*NODE PRINT,NSET=NPROBE,GLOBAL=NO,FREQUENCY=1\nU\n")
            f.write("*NODE PRINT,NSET=NZ0,GLOBAL=NO,TOTALS=ONLY,FREQUENCY=1\nRF\n")
            # CalculiX shares one output frequency between .dat and .frd requests within a step
            freq = (2 if crimp_out else 10000) if name == "crimp" else (1 if kind == "crush_disp" else 10000)
            f.write(f"*NODE FILE,FREQUENCY={freq}\nU,RF\n*EL FILE,FREQUENCY={freq}\nPEEQ\n")
            f.write("*END STEP\n")
    return z0, anc, bot, probe


def read_ring_dat(path):
    """Per increment: time, mean radial displacement of the probe nodes, total radial reaction
    of the abluminal nodes (local cylindrical components)."""
    rows, mode, acc = [], None, []
    def flush():
        if mode == "u" and acc:
            rows[-1]["ur"] = float(np.mean(acc))
    for line in open(path):
        s = line.strip()
        if not s:
            continue
        if s.startswith("displacements") or s.startswith("forces"):
            flush(); acc = []
            tm = float(s.split("time")[-1])
            if not rows or abs(rows[-1]["t"] - tm) > 1e-12:
                rows.append({"t": tm})
            mode = "u" if s.startswith("displacements") else "f"; continue
        p = s.split()
        if mode == "u" and p[0].isdigit():
            acc.append(float(p[1]))
        elif mode == "f" and p[0].isdigit() is False and len(p) >= 3:
            try:
                rows[-1]["fr"] = float(p[-3]); mode = None
            except ValueError:
                pass
        elif mode == "f" and len(p) >= 3:
            try:
                rows[-1]["fr"] = float(p[-3]); mode = None
            except ValueError:
                pass
    flush()
    return rows


def point_tri_dist(P, A, B, C):
    """Distance from points P to triangles (A, B, C), all (n, 3)."""
    # Ericson, Real-Time Collision Detection, closest point on triangle
    ab, ac, ap = B - A, C - A, P - A
    d1, d2 = (ab * ap).sum(1), (ac * ap).sum(1)
    bp = P - B; d3, d4 = (ab * bp).sum(1), (ac * bp).sum(1)
    cp = P - C; d5, d6 = (ab * cp).sum(1), (ac * cp).sum(1)
    va = d3 * d6 - d5 * d4; vb = d5 * d2 - d1 * d6; vc = d1 * d4 - d3 * d2
    den = np.where(np.abs(va + vb + vc) < 1e-30, 1e-30, va + vb + vc)
    v = vb / den; w = vc / den
    Q = A + ab * v[:, None] + ac * w[:, None]                       # interior
    # region tests
    m = (d1 <= 0) & (d2 <= 0); Q[m] = A[m]
    m = (d3 >= 0) & (d4 <= d3); Q[m] = B[m]
    m = (d6 >= 0) & (d5 <= d6); Q[m] = C[m]
    t = d1 / np.where(np.abs(d1 - d3) < 1e-30, 1e-30, d1 - d3)
    m = (vc <= 0) & (d1 >= 0) & (d3 <= 0); Q[m] = (A + ab * t[:, None])[m]
    t = d2 / np.where(np.abs(d2 - d6) < 1e-30, 1e-30, d2 - d6)
    m = (vb <= 0) & (d2 >= 0) & (d6 <= 0); Q[m] = (A + ac * t[:, None])[m]
    t = (d4 - d3) / np.where(np.abs((d4 - d3) + (d5 - d6)) < 1e-30, 1e-30, (d4 - d3) + (d5 - d6))
    m = (va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0); Q[m] = (B + (C - B) * t[:, None])[m]
    return np.linalg.norm(P - Q, axis=1)


def closest_approach(X, U, conn, even, odd, min_sep=0.02):
    """Smallest distance from a node of an odd unit's contact faces to an even unit's contact
    faces, over node/face pairs that started at least min_sep apart, point to face (so the crown's own
    continuous surface across a crown tip does not count). Negative values are not computed
    (penetration shows as ~0); the CalculiX penalty contact keeps penetration to a fraction of
    a micrometre. Returns (distance mm, xyz of the slave node)."""
    from scipy.spatial import cKDTree
    Y = X + U
    sl = np.unique(np.concatenate([conn[e, list(FACES[k]) + list(FACE_MID[k])] for e, k in odd]))
    tris = []
    for e, k in even:                    # each 6-node face as 4 flat triangles
        a, b, c = conn[e, list(FACES[k])]; ab, bc, ca = conn[e, list(FACE_MID[k])]
        tris += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
    tris = np.array(tris)
    cen0 = X[tris].mean(1); cen = Y[tris].mean(1)
    tree = cKDTree(cen)
    dd, ii = tree.query(Y[sl], k=12)
    best, where = np.inf, None
    for j in range(ii.shape[1]):
        T = tris[ii[:, j]]
        T0 = tris[ii[:, j]]                 # pairs that already touch (or share a node) in the undeformed ring don't count
        ok = point_tri_dist(X[sl], X[T0[:, 0]], X[T0[:, 1]], X[T0[:, 2]]) > min_sep
        if not ok.any():
            continue
        dist = point_tri_dist(Y[sl][ok], Y[T[ok, 0]], Y[T[ok, 1]], Y[T[ok, 2]])
        m = int(np.argmin(dist))
        if dist[m] < best:
            best, where = float(dist[m]), Y[sl][ok][m].tolist()
    return best, where


def scan_frd(path, n, want_rf=False):
    """Displacement, PEEQ (and reaction force) blocks of the .frd by time (nodes 1..n)."""
    U, PE, RF, tm, cur, name = {}, {}, {}, None, None, None
    for line in open(path):
        if line.startswith("  100C"):
            tm = float(line[12:25])
        elif line.startswith(" -4"):
            name = line[5:13].strip().split()[0]
            if name == "DISP" or (name == "FORC" and want_rf):
                cur = np.zeros((n, 3))
            elif name == "PE":
                cur = np.zeros(n)
            else:
                cur = None
        elif line.startswith(" -1") and cur is not None:
            i = int(line[3:13]) - 1
            if i < n:
                if cur.ndim == 2:
                    cur[i] = [float(line[13:25]), float(line[25:37]), float(line[37:49])]
                else:
                    cur[i] = float(line[13:25])
        elif line.startswith(" -3") and cur is not None:
            {"DISP": U, "PE": PE, "FORC": RF}[name][round(tm, 9)] = cur; cur = None
    return U, PE, RF


def node_weights(X, conn):
    p0, p1, p2, p3 = (X[conn[:, k]] for k in range(4))
    v6 = np.abs(np.einsum("ij,ij->i", np.cross(p1 - p0, p2 - p0), p3 - p0))
    w = np.zeros(len(X)); np.add.at(w, conn.ravel(), np.repeat(v6 / 60, 10))
    return w


def strain_stats(e, w):
    o = np.argsort(e); cw = np.cumsum(w[o]) / w.sum()
    return {"p99_9": float(e[o][np.searchsorted(cw, 0.999)]), "p99": float(e[o][np.searchsorted(cw, 0.99)]),
            "max": float(e.max()), "volume_pct_past_fracture": float(100 * w[e > cf.FRACTURE_TRUE_STRAIN].sum() / w.sum())}


def release_loads_from(frd, X, z0):
    """Radial reaction of every abluminal node at the end of expansion (t = 2), from a run's .frd."""
    U, PE, RF = scan_frd(frd, len(X), want_rf=True)
    Y = X + U[2.0]; th = np.arctan2(Y[z0, 2], Y[z0, 1])
    fr = RF[2.0][z0, 1] * np.cos(th) + RF[2.0][z0, 2] * np.sin(th)
    return list(zip(z0.tolist(), fr.tolist())), U


def radial_force_curve(frd, X, z0, t_from):
    """Total inward radial force on the abluminal nodes for every output after t_from, from the
    reaction forces in the .frd (CalculiX's TOTALS sum the vector, which is zero around a ring)."""
    U, PE, RF = scan_frd(frd, len(X), want_rf=True)
    out = []
    for tm in sorted(RF):
        if tm > t_from + 1e-9 and tm in U:
            Y = X + U[tm]; th = np.arctan2(Y[z0, 2], Y[z0, 1])
            fr = RF[tm][z0, 1] * np.cos(th) + RF[tm][z0, 2] * np.sin(th)
            out.append((tm, float(-fr.sum())))
    return out


def run_ring(a, d):
    """Job 1 (ring.inp): crimp, expand, release; gives the crimp, contact, recoil and strain results.
    Job 2 (crush.inp): the same three steps again (release done the same way), then a 12% crush in
    displacement control: every abluminal node is moved radially from where it sprang back to,
    toward the axis, by 12% of its radius. Prescribing the released shape node by node avoids a
    jump at the start of the crush, and displacement control gets past the load peak, which a
    pressure ramp could not (the first ring runs stalled there)."""
    wd = os.path.join(a.out, f"{a.design}_h{a.h:g}_nz{a.nz}", "ring"); os.makedirs(wd, exist_ok=True)
    t0 = time.time()
    X, conn, unit, flat, vol_unit, vol_ring = build_ring(d, a.h, a.nz)
    even, odd = contact_faces(conn, flat, unit, a.flat_tol)
    bot = bottom_faces(conn, flat); A_bot = face_area(X, conn, bot)
    du = lambda D: cf.R_MEAN * (D / cf.D_NOM - 1)
    base_steps = [("crimp", "disp", du(a.crimp_mm)), ("expand", "disp", du(a.expand_mm)), ("release", "release", None)]
    kw = dict(k_pen=a.k_pen, contact=not a.no_contact)
    z0 = np.where(np.abs(flat[:, 2]) < 1e-9)[0]
    info = {"nodes": int(len(X)), "elements": int(len(conn)), "contact_faces_even": len(even), "contact_faces_odd": len(odd),
            "abluminal_metal_area_mm2": A_bot, "metal_volume_ring_mm3": vol_ring, "metal_volume_unit_flat_mm3": vol_unit,
            "mesh_s": time.time() - t0}
    print(json.dumps(info), flush=True)
    os.environ.setdefault("CCX_TIMEOUT_S", "14400")
    release_loads = None
    t1 = time.time()
    if a.reuse:                                   # job 1 already ran in this folder (ring.frd / ring.dat)
        release_loads = None if a.reuse == "plain" else release_loads_from(os.path.join(wd, "ring.frd"), X, z0)[0]
    else:
        inp = os.path.join(wd, "ring.inp")
        write_ring_inp(inp, X, conn, flat, even, odd, base_steps, **kw)
        try:
            cf.run_ccx("ring", wd, a.threads)
        except RuntimeError:
            print("plain release failed; rerunning with the end-of-expansion reactions ramped to zero", flush=True)
            release_loads = release_loads_from(os.path.join(wd, "ring.frd"), X, z0)[0]
            write_ring_inp(inp, X, conn, flat, even, odd, base_steps, release_loads=release_loads, **kw)
            cf.run_ccx("ring", wd, a.threads)
    rows = read_ring_dat(os.path.join(wd, "ring.dat"))
    res = dict(design=a.design, model="ring", h_mm=a.h, nz=a.nz, crimp_target_mm=a.crimp_mm, expand_mm=a.expand_mm,
               contact=not a.no_contact, k_penalty_MPa_per_mm=a.k_pen, release_ramped=release_loads is not None,
               job1_runtime_s=time.time() - t1, **info)
    res.update(post_ring(wd, X, conn, flat, even, odd, rows, A_bot, 0.0))
    json.dump(res, open(os.path.join(wd, "ring.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ("crush_curve", "crimp_gap_curve")}, indent=1), flush=True)
    if a.no_crush:
        return
    # job 2: displacement-controlled crush from the released shape
    U3 = scan_frd(os.path.join(wd, "ring.frd"), len(X))[0][3.0]
    Y = X + U3; r0 = np.hypot(X[z0, 1], X[z0, 2]); r3 = np.hypot(Y[z0, 1], Y[z0, 2])
    f = a.crush_frac
    grip = list(zip(z0.tolist(), (r3 - r0).tolist()))          # hold the released shape (no motion)
    vals = list(zip(z0.tolist(), (r3 * (1 - f) - r0).tolist()))
    cwd = os.path.join(wd, "crush"); os.makedirs(cwd, exist_ok=True)
    steps = base_steps + [("grip", "crush_disp", grip), ("crush", "crush_disp", vals)]
    write_ring_inp(os.path.join(cwd, "crush.inp"), X, conn, flat, even, odd, steps, release_loads=release_loads, crimp_out=False, **kw)
    t2 = time.time(); failed = None
    try:
        cf.run_ccx("crush", cwd, a.threads)
    except RuntimeError as err:
        failed = str(err)[-300:]
    res.update(crush_runtime_s=time.time() - t2, crush_step_failed=failed)
    res.update(post_crush(cwd, X, z0, f, res["released_mm"]))
    json.dump(res, open(os.path.join(wd, "ring.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ("crush_curve", "crimp_gap_curve")}, indent=1))


def a_crimp_ratio(D):
    return D / cf.D_NOM


def post_crush(cwd, X, z0, f, released_mm):
    curve = radial_force_curve(os.path.join(cwd, "crush.frd"), X, z0, 3.0)
    g4 = [(t, F) for t, F in curve if t <= 4 + 1e-9]
    cr = [(t, F) for t, F in curve if t > 4 + 1e-9]
    R_rel = cf.R_MEAN * released_mm / cf.D_NOM
    F0 = g4[-1][1] if g4 else 0.0                     # force to hold the released shape (should be ~0)
    frac = np.array([0.0] + [f * (t - 4) for t, F in cr])
    F = np.array([F0] + [F for t, F in cr])
    p = F / (2 * math.pi * R_rel * cf.PITCH) * 1e3
    out = dict(grip_force_radial_N=F0, grip_outputs=len(g4), crush_curve={"fraction": frac.tolist(), "pressure_kPa": p.tolist()},
               crush_max_fraction=float(frac.max()))
    if frac.max() >= cf.CRUSH:
        out["radial_strength_kPa"] = float(np.interp(cf.CRUSH, frac, p))
        out["crush_pressure_at_max_fraction_kPa"] = float(p[-1])
    return out


def post_ring(wd, X, conn, flat, even, odd, rows, A_bot, p_face_max):
    n = len(X)
    Dof = lambda u: cf.D_NOM * (1 + u / cf.R_MEAN)
    U, PE, _ = scan_frd(os.path.join(wd, "ring.frd"), n)
    w = node_weights(X, conn)
    out = {}
    byt = {round(r["t"], 9): r for r in rows if "ur" in r}
    gap = []
    for tm in sorted(U):
        if tm <= 1.0 + 1e-9:
            g, where = closest_approach(X, U[tm], conn, even, odd)
            r = byt.get(round(tm, 9))
            gap.append({"t": tm, "D_mm": Dof(r["ur"]) if r else None, "gap_um": 1000 * g, "where": where})
    out["crimp_gap_curve"] = gap
    touch = [g for g in gap if g["gap_um"] < 1.0]
    out["first_contact_D_mm"] = touch[0]["D_mm"] if touch else None
    out["min_gap_at_crimp_um"] = gap[-1]["gap_um"] if gap else None
    ends = {}
    for r in rows:
        k = round(r["t"])
        if abs(r["t"] - k) < 1e-9 and "ur" in r:
            ends[k] = r
    out["crimp_reached_mm"] = Dof(ends[1]["ur"])
    z0 = np.where(np.abs(flat[:, 2]) < 1e-9)[0]
    fc = dict(radial_force_curve(os.path.join(wd, "ring.frd"), X, z0, 0.0))
    if 1.0 in fc:
        out["crimp_force_radial_N"] = fc[1.0]                 # total inward radial force at 1.1 mm
        out["crimp_pressure_equiv_kPa"] = fc[1.0] / (2 * math.pi * cf.R_MEAN * a_crimp_ratio(out["crimp_reached_mm"]) * cf.PITCH) * 1e3
    if 2.0 in fc:
        out["expand_force_radial_N"] = -fc[2.0]
    out["expanded_mm"] = Dof(ends[2]["ur"]); out["released_mm"] = Dof(ends[3]["ur"])
    out["recoil_pct"] = 100 * (out["expanded_mm"] - out["released_mm"]) / out["expanded_mm"]
    L = lambda tm: float(((X + U[tm])[:, 0]).max() - ((X + U[tm])[:, 0]).min())
    if 1.0 in U and 3.0 in U:
        out["ring_length_crimped_mm"] = L(1.0); out["ring_length_released_mm"] = L(3.0)
        out["foreshortening_pct"] = 100 * (L(1.0) - L(3.0)) / L(1.0)
        Y = X + U[3.0]; z0 = np.abs(flat[:, 2]) < 1e-9
        r = np.hypot(Y[z0, 1], Y[z0, 2])
        out["released_abluminal_radius_spread_um"] = float(1000 * (r.max() - r.min()))
    for k_, tm in (("strain_crimp", 1.0), ("strain_expand", 2.0)):
        if tm in PE:
            out[k_] = strain_stats(PE[tm], w)
    cr = [r for r in rows if r["t"] > 3 + 1e-9 and "ur" in r]
    if cr:
        R_rel = cf.R_MEAN + ends[3]["ur"]
        frac = np.array([0.0] + [(ends[3]["ur"] - r["ur"]) / R_rel for r in cr])
        p_eq = np.array([0.0] + [(r["t"] - 3) * p_face_max * A_bot / (2 * math.pi * R_rel * cf.PITCH) * 1e3 for r in cr])
        out["crush_curve"] = {"fraction": frac.tolist(), "pressure_kPa": p_eq.tolist()}
        out["crush_max_fraction"] = float(frac.max())
        if frac.max() >= cf.CRUSH:
            out["radial_strength_kPa"] = float(np.interp(cf.CRUSH, frac, p_eq))
    return out


def run_reference(a, d):
    """The crown unit with mirror planes, same mesh and load history (crimp, expand to 3.4 mm,
    release, 12% crush), for a like-for-like comparison with the ring."""
    import crimp_expand as ce
    wd = os.path.join(a.out, f"{a.design}_h{a.h:g}_nz{a.nz}", "unit"); os.makedirs(wd, exist_ok=True)
    ntag, X, etag, conn, volume, bb, phi = cf.build_mesh(d, a.h, a.nz)
    span0 = cf.DS
    d_crimp = span0 * (a.crimp_mm / cf.D_NOM - 1); d_exp = span0 * (a.expand_mm / cf.D_NOM - 1)
    d_push = 0.12 * (span0 + d_exp)
    steps = [("crimp", "disp", d_crimp), ("expand", "disp", d_exp), ("release", "release", None), ("crush", "crush", d_push)]
    inp = os.path.join(wd, "unit.inp")
    master = cf.write_inp(inp, ntag, X, etag, conn, steps, every_increment=True)
    os.environ.setdefault("CCX_TIMEOUT_S", "10800")
    rf = None
    try:
        runtime = cf.run_ccx("unit", wd, a.threads)
    except RuntimeError:
        h2 = [h for h in cf.read_dat(os.path.join(wd, "unit.dat")) if abs(h["t"] - 2.0) < 1e-9]
        if not h2:
            raise
        rf = h2[-1]["N"]; steps[2] = ("release", "release", rf)
        master = cf.write_inp(inp, ntag, X, etag, conn, steps, release_force=rf, every_increment=True)
        runtime = cf.run_ccx("unit", wd, a.threads)
    hist = cf.read_dat(os.path.join(wd, "unit.dat"))
    t = np.array([h["t"] for h in hist]); uB = np.array([h["uB"] for h in hist])
    D = cf.D_NOM * (span0 + uB) / span0
    faceA = np.abs(X[:, 1]) < 1e-7; faceB = np.abs(X[:, 1] - cf.DS) < 1e-7
    pen, strain = ce.scan_frd(os.path.join(wd, "unit.frd"), ntag, X, master, faceA, faceB, (1.0, 2.0))
    contact_D = next((cf.D_NOM * pb / cf.DS for tm, p, pb in pen if tm <= 1 + 1e-9 and p > ce.PENETRATION_MM), None)
    w = node_weights(X, conn - 1)
    end = {round(h["t"]): h for h in hist if abs(h["t"] - round(h["t"])) < 1e-9 and round(h["t"]) in (1, 2, 3)}
    u_exp, u_rel = end[2]["uB"], end[3]["uB"]
    span_rel = span0 + u_rel
    cr = [h for h in hist if h["t"] > 3 + 1e-9]
    frac = np.array([0.0] + [(span_rel - (span0 + h["uB"] - h["uA"])) / span_rel for h in cr])
    Ncr = np.array([0.0] + [-h["N"] for h in cr])
    f10 = float(np.interp(cf.CRUSH, frac, Ncr)) if frac.max() >= cf.CRUSH else float("nan")
    R_dep = cf.R_MEAN * (span_rel / span0)
    res = dict(design=a.design, model="unit", h_mm=a.h, nz=a.nz, nodes=int(len(ntag)), crimp_target_mm=a.crimp_mm,
               expand_mm=a.expand_mm, release_force_N=rf, runtime_s=runtime,
               crimp_reached_mm=float(D[np.where(np.isclose(t, 1.0))[0][-1]]), first_interference_mm=contact_D,
               max_penetration_in_crimp_um=1000 * max([p for tm, p, _ in pen if tm <= 1 + 1e-9] or [0.0]),
               crimp_force_hoop_N=float(-end[1]["N"]),
               expanded_mm=cf.D_NOM * (span0 + u_exp) / span0, released_mm=cf.D_NOM * span_rel / span0,
               recoil_pct=float(100 * (u_exp - u_rel) / (span0 + u_exp)),
               strain_crimp=strain_stats(strain[1.0], w), strain_expand=strain_stats(strain[2.0], w),
               crush_force_10pct_hoop_N=f10, radial_strength_kPa=float(f10 / R_dep / cf.PITCH * 1e3),
               crush_curve={"fraction": frac.tolist(), "force_hoop_N": Ncr.tolist()})
    json.dump(res, open(os.path.join(wd, "unit.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != "crush_curve"}, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True)
    ap.add_argument("--h", type=float, default=0.04); ap.add_argument("--nz", type=int, default=2)
    ap.add_argument("--crimp-mm", type=float, default=1.1); ap.add_argument("--expand-mm", type=float, default=3.4)
    ap.add_argument("--k-pen", type=float, default=1e7, help="contact penalty stiffness, MPa/mm")
    ap.add_argument("--threads", type=int, default=16); ap.add_argument("--out", default=os.path.join(HERE, "ring_runs"))
    ap.add_argument("--reference", action="store_true", help="run the crown unit (mirror planes) with the same mesh and loads")
    ap.add_argument("--no-crush", action="store_true")
    ap.add_argument("--no-contact", action="store_true", help="leave contact out (to see what it changes)")
    ap.add_argument("--crush-frac", type=float, default=0.12, help="crush: radial shrink of the released ring (read at 10%%)")
    ap.add_argument("--reuse", choices=("plain", "ramped"), default=None,
                    help="job 1 already ran in the output folder: skip it; 'ramped' if its release was ramped")
    ap.add_argument("--mesh-only", action="store_true")
    ap.add_argument("--flat-tol", type=float, default=0.9, help="faces with |n_z| above this are left out of contact")
    ap.add_argument("--post-only", action="store_true", help="recompute ring.json from finished jobs 1 and 2")
    ap.add_argument("--gap-only", action="store_true", help="recompute the crimp gap curve of a finished job 1")
    a = ap.parse_args()
    load_extra_designs()
    d = cf.design_params(a.design)
    if a.post_only:
        wd = os.path.join(a.out, f"{a.design}_h{a.h:g}_nz{a.nz}", "ring")
        X, conn, unit, flat, vu, vr = build_ring(d, a.h, a.nz)
        even, odd = contact_faces(conn, flat, unit, a.flat_tol)
        z0 = np.where(np.abs(flat[:, 2]) < 1e-9)[0]
        old = json.load(open(os.path.join(wd, "ring.json")))
        keep = {k: old[k] for k in ("nodes", "elements", "contact_faces_even", "contact_faces_odd", "abluminal_metal_area_mm2",
                                    "metal_volume_ring_mm3", "metal_volume_unit_flat_mm3", "release_ramped", "job1_runtime_s",
                                    "crush_runtime_s", "crush_step_failed") if k in old}
        res = dict(design=a.design, model="ring", h_mm=a.h, nz=a.nz, crimp_target_mm=a.crimp_mm, expand_mm=a.expand_mm,
                   contact=not a.no_contact, k_penalty_MPa_per_mm=a.k_pen, flat_tol=a.flat_tol, **keep)
        rows = read_ring_dat(os.path.join(wd, "ring.dat"))
        res.update(post_ring(wd, X, conn, flat, even, odd, rows, 0.0, 0.0))
        if os.path.exists(os.path.join(wd, "crush", "crush.frd")):
            res.update(post_crush(os.path.join(wd, "crush"), X, z0, a.crush_frac, res["released_mm"]))
        json.dump(res, open(os.path.join(wd, "ring.json"), "w"), indent=1)
        print(json.dumps({k: v for k, v in res.items() if k not in ("crush_curve", "crimp_gap_curve", "strain_crimp", "strain_expand")}))
        return
    if a.gap_only:
        wd = os.path.join(a.out, f"{a.design}_h{a.h:g}_nz{a.nz}", "ring")
        X, conn, unit, flat, vu, vr = build_ring(d, a.h, a.nz)
        even, odd = contact_faces(conn, flat, unit, a.flat_tol)
        rows = read_ring_dat(os.path.join(wd, "ring.dat")); U = scan_frd(os.path.join(wd, "ring.frd"), len(X))[0]
        byt = {round(r["t"], 9): r for r in rows if "ur" in r}
        gap = []
        for tm in sorted(U):
            if tm <= 1.0 + 1e-9:
                g, where = closest_approach(X, U[tm], conn, even, odd)
                r = byt.get(round(tm, 9))
                gap.append({"t": tm, "D_mm": cf.D_NOM * (1 + r["ur"] / cf.R_MEAN) if r else None, "gap_um": 1000 * g, "where": where})
        touch = [g for g in gap if g["gap_um"] < 1.0]
        out = {"crimp_gap_curve": gap, "first_contact_D_mm": touch[0]["D_mm"] if touch else None, "min_gap_at_crimp_um": gap[-1]["gap_um"]}
        json.dump(out, open(os.path.join(wd, "gap.json"), "w"), indent=1)
        print(json.dumps({k: v for k, v in out.items() if k != "crimp_gap_curve"}), [(round(g["D_mm"], 3), round(g["gap_um"], 2)) for g in gap if g["D_mm"]][::3])
        return
    if a.mesh_only:
        X, conn, unit, flat, vu, vr = build_ring(d, a.h, a.nz)
        even, odd = contact_faces(conn, flat, unit)
        print(json.dumps({"nodes": len(X), "elements": len(conn), "even": len(even), "odd": len(odd), "vol_ring": vr, "vol_unit": vu}))
        return
    (run_reference if a.reference else run_ring)(a, d)


if __name__ == "__main__":
    main()
