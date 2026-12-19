#!/usr/bin/env python3
"""Crimp-and-expand test of one stent crown unit (same model as crown_fea.py).

Load history:
  1 crimp    close the ring from 3.2 mm to the crimp target (default 1.1 mm)
  2 expand   open it to 3.4 mm (balloon expansion with a little overexpansion)
  3 release  let go; the springback is the recoil

Reported per design:
  * interference: the unit's neighbours are its mirror images across the two crown-tip planes,
    so any point that passes through one of those planes by more than 3 um overlaps the
    neighbouring strut. The model has no contact, so the first diameter where that happens is
    reported, and anything after it is not physical.
  * permanent strain at the end of crimping and of expansion (99.9th percentile by metal volume
    and the single highest value), against the fracture strain of L605 (0.37);
  * balloon pressure needed to reach the 3.2 mm nominal diameter: hoop force / (radius x stent
    length per ring);
  * recoil after release, foreshortening (axial length of the ring, crimped to released) and the
    metal coverage of the artery wall after release.

Strut width comes from the design entry (params.width_um, default 100 um; crown_fea.strut_width):
a wider strut leaves less room between neighbouring arms, so it collides at a larger diameter.

Run from cfd/:  python3 strength/crimp_expand.py --design H2_round_bigfillet --out /workspace/crimp
"""
import argparse, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); CFD = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(CFD, "opt"))
import crown_fea as cf

PENETRATION_MM = 0.003


def read_inp_mesh(path):
    X, E, mode = {}, [], None
    for line in open(path):
        if line.startswith("*"):
            u = line.upper()
            mode = "N" if u.startswith("*NODE") and not (u.startswith("*NODE PRINT") or u.startswith("*NODE FILE")) else ("E" if u.startswith("*ELEMENT") else None)
            continue
        p = line.split(",")
        if mode == "N":
            X[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
        elif mode == "E":
            E.append([int(v) for v in p[1:11]])
    return X, np.array(E)


def scan_frd(path, ids, P, master, faceA, faceB, keep_times):
    """Stream the .frd: for every displacement block, the deepest penetration through either
    mirror plane; for the requested times, the permanent-strain field."""
    pos = {n: i for i, n in enumerate(ids)}
    pen, strain, tm, name, cur = [], {}, None, None, None
    for line in open(path):
        if line.startswith("  100C"):
            tm = float(line[12:25])
        elif line.startswith(" -4"):
            name = line[5:13].strip()
            cur = np.zeros((len(ids), 3)) if name.startswith("DISP") else (np.zeros(len(ids)) if name.startswith("PE") else None)
        elif line.startswith(" -1") and cur is not None:
            i = pos.get(int(line[3:13]))
            if i is not None:
                if cur.ndim == 2:
                    cur[i] = [float(line[13:25]), float(line[25:37]), float(line[37:49])]
                else:
                    cur[i] = float(line[13:25])
        elif line.startswith(" -3") and cur is not None:
            if name.startswith("DISP"):
                s_new = P[:, 1] + cur[:, 1]
                planeB = cf.DS + cur[pos[master], 1]
                pa = -s_new[~faceA].min(); pb = (s_new[~faceB] - planeB).max()
                pen.append((tm, float(max(pa, pb)), float(planeB)))
            elif name.startswith("PE"):
                for k in keep_times:
                    if abs(tm - k) < 1e-6:
                        strain[k] = cur.copy()
            cur = None
    return pen, strain


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True)
    ap.add_argument("--h", type=float, default=0.015); ap.add_argument("--nz", type=int, default=3)
    ap.add_argument("--crimp-mm", type=float, default=1.1); ap.add_argument("--expand-mm", type=float, default=3.4)
    ap.add_argument("--threads", type=int, default=4); ap.add_argument("--out", default=os.path.join(HERE, "crimp_runs"))
    a = ap.parse_args()
    try:
        import designs as dz
        import glob
        for f in sorted(glob.glob(os.path.join(CFD, "opt", "round*_candidates.json"))):
            dz.add_to_config([c["entry"] for c in json.load(open(f)) if "entry" in c])
    except FileNotFoundError:
        pass
    d = cf.design_params(a.design)
    wd = os.path.join(a.out, a.design); os.makedirs(wd, exist_ok=True)
    ntag, X, etag, conn, volume, bb, phi = cf.build_mesh(d, a.h, a.nz)
    d_crimp = cf.DS * (a.crimp_mm / cf.D_NOM - 1); d_exp = cf.DS * (a.expand_mm / cf.D_NOM - 1)
    steps = [("crimp", "disp", d_crimp), ("expand", "disp", d_exp), ("release", "release", None)]
    inp = os.path.join(wd, "ce.inp")
    master = cf.write_inp(inp, ntag, X, etag, conn, steps, every_increment=True)
    os.environ.setdefault("CCX_TIMEOUT_S", "10800")
    try:
        runtime = cf.run_ccx("ce", wd, a.threads)
    except RuntimeError:
        hist = cf.read_dat(os.path.join(wd, "ce.dat"))
        h2 = [h for h in hist if abs(h["t"] - 2.0) < 1e-9]
        if not h2:
            raise
        steps[2] = ("release", "release", h2[-1]["N"])
        master = cf.write_inp(inp, ntag, X, etag, conn, steps, release_force=h2[-1]["N"], every_increment=True)
        runtime = cf.run_ccx("ce", wd, a.threads)
    hist = cf.read_dat(os.path.join(wd, "ce.dat"))
    t = np.array([h["t"] for h in hist]); uB = np.array([h["uB"] for h in hist]); N = np.array([h["N"] for h in hist])
    uBx = np.array([h.get("uBx", 0.0) for h in hist])
    D = cf.D_NOM * (cf.DS + uB) / cf.DS
    Xd, E = read_inp_mesh(inp)
    ids = np.array(sorted(Xd)); P = np.array([Xd[n] for n in ids])
    faceA = np.abs(P[:, 1]) < 1e-7; faceB = np.abs(P[:, 1] - cf.DS) < 1e-7
    pen, strain = scan_frd(os.path.join(wd, "ce.frd"), ids, P, master, faceA, faceB, (1.0, 2.0))
    # first interference during crimping
    contact_D = None
    for tm, p, planeB in pen:
        if tm <= 1.0 + 1e-9 and p > PENETRATION_MM:
            contact_D = cf.D_NOM * planeB / cf.DS; break
    max_pen_crimp = max([p for tm, p, _ in pen if tm <= 1.0 + 1e-9] or [0.0])
    # strain statistics by metal volume
    pos = {n: i for i, n in enumerate(ids)}; c = np.vectorize(pos.get)(E)
    v6 = np.abs(np.einsum("ij,ij->i", np.cross(P[c[:, 1]] - P[c[:, 0]], P[c[:, 2]] - P[c[:, 0]]), P[c[:, 3]] - P[c[:, 0]]))
    w = np.zeros(len(ids)); np.add.at(w, c.ravel(), np.repeat(v6 / 60, 10))
    def stats_(e):
        o = np.argsort(e); cw = np.cumsum(w[o]) / w.sum()
        return {"p99_9": float(e[o][np.searchsorted(cw, 0.999)]), "p99": float(e[o][np.searchsorted(cw, 0.99)]), "max": float(e.max()),
                "volume_pct_past_fracture": float(100 * w[e > cf.FRACTURE_TRUE_STRAIN].sum() / w.sum())}
    exp_mask = (t > 1 + 1e-9) & (t <= 2 + 1e-9)
    tt, DD, NN = t[exp_mask], D[exp_mask], N[exp_mask]
    p_nom = float(np.interp(cf.D_NOM, DD, NN) / (cf.R_MEAN * cf.PITCH) * 1e3) if DD.max() >= cf.D_NOM else float("nan")
    i1 = int(np.where(np.isclose(t, 1.0))[0][-1]); i2 = int(np.where(np.isclose(t, 2.0))[0][-1]); i3 = len(t) - 1
    L0 = cf.DX + 2 * cf.RHO
    L_crimp, L_rel = L0 + uBx[i1], L0 + uBx[i3]
    foot = cf.footprint(d)[1].area      # strut footprint on the artery wall (fillets included), mm^2
    res = {"design": a.design, "strut_width_um": cf.strut_width(d) * 1e3,
           "strut_width_arm_um": (cf.strut_width_arm(d) or 0.0) * 1e3, "strut_thickness_um": cf.strut_thickness(d) * 1e3,
           "apex_snap_um": cf.APEX_SNAP_UM,
           "crimp_target_mm": a.crimp_mm, "crimp_reached_mm": float(D[i1]),
           "first_interference_mm": contact_D, "max_penetration_in_crimp_um": max_pen_crimp * 1000,
           "reaches_target_without_interference": contact_D is None,
           "crimp_force_N": float(-N[i1]), "strain_crimp": stats_(strain[1.0]), "strain_expand": stats_(strain[2.0]),
           "pressure_to_nominal_kPa": p_nom, "pressure_to_nominal_atm": p_nom / 101.325,
           "expanded_mm": float(D[i2]), "released_mm": float(D[i3]), "recoil_pct": float(100 * (D[i2] - D[i3]) / D[i2]),
           "foreshortening_pct": float(100 * (L_crimp - L_rel) / L_crimp),
           "unit_length_crimped_mm": float(L_crimp), "unit_length_released_mm": float(L_rel),
           "metal_coverage_released_pct": float(100 * foot / ((cf.DS + uB[i3]) * cf.PITCH)),
           "metal_volume_mm3": volume, "runtime_s": runtime}
    json.dump(res, open(os.path.join(wd, "crimp_expand.json"), "w"), indent=1)
    print(json.dumps(res))


if __name__ == "__main__":
    main()
