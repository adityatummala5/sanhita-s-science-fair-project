#!/usr/bin/env python3
"""Validation case 2: platelet adhesion to collagen downstream of a sudden tube expansion,
Karino T, Goldsmith HL 1979, Microvasc Res 17:238-262, as replotted and simulated by Sorensen (2002
dissertation, University of Pittsburgh, Chapter 4).

Geometry: a 0.917 mm tube opening into a 3.00 mm collagen-coated tube (step 1.04 mm). Washed human
platelets with red cells at 0% or 20% hematocrit (Hct), Reynolds number (Re) 38 in the small tube,
1 minute of flow. Measured: adherent platelets per 1000 um^2 along the large tube.

Ours: axisymmetric steady laminar Newtonian flow (OpenFOAM simpleFoam on a 5 degree wedge, run through
the pipeline's Docker backend), then Lagrangian platelets with the project model's transport and
adhesion rules (pipeline/platelets.py: dx = u dt + sqrt(2 D dt) N, D = D_B + 0.15 a^2 Hct (1-Hct)^0.8
shear rate, adhesion probability 1 - exp(-k dt / delta) inside a 3 um reaction layer). Differences from
the stent runs, stated in the README: the tracker below works in this axisymmetric geometry (a
rectilinear (z, r) grid instead of the stent mesh), activation and aggregation are off (the suspension
had no plasma proteins and apyrase blocked ADP; Sorensen also turned them off), parcels carry
importance weights (more parcels near the wall), and the tube starts full of platelets.

Stages (run from cfd/):
  python3 validation/karino_goldsmith.py flow --hct 0.2         # build + solve the wedge case
  python3 validation/karino_goldsmith.py grid --hct 0.2         # resample the flow onto a (z, r) grid
  python3 validation/karino_goldsmith.py track --hct 0.2 --krs 3.7e-6 --seed 1 --tag coded
  python3 validation/karino_goldsmith.py summary [--hct 0.2]  # normalised table of every finished run

The summary stage needs only numpy and the committed files: seeds/hct<H>_<tag>_seed<N>/profile.csv and
summary.json, and digitized_sorensen2002.csv. Each profile is divided by its own plateau (mean over
z = 10 to 18 mm); the peak is the highest value and the minimum the lowest value from the first point
after the step up to the start of the plateau. Writes summary.csv in the results folder and prints the
README table.
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CFD = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(CFD, "pipeline"))
sys.path.insert(0, CFD)

OUT = os.path.join(CFD, "results", "5_validation", "karino_goldsmith1979")
A = 0.917 / 2          # small tube radius (mm)
RB = 1.50              # large tube radius (mm)
L_UP = 1.5             # small tube length modelled upstream of the step (mm)
L_DN = 25.0            # large tube length (mm), as in Sorensen's domain
WEDGE = 2.5            # half angle (deg)
# Sorensen Table 7 (p. 67): Re 38 in the small tube; viscosity from Re with density 1.05 g/cm3
CASES = {0.0: dict(U=0.043, mu=0.0110e-1, rho=1050.0), 0.2: dict(U=0.090, mu=0.0230e-1, rho=1050.0)}
CONC_PER_UL = 5.0e5    # 4.5e8 resting + 0.5e8 activated per ml (Sorensen Table 7) -> 5e5 per uL, all resting here


def case_dir(hct):
    return os.path.join(CFD, "runs", "karino_goldsmith", f"hct{int(round(hct * 100))}")


# ----------------------------------------------------------------------------------------------
def write_case(cdir, hct):
    import case as fc
    c = CASES[hct]
    th = math.radians(WEDGE)
    cs, sn = math.cos(th), math.sin(th)

    def v(x, r, s):
        return f"({x:.9f} {r * cs:.9f} {s * r * sn:.9f})"

    # vertices: axis points shared by both wedge sides
    xs = [-L_UP, 0.0, L_DN]
    verts, idx = [], {}

    def add(key, txt):
        idx[key] = len(verts)
        verts.append(txt)
    for i, x in enumerate(xs):
        add(("ax", i), f"({x:.6f} 0 0)")
        for s, nm in ((-1, "m"), (1, "p")):
            add(("a", i, nm), v(x, A, s))
            if i > 0:
                add(("b", i, nm), v(x, RB, s))
    ax = lambda i: idx[("ax", i)]  # noqa: E731
    a = lambda i, n: idx[("a", i, n)]  # noqa: E731
    b = lambda i, n: idx[("b", i, n)]  # noqa: E731
    # cell counts and grading (mm): fine at the step, at the small tube lip and at the outer wall
    n_up, n_dn, n_core, n_ann = 60, 900, 24, 110
    g_dn = "((0.12 0.30 4) (0.28 0.35 3) (0.60 0.35 3))"      # 10 um at the step growing downstream
    g_ann = "((0.25 0.30 0.25) (0.45 0.30 1) (0.30 0.40 0.1))"  # fine at r = A and at r = RB
    blocks = [
        f"hex ({ax(0)} {ax(1)} {a(1,'m')} {a(0,'m')} {ax(0)} {ax(1)} {a(1,'p')} {a(0,'p')}) "
        f"({n_up} {n_core} 1) simpleGrading (0.5 1 1)",
        f"hex ({ax(1)} {ax(2)} {a(2,'m')} {a(1,'m')} {ax(1)} {ax(2)} {a(2,'p')} {a(1,'p')}) "
        f"({n_dn} {n_core} 1) simpleGrading ({g_dn} 1 1)",
        f"hex ({a(1,'m')} {a(2,'m')} {b(2,'m')} {b(1,'m')} {a(1,'p')} {a(2,'p')} {b(2,'p')} {b(1,'p')}) "
        f"({n_dn} {n_ann} 1) simpleGrading ({g_dn} {g_ann} 1)",
    ]
    bnd = f"""
    inlet  {{ type patch; faces (({ax(0)} {a(0,'m')} {a(0,'p')} {ax(0)})); }}
    outlet {{ type patch; faces (({ax(2)} {ax(2)} {a(2,'p')} {a(2,'m')}) ({a(2,'m')} {a(2,'p')} {b(2,'p')} {b(2,'m')})); }}
    smallWall {{ type wall; faces (({a(0,'m')} {a(1,'m')} {a(1,'p')} {a(0,'p')})); }}
    stepFace  {{ type wall; faces (({a(1,'m')} {a(1,'p')} {b(1,'p')} {b(1,'m')})); }}
    largeWall {{ type wall; faces (({b(1,'m')} {b(1,'p')} {b(2,'p')} {b(2,'m')})); }}
    wedgeM {{ type wedge; faces (({ax(0)} {ax(1)} {a(1,'m')} {a(0,'m')}) ({ax(1)} {ax(2)} {a(2,'m')} {a(1,'m')})
                                ({a(1,'m')} {a(2,'m')} {b(2,'m')} {b(1,'m')})); }}
    wedgeP {{ type wedge; faces (({ax(0)} {a(0,'p')} {a(1,'p')} {ax(1)}) ({ax(1)} {a(1,'p')} {a(2,'p')} {ax(2)})
                                ({a(1,'p')} {b(1,'p')} {b(2,'p')} {a(2,'p')})); }}
    axis {{ type empty; faces (); }}
"""
    os.makedirs(os.path.join(cdir, "system"), exist_ok=True)
    fc._w(f"{cdir}/system/blockMeshDict", fc.HEADER.format(cls="dictionary", obj="blockMeshDict") + f"""
convertToMeters 0.001;
vertices
(
    {chr(10).join('    ' + t for t in verts)}
);
blocks
(
    {chr(10).join('    ' + t for t in blocks)}
);
boundary
(
{bnd}
);
""")
    nu = c["mu"] / c["rho"]
    fc._w(f"{cdir}/constant/transportProperties", fc.HEADER.format(cls="dictionary", obj="transportProperties")
          + f"transportModel Newtonian;\nnu {nu:.6e};\n")
    fc._w(f"{cdir}/constant/turbulenceProperties", fc.HEADER.format(cls="dictionary", obj="turbulenceProperties")
          + "simulationType laminar;\n")
    fc.write_schemes(cdir, steady=True)
    fc._w(f"{cdir}/system/controlDict", fc.HEADER.format(cls="dictionary", obj="controlDict") + """
application simpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime 2500; deltaT 1;
writeControl timeStep; writeInterval 2500; purgeWrite 1; writeFormat binary; writePrecision 10;
timeFormat general; runTimeModifiable true;
""")
    # parabolic inlet with mean velocity U (fully developed, as in Sorensen)
    R = A * 1e-3
    U = c["U"]
    fc._w(f"{cdir}/system/setInlet.txt", f"U {U}\n")
    inlet = ("""
    inlet
    {
        type            codedFixedValue;
        value           uniform (0 0 0);
        name            parabolicInlet;
        code
        #{
            const vectorField& Cf = patch().Cf();
            vectorField& field = *this;
            forAll(Cf, i)
            {
                const scalar r = Foam::sqrt(sqr(Cf[i].y()) + sqr(Cf[i].z()));
                field[i] = vector(2.0*%(U)g*(1.0 - sqr(r/%(R)g)), 0, 0);
            }
        #};
    }""" % {"U": U, "R": R})
    walls = "\n".join(f"    {w} {{ type noSlip; }}" for w in ("smallWall", "stepFace", "largeWall"))
    side = "    wedgeM { type wedge; }\n    wedgeP { type wedge; }\n    axis { type empty; }"
    fc._w(f"{cdir}/0/U", fc.HEADER.format(cls="volVectorField", obj="U") + f"""
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{{{inlet}
    outlet {{ type zeroGradient; }}
{walls}
{side}
}}
""")
    pw = "\n".join(f"    {w} {{ type zeroGradient; }}" for w in ("smallWall", "stepFace", "largeWall"))
    fc._w(f"{cdir}/0/p", fc.HEADER.format(cls="volScalarField", obj="p") + f"""
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{{
    inlet {{ type zeroGradient; }}
    outlet {{ type fixedValue; value uniform 0; }}
{pw}
{side}
}}
""")


def stage_flow(hct):
    import run
    cdir = case_dir(hct)
    if os.path.exists(os.path.join(cdir, "done.json")):
        print("flow exists")
        return
    write_case(cdir, hct)
    run.setup_backend("docker")
    t0 = time.time()
    run.sh(["blockMesh"], cdir, "blockMesh")
    out = run.sh(["checkMesh"], cdir, "checkMesh")
    run.sh(["simpleFoam"], cdir, "simpleFoam")
    json.dump({"hct": hct, "mesh_ok": "Mesh OK" in out, "minutes": (time.time() - t0) / 60},
              open(os.path.join(cdir, "done.json"), "w"))


# ----------------------------------------------------------------------------------------------
def _grid_axes():
    z = np.concatenate([np.arange(-L_UP, 0.0, 0.01), np.arange(0.0, 10.0, 0.01), np.arange(10.0, L_DN + 1e-9, 0.025)])
    r = np.concatenate([np.arange(0.0, A - 0.02, 0.005), np.arange(A - 0.02, A + 0.02, 0.001),
                        np.arange(A + 0.02, RB - 0.05, 0.005), np.arange(RB - 0.05, RB + 1e-9, 0.001)])
    return np.unique(np.round(z, 6)), np.unique(np.round(r, 6))


def stage_grid(hct):
    """(z, r) grid of axial and radial velocity (mm/s) and shear rate (1/s); zero in the solid."""
    import pyvista as pv
    from scipy.interpolate import LinearNDInterpolator
    cdir = case_dir(hct)
    open(os.path.join(cdir, "case.foam"), "a").close()
    rd = pv.OpenFOAMReader(os.path.join(cdir, "case.foam"))
    rd.set_active_time_value(max(t for t in rd.time_values if t > 0))
    data = rd.read()
    vol = data["internalMesh"]
    C = np.asarray(vol.cell_centers().points) * 1e3
    U = np.asarray(vol.cell_data["U"]) * 1e3
    rr = np.hypot(C[:, 1], C[:, 2])
    uz = U[:, 0]
    ur = (U[:, 1] * C[:, 1] + U[:, 2] * C[:, 2]) / np.maximum(rr, 1e-12)
    pts = [np.c_[C[:, 0], rr]]
    vals = [np.c_[uz, ur]]
    for name in ("smallWall", "stepFace", "largeWall"):
        bp = data["boundary"][name]
        F = np.asarray(bp.cell_centers().points) * 1e3
        pts.append(np.c_[F[:, 0], np.hypot(F[:, 1], F[:, 2])])
        vals.append(np.zeros((len(F), 2)))
    bp = data["boundary"]["inlet"]   # inlet profile values
    F = np.asarray(bp.cell_centers().points) * 1e3
    Ui = np.asarray(bp.cell_data["U"]) * 1e3
    pts.append(np.c_[F[:, 0], np.hypot(F[:, 1], F[:, 2])])
    vals.append(np.c_[Ui[:, 0], np.zeros(len(F))])
    P, V = np.vstack(pts), np.vstack(vals)
    # mirror across the axis so the interpolation is defined at r = 0
    P = np.vstack([P, P * [1, -1]])
    V = np.vstack([V, V * [1, -1]])
    zg, rg = _grid_axes()
    Z, Rg = np.meshgrid(zg, rg, indexing="ij")
    f = LinearNDInterpolator(P, V, fill_value=0.0)
    G = f(np.c_[Z.ravel(), Rg.ravel()]).reshape(len(zg), len(rg), 2)
    solid = ((Z < 0) & (Rg > A)) | (Rg > RB)
    G[solid] = 0.0
    uzg, urg = G[..., 0], G[..., 1]
    duz_dz, duz_dr = np.gradient(uzg, zg, rg)
    dur_dz, dur_dr = np.gradient(urg, zg, rg)
    hoop = np.where(Rg > 1e-9, urg / np.maximum(Rg, 1e-9), dur_dr)
    gam = np.sqrt(2 * (duz_dz ** 2 + dur_dr ** 2 + hoop ** 2) + (duz_dr + dur_dz) ** 2)
    gam[solid] = 0.0
    np.savez_compressed(os.path.join(cdir, "grid.npz"), z=zg, r=rg, uz=uzg, ur=urg, gamma=gam)
    # reattachment length: wall shear changes sign on the large tube wall
    j = np.searchsorted(rg, RB - 0.003)
    near = uzg[:, j]
    dn = zg > 0.05
    zz, uu = zg[dn], near[dn]
    neg = np.where(uu < 0)[0]
    reatt = float(zz[neg[-1] + 1]) if len(neg) else 0.0
    sel = (zg > 15) & (zg < 20)
    info = {"reattachment_mm": reatt, "wall_shear_rate_plateau_per_s": float(gam[sel, -2].mean()),
            "max_uz_mm_s": float(uzg.max())}
    json.dump(info, open(os.path.join(cdir, "grid_info.json"), "w"), indent=2)
    print(info)


class Grid:
    def __init__(self, path):
        g = np.load(path)
        self.z, self.r = g["z"], g["r"]
        self.F = np.stack([g["uz"], g["ur"], g["gamma"]], -1)

    def __call__(self, z, r):
        z = np.clip(z, self.z[0], self.z[-1] - 1e-9)
        r = np.clip(r, 0.0, self.r[-1] - 1e-9)
        i = np.clip(np.searchsorted(self.z, z) - 1, 0, len(self.z) - 2)
        j = np.clip(np.searchsorted(self.r, r) - 1, 0, len(self.r) - 2)
        tz = ((z - self.z[i]) / (self.z[i + 1] - self.z[i]))[:, None]
        tr = ((r - self.r[j]) / (self.r[j + 1] - self.r[j]))[:, None]
        F = self.F
        return ((1 - tz) * (1 - tr) * F[i, j] + tz * (1 - tr) * F[i + 1, j]
                + (1 - tz) * tr * F[i, j + 1] + tz * tr * F[i + 1, j + 1])


# ----------------------------------------------------------------------------------------------
def track(hct, krs, seed, tag, t_end=60.0, dt=2e-3, n_fill=300_000, inj_per_s=40_000, bin_mm=0.5):
    """Platelets in the full tube (3D positions, axisymmetric flow). Every parcel carries a weight in
    real platelets so that half the parcels sit within 0.1 mm of the large tube wall (initial fill) or
    in the outer 40 um of the inlet (injection), where the deposits come from; the weights keep the
    real concentration everywhere. Deposits are counted per 1000 um^2 of the large tube wall."""
    import platelets as pl
    out = os.path.join(OUT, "seeds", f"hct{int(round(hct * 100))}_{tag}_seed{seed}")
    os.makedirs(out, exist_ok=True)
    if os.path.exists(os.path.join(out, "summary.json")) or os.path.exists(os.path.join(out, "running")):
        print("already done or running:", out)
        return
    open(os.path.join(out, "running"), "w").close()
    cdir = case_dir(hct)
    gr = Grid(os.path.join(cdir, "grid.npz"))
    p = pl.PlateletParams(hematocrit=hct, k_rs_m_s=krs)
    rng = np.random.default_rng(seed)
    alpha = 0.15 * (p.rbc_radius_um * 1e-3) ** 2 * hct * (1 - hct) ** 0.8      # mm2
    D_B = p.D_brownian_m2_s * 1e6
    delta = p.reaction_layer_um * 1e-3
    prob = 1 - math.exp(-krs * 1e3 * dt / delta)
    conc = CONC_PER_UL                                                   # per mm3
    U = CASES[hct]["U"] * 1e3                                           # mm/s
    Q = U * math.pi * A ** 2                                            # mm3/s

    # ---- initial fill: half uniform in volume, half in the 0.1 mm shell at the large tube wall
    vol_up, vol_dn = math.pi * A ** 2 * L_UP, math.pi * RB ** 2 * L_DN
    shell = 0.1
    vol_shell = math.pi * (RB ** 2 - (RB - shell) ** 2) * L_DN
    n1 = n_fill // 2
    zu = rng.uniform(-L_UP, L_DN, 4 * n1)
    ru = np.sqrt(rng.uniform(0, 1, 4 * n1)) * np.where(zu < 0, A, RB)
    # accept by volume density (the small tube is thinner): keep with prob (R(z)/RB)^2 ... uniform in volume
    keep = rng.uniform(0, 1, 4 * n1) < (np.where(zu < 0, A, RB) / RB) ** 2
    zu, ru = zu[keep][:n1], ru[keep][:n1]
    zs = rng.uniform(0, L_DN, n_fill - n1)
    rs = np.sqrt(rng.uniform((RB - shell) ** 2, RB ** 2, n_fill - n1))
    vol_tot = vol_up + vol_dn
    # mixture density of the sampler at each point (per mm3), and the weight that keeps conc
    def w_fill(z, r):
        dens = 0.5 * n_fill / vol_tot + np.where((z > 0) & (r > RB - shell), 0.5 * n_fill / vol_shell, 0.0)
        return conc / dens
    z0 = np.r_[zu, zs]
    r0 = np.r_[ru, rs]
    ph = rng.uniform(0, 2 * math.pi, len(z0))
    pos = np.c_[z0, r0 * np.cos(ph), r0 * np.sin(ph)]
    wt = w_fill(z0, r0)

    # ---- inlet injection: flux-weighted radius, half over the whole inlet, half in the outer 40 um
    edge = 0.04
    s_e = (A - edge) / A
    frac_edge = (1 - s_e ** 2) ** 2               # share of the Poiseuille flux outside r = A - edge

    def sample_inlet(n):
        # flux pdf in s = r/A: f(s) = 4 s (1 - s^2) ; inverse CDF via u = 1-(1-s^2)^2
        n_all = n // 2
        u = rng.uniform(0, 1, n_all)
        s_all = np.sqrt(1 - np.sqrt(1 - u))
        u2 = rng.uniform(0, frac_edge, n - n_all)  # restricted to the outer band: 1-(1-s^2)^2 > 1-frac_edge
        s_band = np.sqrt(1 - np.sqrt(frac_edge - u2))
        s = np.r_[s_all, s_band]
        dens = 0.5 / 1.0 + np.where(s > s_e, 0.5 / frac_edge, 0.0)   # sampler density relative to flux pdf
        return s * A, 1.0 / dens
    inj_carry = 0.0
    w_inj_base = conc * Q / inj_per_s             # platelets per parcel before importance weighting

    dep_z, dep_w, dep_t = [], [], []
    t = 0.0
    t0 = time.time()
    n_steps = int(round(t_end / dt))
    for step in range(n_steps):
        inj_carry += inj_per_s * dt
        n_new = int(inj_carry)
        inj_carry -= n_new
        if n_new:
            rnew, wf = sample_inlet(n_new)
            phn = rng.uniform(0, 2 * math.pi, n_new)
            zn = np.full(n_new, -L_UP) + rng.uniform(0, 1, n_new) * dt * 2 * U * (1 - (rnew / A) ** 2)
            pos = np.vstack([pos, np.c_[zn, rnew * np.cos(phn), rnew * np.sin(phn)]])
            wt = np.r_[wt, w_inj_base * wf]
        z = pos[:, 0]
        r = np.hypot(pos[:, 1], pos[:, 2])
        F = gr(z, r)
        rs_ = np.maximum(r, 1e-12)
        vel = np.c_[F[:, 0], F[:, 1] * pos[:, 1] / rs_, F[:, 1] * pos[:, 2] / rs_]
        D = D_B + alpha * F[:, 2]
        new = pos + vel * dt + np.sqrt(2 * D * dt)[:, None] * rng.standard_normal(pos.shape)
        zn, rn = new[:, 0], np.hypot(new[:, 1], new[:, 2])
        # step face (z = 0, A < r < RB): a step from z > 0 to z < 0 outside the small tube is mirrored
        cross = (zn < 0) & (rn > A) & (z >= 0)
        zn = np.where(cross, -zn, zn)
        Rw = np.where(zn < 0, A, RB)
        rn2 = np.where(rn > Rw, 2 * Rw - rn, rn)
        scale = np.where(rn > 1e-12, rn2 / np.maximum(rn, 1e-12), 1.0)
        new = np.c_[zn, new[:, 1] * scale, new[:, 2] * scale]
        pos = new
        rr = rn2
        # adhesion to the collagen (large tube wall); resting platelets only (activation off)
        near = (pos[:, 0] > 0) & (RB - rr < delta)
        stick = near & (rng.random(len(pos)) < prob)
        if stick.any():
            dep_z.append(pos[stick, 0])
            dep_w.append(wt[stick])
            dep_t.append(np.full(int(stick.sum()), t))
        gone = stick | (pos[:, 0] > L_DN) | (pos[:, 0] < -L_UP)
        pos, wt = pos[~gone], wt[~gone]
        t += dt
        if step % 5000 == 0:
            print(f"  t = {t:.1f} s  parcels {len(pos):,}  deposits {sum(len(d) for d in dep_z):,}"
                  f"  ({time.time() - t0:.0f} s)", flush=True)
    dz = np.concatenate(dep_z) if dep_z else np.zeros(0)
    dw = np.concatenate(dep_w) if dep_w else np.zeros(0)
    dtm = np.concatenate(dep_t) if dep_t else np.zeros(0)
    edges = np.arange(0.0, L_DN + 1e-9, bin_mm)
    area_um2 = 2 * math.pi * RB * np.diff(edges) * 1e6           # wall area per bin (um2)
    rows = []
    for k in range(len(edges) - 1):
        m = (dz >= edges[k]) & (dz < edges[k + 1])
        m30 = m & (dtm < 30.0)
        rows.append({"z_mm": 0.5 * (edges[k] + edges[k + 1]),
                     "per_1000um2_60s": 1000 * dw[m].sum() / area_um2[k],
                     "per_1000um2_30s": 1000 * dw[m30].sum() / area_um2[k],
                     "parcels": int(m.sum())})
    with open(os.path.join(out, "profile.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    summ = {"hct": hct, "k_rs_m_s": krs, "seed": seed, "tag": tag, "t_end_s": t_end, "dt_s": dt,
            "parcels_deposited": int(len(dz)), "parcels_at_end": int(len(pos)),
            "runtime_min": (time.time() - t0) / 60, "concentration_per_uL": conc,
            "grid_info": json.load(open(os.path.join(cdir, "grid_info.json")))}
    json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=2)
    os.remove(os.path.join(out, "running"))
    print(json.dumps(summ), flush=True)


# ----------------------------------------------------------------------------------------------
PLATEAU_MM = (10.0, 18.0)            # plateau window along the large tube (mm)
MEASURED = {0.0: "KG1979_0Hct_Re38_exp", 0.2: "KG1979_20Hct_Re38_exp"}   # datasets in digitized_sorensen2002.csv
LABELS = {"project": "k_rs {k} (project)", "old_coded": "k_rs {k} (old)",
          "low_k": "k_rs {k} (Sorensen's fit for this suspension)"}


def profile_shape(z, v):
    """Step, peak and minimum of a deposition profile, each divided by the plateau mean."""
    z, v = np.asarray(z, float), np.asarray(v, float)
    plateau = v[(z >= PLATEAU_MM[0]) & (z <= PLATEAU_MM[1])].mean()
    n = v / plateau
    up = z < PLATEAU_MM[0]
    ipk = int(np.argmax(np.where(up, n, -np.inf)))
    imn = int(np.argmin(np.where(up & (np.arange(len(z)) > 0), n, np.inf)))
    return {"step_ratio": n[0], "step_z_mm": z[0], "peak_ratio": n[ipk], "peak_z_mm": z[ipk],
            "min_ratio": n[imn], "min_z_mm": z[imn], "plateau_per_1000um2": plateau}


def stage_summary(hct):
    rows = []
    dig = [r for r in csv.DictReader(l for l in open(os.path.join(OUT, "digitized_sorensen2002.csv")) if not l.startswith("#"))
           if r["dataset"] == MEASURED[hct]]
    sh = profile_shape([float(r["x_mm"]) for r in dig], [float(r["platelets_per_1000um2"]) for r in dig])
    rows.append({"case": "measured", "label": "Measured", "k_rs_m_s": "", "seed": "", **sh, "plateau_parcels_per_bin": "",
                 "reattachment_mm": 5.0 if hct == 0.2 else ""})
    hdir = f"hct{int(round(hct * 100))}_"
    runs = []
    for f in glob.glob(os.path.join(OUT, "seeds", hdir + "*", "summary.json")):
        sm = json.load(open(f))
        runs.append((-sm["k_rs_m_s"], sm["seed"], sm, os.path.dirname(f)))
    for _, _, sm, d in sorted(runs, key=lambda t: t[:2]):
        pr = list(csv.DictReader(open(os.path.join(d, "profile.csv"))))
        z = [float(r["z_mm"]) for r in pr]
        sh = profile_shape(z, [float(r["per_1000um2_60s"]) for r in pr])
        par = [int(r["parcels"]) for r, zz in zip(pr, z) if PLATEAU_MM[0] <= zz <= PLATEAU_MM[1]]
        k = f"{sm['k_rs_m_s']:g}".replace("e-0", "e-")
        rows.append({"case": os.path.basename(d), "label": LABELS.get(sm["tag"], "k_rs {k} (" + sm["tag"] + ")").format(k=k),
                     "k_rs_m_s": sm["k_rs_m_s"], "seed": sm["seed"], **sh,
                     "plateau_parcels_per_bin": round(float(np.mean(par)), 1),
                     "reattachment_mm": sm["grid_info"]["reattachment_mm"]})
    for r in rows:
        for k in ("step_ratio", "peak_ratio", "min_ratio", "plateau_per_1000um2"):
            r[k] = round(float(r[k]), 4)
    out = os.path.join(OUT, "summary.csv" if hct == 0.2 else f"summary_hct{int(round(hct * 100))}.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {os.path.relpath(out, CFD)}\n")
    print("| | At the step | Peak (position) | Minimum (position) | Plateau, per 1000 µm² |")
    print("|---|---|---|---|---|")
    for r in rows:
        pl_ = f"{r['plateau_per_1000um2']:.2f}" if r["case"] == "measured" else f"{r['plateau_per_1000um2']:.1f}"
        print(f"| {r['label']} | {r['step_ratio']:.2f} (z = {r['step_z_mm']:g} mm) | {r['peak_ratio']:.2f} ({r['peak_z_mm']:g} mm) "
              f"| {r['min_ratio']:.2f} ({r['min_z_mm']:g} mm) | {pl_} |")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["flow", "grid", "track", "summary"])
    ap.add_argument("--hct", type=float, default=0.2)
    ap.add_argument("--krs", type=float, default=3.7e-6)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tag", default="coded")
    ap.add_argument("--t-end", type=float, default=60.0)
    ap.add_argument("--n-fill", type=int, default=300_000)
    ap.add_argument("--inj", type=int, default=40_000)
    a = ap.parse_args()
    os.chdir(CFD)
    if a.stage == "flow":
        stage_flow(a.hct)
    elif a.stage == "grid":
        stage_grid(a.hct)
    elif a.stage == "summary":
        stage_summary(a.hct)
    else:
        track(a.hct, a.krs, a.seed, a.tag, t_end=a.t_end, n_fill=a.n_fill, inj_per_s=a.inj)
