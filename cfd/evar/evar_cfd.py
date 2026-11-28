"""EVAR graft CFD: denticle-lined vs smooth luminal wall.

Two scales, because the real texture (40 um crowns) cannot be resolved on a whole-graft
mesh (26 mm x 130 mm lumen -> >1e11 cells at 5 um):

  macro  Whole smooth bifurcated graft (evar_graft/evar_graft_smooth.stl lumen), rigid wall,
         Carreau blood, pulsatile infrarenal-aortic flow with diastolic reversal (pimpleFoam).
         -> TAWSS / OSI / RRT on the graft and the wall-shear history tau(t) that drives
            the near-wall flow.
  micro  True-scale near-wall box over the luminal wall: 10 denticle rows long, half a
         denticle pitch wide (mirror planes), 0.4 mm tall. The top boundary carries a
         prescribed shear stress tau, so the outer flow pushes on the textured and the
         smooth wall with exactly the same force per unit planform area (Couette-type
         shear-driven flow; simpleFoam). Run for a sweep of tau covering the cycle.
         At this scale Re_k = gamma*k^2/nu < 0.5, so the local flow is quasi-steady
         (k^2/nu ~ 0.5 ms << 1 s cycle) and the sweep can be re-weighted by tau(t).

Usage (from cfd/):
    python3 evar/evar_cfd.py micro   [--np 1]
    python3 evar/evar_cfd.py macro   [--np 3]
    python3 evar/evar_cfd.py summary
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import re
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CFD = os.path.dirname(HERE)
REPO = os.path.dirname(CFD)
sys.path.insert(0, CFD)
sys.path.insert(0, os.path.join(CFD, "pipeline"))
sys.path.insert(0, os.path.join(REPO, "evar_graft"))

import case as fc                    # noqa: E402
import run as rp                     # noqa: E402  (OpenFOAM runner: sh, setup_backend)
import build_evar_graft as eg        # noqa: E402
import manifold3d as mf              # noqa: E402
import trimesh                       # noqa: E402

RUNS = os.path.join(CFD, "runs", "evar")
RES = os.path.join(CFD, "results", "evar")
PH = fc.Physics()                    # same Carreau blood as the coronary study
RHO = PH.rho

# --------------------------------------------------------------------------
# Inflow: approximate resting infrarenal aortic waveform (triphasic)
# --------------------------------------------------------------------------
PERIOD = 1.0          # s (60 bpm)
Q_MEAN = 1.3          # L/min  -- APPROXIMATE resting infrarenal values (see README);
Q_PEAK = 6.0          # L/min     replace with a digitised patient/literature waveform
_KNOTS = [(0.00, 0.3), (0.05, 1.0), (0.10, 4.5), (0.15, 6.0), (0.20, 4.0), (0.25, 1.0),
          (0.30, -1.2), (0.35, -1.5), (0.40, -0.6), (0.50, 0.6), (0.60, 0.8), (0.70, 0.6),
          (0.80, 0.4), (0.90, 0.3)]


def inflow(n=200):
    """Periodic waveform (t [s], Q [L/min]) through the knots, then linearly rescaled
    so mean = Q_MEAN and peak = Q_PEAK."""
    from scipy.interpolate import CubicSpline
    tk = np.array([k[0] for k in _KNOTS] + [PERIOD])
    qk = np.array([k[1] for k in _KNOTS] + [_KNOTS[0][1]])
    t = np.linspace(0, PERIOD, n + 1)
    q = CubicSpline(tk, qk, bc_type="periodic")(t)
    m = q[:-1].mean()
    a = (Q_PEAK - Q_MEAN) / (q.max() - m)
    return t, Q_MEAN + a * (q - m)


# --------------------------------------------------------------------------
# Micro: near-wall shear-driven box, textured vs smooth
# --------------------------------------------------------------------------
D = eg.Denticle()
MICRO = dict(rows=10, H=0.40, bg=0.008, lvl=1)          # mm; bg/2**lvl = 4 um at the wall (L2 = 2 um check)
TAUS = [0.05, 0.2, 0.5, 1.0, 2.0, 4.0]                  # Pa, forward sweep
TAUS_REV = [-1.0]                                       # reversed-flow check
X0 = 0.2                                                # box start inside the patch (row-aligned)


def micro_box():
    Lx = MICRO["rows"] * D.pitch_stream
    return (X0 + D.length * 0.0, X0 + Lx), (D.pitch_span, 1.5 * D.pitch_span), (-0.02, MICRO["H"])


def write_micro_surface(cdir):
    """Exact (explicit-union) textured wall, larger than the box so the box sides cut it."""
    (x0, x1), (y0, y1), _ = micro_box()
    patch = eg.build_patch(D, size=(x1 + 0.2, y1 + 0.1), base=0.3)
    tm = eg.to_trimesh(patch)
    os.makedirs(f"{cdir}/constant/triSurface", exist_ok=True)
    tm.export(f"{cdir}/constant/triSurface/texture.stl")


def _block(cdir, xr, yr, zr, nz_grade=None):
    bg = MICRO["bg"]
    nx = math.ceil((xr[1] - xr[0]) / bg)
    ny = max(2, math.ceil((yr[1] - yr[0]) / bg))
    nz = math.ceil((zr[1] - zr[0]) / bg)
    g = f"simpleGrading (1 1 {nz_grade})" if nz_grade else "simpleGrading (1 1 1)"
    fc._w(f"{cdir}/system/blockMeshDict", fc.HEADER.format(cls="dictionary", obj="blockMeshDict") + f"""
convertToMeters 1;
vertices
(
    ({xr[0]} {yr[0]} {zr[0]}) ({xr[1]} {yr[0]} {zr[0]}) ({xr[1]} {yr[1]} {zr[0]}) ({xr[0]} {yr[1]} {zr[0]})
    ({xr[0]} {yr[0]} {zr[1]}) ({xr[1]} {yr[0]} {zr[1]}) ({xr[1]} {yr[1]} {zr[1]}) ({xr[0]} {yr[1]} {zr[1]})
);
blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) {g} );
boundary
(
    inlet  {{ type patch; faces ((0 4 7 3)); }}
    outlet {{ type patch; faces ((1 2 6 5)); }}
    symA   {{ type symmetry; faces ((0 1 5 4)); }}
    symB   {{ type symmetry; faces ((3 7 6 2)); }}
    top    {{ type wall; faces ((4 5 6 7)); }}
    bottom {{ type wall; faces ((0 3 2 1)); }}
);
""")
    return nx * ny * nz


def write_micro_snappy(cdir, lvl):
    (x0, x1), (y0, y1), (z0, z1) = micro_box()
    fc._w(f"{cdir}/system/surfaceFeatureExtractDict", fc.HEADER.format(cls="dictionary", obj="surfaceFeatureExtractDict") + """
texture.stl { extractionMethod extractFromSurface; extractFromSurfaceCoeffs { includedAngle 150; } writeObj no; }
""")
    fc._w(f"{cdir}/system/snappyHexMeshDict", fc.HEADER.format(cls="dictionary", obj="snappyHexMeshDict") + f"""
castellatedMesh true; snap true; addLayers false;
geometry {{ texture.stl {{ type triSurfaceMesh; name texture; }} }}
castellatedMeshControls
{{
    maxLocalCells 5000000; maxGlobalCells 20000000; minRefinementCells 0;
    maxLoadUnbalance 0.1; nCellsBetweenLevels 3;
    features ( {{ file "texture.eMesh"; level {lvl}; }} );
    refinementSurfaces {{ texture {{ level ({lvl} {lvl}); patchInfo {{ type wall; }} }} }}
    resolveFeatureAngle 30;
    refinementRegions {{ texture {{ mode distance; levels ((0.006 {lvl}) (0.030 {max(lvl - 1, 0)})); }} }}
    locationInMesh ({0.5 * (x0 + x1) + 1.3e-4} {0.5 * (y0 + y1) + 1.1e-4} {0.8 * z1});
    allowFreeStandingZoneFaces true;
}}
snapControls
{{
    nSmoothPatch 3; tolerance 2.0; nSolveIter 100; nRelaxIter 5;
    nFeatureSnapIter 15; implicitFeatureSnap false; explicitFeatureSnap true; multiRegionFeatureSnap false;
}}
addLayersControls {{ relativeSizes true; layers {{ }} expansionRatio 1.2; finalLayerThickness 0.5;
    minThickness 0.1; nGrow 0; featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3;
    nSmoothThickness 10; maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedialAxisAngle 90;
    nBufferCellsNoExtrude 0; nLayerIter 50; }}
meshQualityControls
{{
    maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol 1e-30;
    minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05;
    minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; relaxed {{ maxNonOrtho 75; }}
}}
mergeTolerance 1e-6;
""")


def carreau_mu(g):
    return PH.mu_inf + (PH.mu0 - PH.mu_inf) * (1 + (PH.lam * g) ** 2) ** ((PH.n - 1) / 2)


def shear_rate(tau):
    """Shear rate (1/s) at which Carreau blood carries shear stress |tau| (Pa)."""
    from scipy.optimize import brentq
    t = abs(tau)
    return math.copysign(brentq(lambda g: carreau_mu(g) * g - t, 1e-9, 1e7), tau)


def lid_velocity(tau):
    """Top-wall speed (m/s) giving stress tau on a SMOOTH wall H below (exact Couette)."""
    return shear_rate(tau) * MICRO["H"] * 1e-3


def write_micro_case(cdir, tau, textured, n_iter=1500):
    """tau in Pa (sign = flow direction along +x). The lid moves at the smooth-wall Couette
    speed for tau; the stress actually carried (top-wall WSS = total wall force per planform
    area, by momentum balance) is measured and used for every comparison."""
    wall = "texture" if textured else "bottom"
    Ulid = lid_velocity(tau)
    fc._w(f"{cdir}/0/U", fc.HEADER.format(cls="volVectorField", obj="U") + f"""
dimensions [0 1 -1 0 0 0 0];
internalField uniform ({0.5 * Ulid:.8e} 0 0);
boundaryField
{{
    inlet  {{ type zeroGradient; }}
    outlet {{ type zeroGradient; }}
    "sym.*" {{ type symmetry; }}
    top    {{ type fixedValue; value uniform ({Ulid:.8e} 0 0); }}
    {wall} {{ type noSlip; }}
}}
""")
    fc._w(f"{cdir}/0/p", fc.HEADER.format(cls="volScalarField", obj="p") + """
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet  { type fixedValue; value uniform 0; }
    outlet { type fixedValue; value uniform 0; }
    "sym.*" { type symmetry; }
    top    { type zeroGradient; }
    "(texture|bottom)" { type zeroGradient; }
}
""")
    fc.write_physics(cdir, PH)
    fc.write_schemes(cdir, steady=True)
    # viscous-dominated (Stokes-like) flow: SIMPLEC with light relaxation converges fastest
    fc._w(f"{cdir}/system/fvSolution", fc.HEADER.format(cls="dictionary", obj="fvSolution") + """
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-9; relTol 0.01; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-10; relTol 0.05; }
}
SIMPLE { nNonOrthogonalCorrectors 2; consistent yes; residualControl { p 1e-6; U 1e-6; } }
relaxationFactors { fields { p 1.0; } equations { U 0.9; } }
""")
    fc._w(f"{cdir}/system/controlDict", fc.HEADER.format(cls="dictionary", obj="controlDict") + f"""
application simpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime {n_iter};
deltaT 1; writeControl timeStep; writeInterval {n_iter}; purgeWrite 1; writeFormat ascii;
writePrecision 10; timeFormat general; runTimeModifiable true;
functions
{{
    wallShearStress {{ type wallShearStress; libs ("libfieldFunctionObjects.so"); patches ({wall} top);
        executeControl writeTime; writeControl writeTime; }}
    nuField {{ type writeObjects; libs ("libutilityFunctionObjects.so"); objects (nu);
        writeControl writeTime; }}
    topTau {{ type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType patch; name top;
        operation areaAverage; fields (wallShearStress); writeFields false; writeControl writeTime; }}
}}
""")
    fc._w(f"{cdir}/system/decomposeParDict", fc.HEADER.format(cls="dictionary", obj="decomposeParDict")
          + "numberOfSubdomains 1; method simple; simpleCoeffs { n (1 1 1); }\n")


def _min_control(cdir):
    fc._w(f"{cdir}/system/controlDict", fc.HEADER.format(cls="dictionary", obj="controlDict")
          + "application simpleFoam; startTime 0; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;\n")
    fc.write_schemes(cdir, steady=True)


def mesh_micro(cdir, textured, lvl):
    (x0, x1), (y0, y1), (z0, z1) = micro_box()
    _min_control(cdir)
    if textured:
        write_micro_surface(cdir)
        _block(cdir, (x0, x1), (y0, y1), (z0, z1))
        write_micro_snappy(cdir, lvl)
        rp.sh(["blockMesh"], cdir, "blockMesh")
        rp.sh(["surfaceFeatureExtract"], cdir, "surfaceFeatureExtract")
        rp.sh(["snappyHexMesh", "-overwrite"], cdir, "snappyHexMesh")
    else:
        # flat wall at z = 0; same near-wall spacing as the textured mesh (graded)
        _block(cdir, (x0, x1), (y0, y1), (0.0, z1), nz_grade=8)
        rp.sh(["blockMesh"], cdir, "blockMesh")
    rp.sh(["transformPoints", "-scale", "(0.001 0.001 0.001)"], cdir, "transformPoints")
    out = rp.sh(["checkMesh", "-constant"], cdir, "checkMesh")
    return {"cells": int(re.search(r"cells:\s+(\d+)", out).group(1)), "mesh_ok": "Mesh OK" in out,
            "max_non_ortho": float(m.group(1)) if (m := re.search(r"Mesh non-orthogonality Max: ([\d.eE+-]+)", out)) else None}


def micro_name(tau, textured, lvl):
    s = f"{'tex' if textured else 'flat'}_tau{tau:+.2f}".replace(".", "p")
    return s + ("" if lvl == MICRO["lvl"] else f"_L{lvl}")


def _latest(cdir):
    ts = [d for d in os.listdir(cdir) if re.fullmatch(r"[0-9.]+", d) and d != "0"]
    return os.path.join(cdir, max(ts, key=float)) if ts else None


def _scaled_restart(src_dir, dst_case, k):
    """Copy converged U and p (ascii) into dst/0, scaled by k (Stokes-like: U, p ~ lid speed)."""
    num = re.compile(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?")
    for f in ("U", "p"):
        txt = open(os.path.join(src_dir, f)).read()
        i = txt.index("internalField")
        head, body = txt[:i], txt[i:]
        def sc(m):
            v = m.group(0)
            return v if re.fullmatch(r"\d+", v) and "." not in v and "e" not in v.lower() else f"{float(v) * k:.10e}"
        # integers (list sizes) are kept, floats scaled
        body = re.sub(r"(?<![\w.])-?\d+\.\d*(?:[eE][-+]?\d+)?|(?<![\w.])-?\d+[eE][-+]?\d+", sc, body)
        open(os.path.join(dst_case, "0", f), "w").write(head + body)


def run_micro(args):
    lvl = MICRO["lvl"]
    jobs = [(t, True, lvl) for t in TAUS] + [(t, True, lvl) for t in TAUS_REV] + [(1.0, False, lvl)]
    prev = {}
    for tau, tx, lv in jobs:
        name = micro_name(tau, tx, lv)
        cdir = os.path.join(RUNS, "micro", name)
        if args.skip_existing and os.path.exists(os.path.join(cdir, "done")):
            prev[(tx, math.copysign(1, tau))] = (cdir, tau)
            continue
        print(f"[micro] {name}  lid {lid_velocity(tau):+.4f} m/s")
        os.makedirs(cdir, exist_ok=True)
        src = next((p for (t2, _), p in prev.items() if t2 == tx), None)
        if src:
            shutil.copytree(os.path.join(src[0], "constant", "polyMesh"),
                            os.path.join(cdir, "constant", "polyMesh"), dirs_exist_ok=True)
            info = json.load(open(os.path.join(src[0], "mesh.json")))
        else:
            info = mesh_micro(cdir, tx, lv)
        json.dump(info, open(os.path.join(cdir, "mesh.json"), "w"), indent=1)
        write_micro_case(cdir, tau, tx)
        same = prev.get((tx, math.copysign(1, tau))) or src
        if same:
            _scaled_restart(_latest(same[0]), cdir, lid_velocity(tau) / lid_velocity(same[1]))
        rp.sh(["simpleFoam"], cdir, "simpleFoam")
        open(os.path.join(cdir, "done"), "w").close()
        prev[(tx, math.copysign(1, tau))] = (cdir, tau)


# --------------------------------------------------------------------------
# Macro: whole smooth graft, pulsatile
# --------------------------------------------------------------------------
G = eg.Graft()
MACRO = dict(l_in=40.0, l_out=40.0, bg=0.8, wall_lvl=2, cycles=2, max_co=2.0, snaps=50)


def lumen_mesh():
    """Closed lumen of the smooth graft plus straight inlet/outlet extensions (mm),
    returned with per-face patch labels."""
    ri, li = G.d_main / 2 - G.wall, G.d_limb / 2 - G.wall
    xc = G.d_main / 2 - G.d_limb / 2
    zt0, zt1 = -G.l_main, -(G.l_main + G.l_trans)
    s = G.segs
    L_in, L_out = MACRO["l_in"], MACRO["l_out"]
    lum = mf.Manifold.cylinder(G.l_main + L_in, ri, ri, s).translate([0, 0, zt0])
    lum += mf.Manifold.batch_hull([eg.disk(ri, zt0 + 1e-3, segs=s), eg.disk(li, zt1, -xc, s // 2),
                                   eg.disk(li, zt1, xc, s // 2)])
    frames = eg.limb_frames(G)
    Lt = G.l_limb + L_out
    for R, t in frames:
        lum += mf.Manifold.cylinder(Lt, li, li, s // 2).translate([0, 0, -Lt]).transform(eg.affine(R, t))
    tm = eg.to_trimesh(lum)
    c, n = tm.triangles_center, tm.face_normals
    lab = np.full(len(tm.faces), "wall", dtype=object)
    lab[(c[:, 2] > L_in - 1e-4) & (n[:, 2] > 0.999)] = "inlet"
    for name, (R, t) in zip(("outletL", "outletR"), frames):
        d = R @ np.array([0, 0, -1.0])
        sd = (c - np.asarray(t)) @ d
        lab[(sd > Lt - 1e-3) & (n @ d > 0.999)] = name
    return tm, lab, frames


def write_macro_case(cdir, np_):
    _min_control(cdir)
    tm, lab, frames = lumen_mesh()
    os.makedirs(f"{cdir}/constant/triSurface", exist_ok=True)
    with open(f"{cdir}/constant/triSurface/lumen.stl", "w") as fh:
        for name in ("wall", "inlet", "outletL", "outletR"):
            sel = lab == name
            assert sel.any(), name
            fh.write(f"solid {name}\n")
            for f, nv in zip(tm.faces[sel], tm.face_normals[sel]):
                v = tm.vertices[f]
                fh.write(f" facet normal {nv[0]:.6e} {nv[1]:.6e} {nv[2]:.6e}\n  outer loop\n"
                         + "".join(f"   vertex {p[0]:.6e} {p[1]:.6e} {p[2]:.6e}\n" for p in v)
                         + "  endloop\n endfacet\n")
            fh.write(f"endsolid {name}\n")
    lo, hi = tm.bounds
    bg = MACRO["bg"]
    lo, hi = lo - 2 * bg, hi + 2 * bg
    n = np.ceil((hi - lo) / bg).astype(int)
    fc._w(f"{cdir}/system/blockMeshDict", fc.HEADER.format(cls="dictionary", obj="blockMeshDict") + f"""
convertToMeters 1;
vertices
(
    ({lo[0]} {lo[1]} {lo[2]}) ({hi[0]} {lo[1]} {lo[2]}) ({hi[0]} {hi[1]} {lo[2]}) ({lo[0]} {hi[1]} {lo[2]})
    ({lo[0]} {lo[1]} {hi[2]}) ({hi[0]} {lo[1]} {hi[2]}) ({hi[0]} {hi[1]} {hi[2]}) ({lo[0]} {hi[1]} {hi[2]})
);
blocks ( hex (0 1 2 3 4 5 6 7) ({n[0]} {n[1]} {n[2]}) simpleGrading (1 1 1) );
boundary ( box {{ type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }} );
""")
    L = MACRO["wall_lvl"]
    fc._w(f"{cdir}/system/surfaceFeatureExtractDict", fc.HEADER.format(cls="dictionary", obj="surfaceFeatureExtractDict") + """
lumen.stl { extractionMethod extractFromSurface; extractFromSurfaceCoeffs { includedAngle 150; } writeObj no; }
""")
    fc._w(f"{cdir}/system/snappyHexMeshDict", fc.HEADER.format(cls="dictionary", obj="snappyHexMeshDict") + f"""
castellatedMesh true; snap true; addLayers false;
geometry {{ lumen.stl {{ type triSurfaceMesh; name lumen;
    regions {{ wall {{ name graftWall; }} inlet {{ name inlet; }} outletL {{ name outletL; }} outletR {{ name outletR; }} }} }} }}
castellatedMeshControls
{{
    maxLocalCells 6000000; maxGlobalCells 30000000; minRefinementCells 0; maxLoadUnbalance 0.1;
    nCellsBetweenLevels 2;
    features ( {{ file "lumen.eMesh"; level {L}; }} );
    refinementSurfaces {{ lumen {{ level ({L} {L}); regions {{
        wall {{ level ({L} {L}); patchInfo {{ type wall; }} }}
        inlet {{ level ({L} {L}); patchInfo {{ type patch; }} }}
        outletL {{ level ({L} {L}); patchInfo {{ type patch; }} }}
        outletR {{ level ({L} {L}); patchInfo {{ type patch; }} }} }} }} }}
    resolveFeatureAngle 30;
    refinementRegions {{ }}
    locationInMesh (0.0013 0.0011 -20.0007);
    allowFreeStandingZoneFaces true;
}}
snapControls {{ nSmoothPatch 3; tolerance 2.0; nSolveIter 100; nRelaxIter 5; nFeatureSnapIter 10;
    implicitFeatureSnap false; explicitFeatureSnap true; multiRegionFeatureSnap false; }}
addLayersControls {{ relativeSizes true; layers {{ }} expansionRatio 1.2; finalLayerThickness 0.5;
    minThickness 0.1; nGrow 0; featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3;
    nSmoothThickness 10; maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedialAxisAngle 90;
    nBufferCellsNoExtrude 0; nLayerIter 50; }}
meshQualityControls {{ maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80;
    minVol 1e-30; minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05;
    minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; relaxed {{ maxNonOrtho 75; }} }}
mergeTolerance 1e-6;
""")
    fc._w(f"{cdir}/system/decomposeParDict", fc.HEADER.format(cls="dictionary", obj="decomposeParDict") + f"""
numberOfSubdomains {np_};
method hierarchical;
hierarchicalCoeffs {{ n (1 1 {np_}); delta 0.001; order xyz; }}
""")


def write_macro_fields(cdir):
    t, q = inflow()
    tab = " ".join(f"({a:.5f} {b / 60e3:.6e})" for a, b in zip(t, q))       # L/min -> m3/s
    fc._w(f"{cdir}/0/U", fc.HEADER.format(cls="volVectorField", obj="U") + f"""
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{{
    inlet {{ type flowRateInletVelocity; volumetricFlowRate {{ type table; values ({tab}); outOfBounds repeat; }};
             extrapolateProfile no; value uniform (0 0 0); }}
    "outlet.*" {{ type pressureInletOutletVelocity; value uniform (0 0 0); }}
    graftWall {{ type noSlip; }}
}}
""")
    fc._w(f"{cdir}/0/p", fc.HEADER.format(cls="volScalarField", obj="p") + """
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    "outlet.*" { type totalPressure; p0 uniform 0; value uniform 0; }
    graftWall { type zeroGradient; }
}
""")
    fc.write_physics(cdir, PH)
    fc.write_schemes(cdir, steady=False)
    # Courant numbers above 1: PIMPLE outer iterations keep each step converged
    fv = os.path.join(cdir, "system/fvSolution")
    txt = open(fv).read().replace("nOuterCorrectors 1;", "nOuterCorrectors 2;")
    txt = txt.replace("nCorrectors 2;\n    nNonOrthogonalCorrectors 1;", "nCorrectors 2;\n    nNonOrthogonalCorrectors 0;")
    txt = txt.replace("p      { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.01; }\n    pFinal { $p; relTol 0; }",
                      "p      { solver GAMG; smoother GaussSeidel; tolerance 1e-6; relTol 0.05; }\n    pFinal { $p; tolerance 1e-6; relTol 0; }")
    txt = txt.replace("equations { U 0.7; }", "equations { U 0.9; \".*Final\" 1; }")
    open(fv, "w").write(txt)
    end = PERIOD * MACRO["cycles"]
    fc._w(f"{cdir}/system/controlDict", fc.HEADER.format(cls="dictionary", obj="controlDict") + f"""
application pimpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime {end};
deltaT 1e-4; adjustTimeStep yes; maxCo {MACRO['max_co']}; maxDeltaT {PERIOD / 200};
writeControl adjustableRunTime; writeInterval {PERIOD / MACRO['snaps']}; purgeWrite {MACRO['snaps']};
writeFormat binary; writePrecision 8; timeFormat general; timePrecision 8; runTimeModifiable true;
functions
{{
    wallShearStress {{ type wallShearStress; libs ("libfieldFunctionObjects.so"); patches (graftWall);
        executeControl timeStep; writeControl writeTime; }}
    magWSS {{ type mag; libs ("libfieldFunctionObjects.so"); field wallShearStress; result magWSS;
        executeControl timeStep; writeControl writeTime; }}
    cycleAverage {{ type fieldAverage; libs ("libfieldFunctionObjects.so"); timeStart {end - PERIOD};
        restartOnRestart false; restartOnOutput false; periodicRestart false;
        executeControl timeStep; writeControl writeTime;
        fields ( wallShearStress {{ mean on; prime2Mean off; base time; }}
                 magWSS {{ mean on; prime2Mean off; base time; }} ); }}
    flows {{ type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType patch; name inlet;
        operation sum; fields (phi); writeFields false; writeControl timeStep; writeInterval 5; }}
    flowL {{ $flows; name outletL; }}
    flowR {{ $flows; name outletR; }}
    pIn {{ type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType patch; name inlet;
        operation areaAverage; fields (p); writeFields false; writeControl timeStep; writeInterval 5; }}
}}
""")


def run_macro(args):
    cdir = os.path.join(RUNS, "macro")
    os.makedirs(cdir, exist_ok=True)
    write_macro_case(cdir, args.np)        # mesh dicts, physics, schemes, controlDict
    shutil.rmtree(os.path.join(cdir, "0"), ignore_errors=True)
    if not os.path.exists(os.path.join(cdir, "mesh.json")):
        rp.sh(["blockMesh"], cdir, "blockMesh")
        rp.sh(["surfaceFeatureExtract"], cdir, "surfaceFeatureExtract")
        if args.np > 1:
            rp.sh(["decomposePar", "-force"], cdir, "decomposePar.mesh")
            rp.sh(["snappyHexMesh", "-overwrite"], cdir, "snappyHexMesh", args.np)
            rp.sh(["reconstructParMesh", "-constant"], cdir, "reconstructParMesh")
            for d in glob.glob(os.path.join(cdir, "processor*")):
                shutil.rmtree(d)
        else:
            rp.sh(["snappyHexMesh", "-overwrite"], cdir, "snappyHexMesh")
        rp.sh(["transformPoints", "-scale", "(0.001 0.001 0.001)"], cdir, "transformPoints")
        out = rp.sh(["checkMesh", "-constant"], cdir, "checkMesh")
        info = {"cells": int(re.search(r"cells:\s+(\d+)", out).group(1)), "mesh_ok": "Mesh OK" in out,
                "max_non_ortho": float(m.group(1)) if (m := re.search(r"Mesh non-orthogonality Max: ([\d.eE+-]+)", out)) else None,
                "patches": {k: int(v) for k, v in re.findall(r"(\w+)\s*\{[^}]*?nFaces\s+(\d+);",
                            open(os.path.join(cdir, "constant/polyMesh/boundary")).read())}}
        json.dump(info, open(os.path.join(cdir, "mesh.json"), "w"), indent=1)
        print("    mesh:", info)
        if args.mesh_only:
            return
    write_macro_fields(cdir)
    if args.np > 1:
        rp.sh(["decomposePar", "-force"], cdir, "decomposePar")
        rp.sh(["pimpleFoam"], cdir, "pimpleFoam", args.np)
        rp.sh(["reconstructPar"], cdir, "reconstructPar")
        for d in glob.glob(os.path.join(cdir, "processor*")):
            shutil.rmtree(d)
    else:
        rp.sh(["pimpleFoam"], cdir, "pimpleFoam")
    open(os.path.join(cdir, "done"), "w").close()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["micro", "macro", "summary"])
    ap.add_argument("--np", type=int, default=1)
    ap.add_argument("--backend", default="auto")
    ap.add_argument("--skip-existing", action="store_true")
    ap.add_argument("--mesh-only", action="store_true")
    a = ap.parse_args()
    if a.stage == "summary":
        import evar_post
        evar_post.summarise()
        return
    rp.setup_backend(a.backend)
    {"micro": run_micro, "macro": run_macro}[a.stage](a)


if __name__ == "__main__":
    main()
