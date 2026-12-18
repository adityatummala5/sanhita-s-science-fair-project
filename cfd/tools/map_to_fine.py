#!/usr/bin/env python3
"""Start a fine-mesh pulsatile case at the second cycle from a mapped medium-mesh solution (step 1C).

    python3 tools/map_to_fine.py --fine runs/fine-pulsatile/bare --src /workspace/src_medium_bare --np 32
    python3 run.py --preset fine --mode pulsatile --only bare --np 32 --cycles 2 --snapshots 20 \
        --keep-snapshots --resume

A full two-cycle fine-mesh run (about 4 million cells) projected to about 24 h on 32 cores. Instead, the
medium-mesh solution at t = 1.8 s (end of cycle 2, periodic, so the same phase as t = 0.9 s) is mapped onto
the already meshed fine case (mapFields -consistent -mapMethod mapNearest) as its state at t = 0.9 s, and only cycle 2
(0.9 to 1.8 s) is solved on the fine mesh. The case's fieldAverage starts at 0.9 s, so TAWSS and the
other cycle averages come from fine-mesh flow only; the mapped start leaves a short transient near the
struts at the start of the cycle (the near-strut flow adapts to the finer mesh within milliseconds).

--src is a minimal copy of the medium case: constant/polyMesh, system/ and <src-time>/{U,p}. With
--src-time 0.9 the source is a medium case solved for one cycle only (config/c1map.json, 16 Dec 2026),
which is cheaper than two cycles and starts the fine case at the same phase. The fine mesh can come from
run.py --mesh-only. The fine case must
already hold its mesh (constant/polyMesh), 0/ and constant/boundaryData from run.py. Any processor*
folders and partial time folders of an earlier attempt are removed. After this, run.py --resume solves
0.9-1.8 s and writes metrics.json.
"""
import argparse, glob, os, re, shutil, sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "pipeline"))
import run  # noqa: E402

T_START = 0.9


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fine", required=True)
    ap.add_argument("--src", required=True)
    ap.add_argument("--np", type=int, default=32)
    ap.add_argument("--src-time", type=float, default=1.8,
                    help="time of the source solution: 1.8 (end of cycle 2) or 0.9 (end of cycle 1); both are the "
                         "phase of t = 0.9 s")
    a = ap.parse_args()
    T_SRC = a.src_time
    cdir = os.path.abspath(a.fine)
    run.setup_backend("docker")
    for d in glob.glob(os.path.join(cdir, "processor*")):
        shutil.rmtree(d)
    for d in os.listdir(cdir):
        if re.fullmatch(r"[0-9.eE+-]+", d) and d != "0":
            shutil.rmtree(os.path.join(cdir, d))
    shutil.rmtree(os.path.join(cdir, "postProcessing"), ignore_errors=True)
    src = os.path.join(cdir, "_src_medium")
    shutil.rmtree(src, ignore_errors=True)
    shutil.copytree(a.src, src)
    tdir = os.path.join(cdir, f"{T_START:g}")
    shutil.copytree(os.path.join(cdir, "0"), tdir)
    cd = os.path.join(cdir, "system/controlDict")
    if os.path.exists(cd + ".orig"):                    # an earlier attempt stopped before restoring it
        shutil.copy(cd + ".orig", cd)
    txt = open(cd).read()
    open(cd + ".orig", "w").write(txt)
    txt = re.sub(r"\nstartFrom\s+[^;]+;", "\nstartFrom       startTime;", txt)
    txt = re.sub(r"\nstartTime\s+[^;]+;", f"\nstartTime       {T_START:g};", txt)
    open(cd, "w").write(txt)
    # cellVolumeWeight (the default) segfaulted here with OpenFOAM v2406; nearest-cell mapping is enough for an
    # initial state that the fine-mesh solve then carries through a whole cycle
    run.sh(["mapFields", "_src_medium", "-sourceTime", f"{T_SRC:g}", "-consistent", "-mapMethod", "mapNearest"],
           cdir, "mapFields")
    open(cd, "w").write(open(cd + ".orig").read())     # back to startFrom latestTime
    shutil.rmtree(src)
    for f in ("phi",):
        p = os.path.join(tdir, f)
        if os.path.exists(p):
            os.remove(p)
    dp = os.path.join(cdir, "system/decomposeParDict")     # the mesh may have been built with another --np
    txt = re.sub(r"numberOfSubdomains\s+\d+;", f"numberOfSubdomains {a.np};", open(dp).read())
    txt = re.sub(r"\bn\s+\(\s*\d+\s+1\s+1\s*\)", f"n ({a.np} 1 1)", txt)     # hierarchicalCoeffs
    open(dp, "w").write(txt)                                # read first: open(..., "w") truncates
    run.sh(["decomposePar", "-force", "-time", f"{T_START:g}"], cdir, "decomposePar")
    for pd in glob.glob(os.path.join(cdir, "processor*")):
        shutil.copytree(os.path.join(cdir, "constant/boundaryData"), os.path.join(pd, "constant/boundaryData"),
                        dirs_exist_ok=True)
    print(f"mapped medium t = {T_SRC} s onto {cdir} at t = {T_START} s, decomposed for {a.np} processes")


if __name__ == "__main__":
    main()
