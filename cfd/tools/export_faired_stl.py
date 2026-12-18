#!/usr/bin/env python3
"""Export STL files of the faired-strut designs for CAD, rendering or printing.

Writes, for every design of type "faired" in config/experiment.json:
  ../cad/faired_struts/<design>_full_stent.stl   whole stent (16 rings, 360 deg); 75-110 MB, so it is
                                                        also zipped (<design>_full_stent.zip, the copy kept in git)
  ../cad/faired_struts/<design>_CFD_sector.stl   the 120 deg, two-ring sector that was simulated
Units are millimetres, in the same coordinate frame as "stent fr.stl" (x = stent axis).

Run from cfd/:  python3 export_faired_stl.py
"""
from __future__ import annotations

import json
import os
import sys
import zipfile

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # cfd/
sys.path.insert(0, os.path.join(HERE, "pipeline"))

import geometry as geo   # noqa: E402

OUT = os.path.join(HERE, "..", "cad", "faired_struts")


def main():
    cfg = json.load(open(os.path.join(HERE, "config/experiment.json")))
    stent = os.path.normpath(os.path.join(HERE, cfg["stent_stl"]))
    win = geo.Window(**cfg["window"])
    bare = geo.bare_sector(stent, win)
    os.makedirs(OUT, exist_ok=True)
    for d in (d for d in cfg["designs"] if d["type"] == "faired"):
        p = geo.FairingParams(**d.get("params", {}))
        sector = geo.faired_sector(stent, bare, p, win)
        sector.mesh.export(os.path.join(OUT, f"{d['name']}_CFD_sector.stl"))
        full = geo.faired_full_stent(stent, p)
        full_stl = os.path.join(OUT, f"{d['name']}_full_stent.stl")
        full.mesh.export(full_stl)
        with zipfile.ZipFile(full_stl[:-4] + ".zip", "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
            z.write(full_stl, os.path.basename(full_stl))
        # check: the full stent cut to the CFD window should match the simulated sector
        cut = geo.to_trimesh(geo.to_manifold(full.mesh) ^ win.solid())
        dv = 100.0 * (cut.volume / sector.mesh.volume - 1.0)
        print(f"{d['name']}: full stent {len(full.mesh.faces):,} triangles, volume {full.mesh.volume:.4f} mm3 "
              f"({full.info['volume_change_pct']:+.1f}% vs bare); sector {len(sector.mesh.faces):,} triangles; "
              f"full stent cut to the CFD window differs from the sector by {dv:+.2f}% in volume")


if __name__ == "__main__":
    main()
