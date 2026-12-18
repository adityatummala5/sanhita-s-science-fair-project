#!/usr/bin/env python3
"""Round 4 candidates (18 Dec 2026): new strut ideas aimed at beating R2 on platelets while crimping
to 1.1 mm and keeping bare's crush resistance. Writes opt/round4_candidates.json.

Families (all rounded shoulders, no taper, no fillet; see opt/results/round4/README.md):
  VW   variable width: crowns wide (strength comes from the crown's plastic hinge), arms narrowed
       linearly to their middle, where the bending moment is zero. Thickness 100 um.
  TVW  thin + variable width: thickness 85 um (protrudes 75 um), wider crowns to make up strength.
  TW   thin, uniform width: thickness 80 um (protrudes 70 um), width to make up strength.
  DVW  dome + variable width: 50 um shoulders, so the 90 um mid-arm is a full half-round dome.
Each family is a small width sweep, so the screen (crown test + crimp test) finds the narrowest
shape that still holds bare's crush resistance.

    python3 opt/make_round4.py
"""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))


def entry(name, w_crown, rc, t=100.0, w_arm=0.0, note=""):
    p = {"style": "round", "radius_um": rc, "width_um": w_crown, "thickness_um": t}
    if w_arm:
        p["width_arm_um"] = w_arm
    desc = (f"round 4: {'crown ' if w_arm else ''}width {w_crown:g} um" + (f", mid-arm {w_arm:g} um" if w_arm else "")
            + f", shoulders {rc:g} um, thickness {t:g} um (protrudes {t - 10:g} um). {note}").strip()
    return {"name": name, "params": {"w": w_crown, "w_arm": w_arm, "r_top": rc, "t": t}, "seed_design": False,
            "entry": {"name": name, "type": "faired", "params": p, "description": desc}}


C = []
for wc, wa in ((112, 90), (116, 90), (120, 90), (120, 80)):
    C.append(entry(f"R4_VW{wc}_{wa}", wc, 45.0, w_arm=wa, note="Variable width (VW)."))
for wc in (120, 125, 130):
    C.append(entry(f"R4_TVW{wc}_90", wc, 38.0, t=85.0, w_arm=90, note="Thin + variable width (TVW)."))
for w in (116, 122, 128):
    C.append(entry(f"R4_TW{w}", w, 30.0, t=80.0, note="Thin, uniform width (TW)."))
for wc in (118, 122):
    C.append(entry(f"R4_DVW{wc}_90", wc, 50.0, w_arm=90, note="Dome + variable width (DVW)."))
# Added after the crown-tip constraint fix (18 Dec 2026, crown_fea.APEX_SNAP_UM): the fix changes
# every crush value, so the sweeps are widened to bracket bare's crush resistance again.
for wc in (104, 108):
    C.append(entry(f"R4_VW{wc}_90", wc, 45.0, w_arm=90, note="Variable width (VW)."))
for wc in (110, 115):
    C.append(entry(f"R4_TVW{wc}_90", wc, 38.0, t=85.0, w_arm=90, note="Thin + variable width (TVW)."))
for w in (118, 126):
    C.append(entry(f"R4_TW{w}", w, 30.0, t=80.0, note="Thin, uniform width (TW)."))
for w in (126, 130, 134):
    C.append(entry(f"R4_T70W{w}", w, 25.0, t=70.0, note="Thinner, uniform width (protrudes 60 um)."))
for w in (108, 112):
    C.append(entry(f"R4_T90W{w}", w, 40.0, t=90.0, note="Slightly thin, uniform width (protrudes 80 um)."))

if __name__ == "__main__":
    json.dump(C, open(os.path.join(HERE, "round4_candidates.json"), "w"), indent=1)
    print(len(C), "candidates:", ", ".join(c["name"] for c in C))
