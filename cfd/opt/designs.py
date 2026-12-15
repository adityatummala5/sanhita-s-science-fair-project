"""Strut cross-section parameters for the optimizer, and the design entries they map to.

Four numbers describe a cross-section (micrometres): r_top (shoulder radius), r_f (base fillet
radius), L (side taper length) and e (strut thickness at the edge of a taper). The seven designs
already run are points of this space. Round 1 searches around H2 with e held at 25 um, the
smallest feature taken as cuttable by laser and electropolishing.
"""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
CFD = os.path.dirname(HERE)
SEEDS = {"bare": dict(r_top=0, r_f=0, L=0, e=25), "F1_rounded": dict(r_top=25, r_f=0, L=0, e=25),
         "R2_big_round": dict(r_top=45, r_f=0, L=0, e=25), "F2_faired": dict(r_top=0, r_f=0, L=40, e=7),
         "T2_long_taper": dict(r_top=0, r_f=0, L=60, e=7), "H1_hybrid": dict(r_top=25, r_f=30, L=0, e=25),
         "H2_round_bigfillet": dict(r_top=45, r_f=50, L=0, e=25)}
BOUNDS = {"r_top": (20.0, 50.0), "r_f": (20.0, 60.0), "L": (0.0, 40.0)}   # round 1, around H2
E_FIXED = 25.0


def entry(name, x):
    """experiment.json design entry for parameters x (dict with r_top, r_f, L and optionally e)."""
    p = {"style": "combo", "radius_um": round(float(x["r_top"]), 2), "taper_um": round(float(x["L"]), 2),
         "edge_thickness_um": round(float(x.get("e", E_FIXED)), 2), "fillet_um": round(float(x["r_f"]), 2)}
    if p["taper_um"] < 1.0:
        p["taper_um"] = 0.0
    return {"name": name, "type": "faired", "params": p,
            "description": f"optimizer round 1: shoulder {p['radius_um']} um, fillet {p['fillet_um']} um, taper {p['taper_um']} um to {p['edge_thickness_um']} um"}


BOUNDS_R2 = {"r_top": (0.0, 35.0), "r_fi": (5.0, 30.0), "L": (0.0, 40.0)}   # round 2, inset fillet


def entry_r2(name, x):
    """Round 2 design entry: the base fillet (r_fi) is carved into the strut inside its 100 um
    footprint (FairingParams.inset_fillet_um) instead of added outside it."""
    p = {"style": "combo", "radius_um": round(float(x["r_top"]), 2), "taper_um": round(float(x["L"]), 2),
         "edge_thickness_um": round(float(x.get("e", E_FIXED)), 2), "fillet_um": 0.0,
         "inset_fillet_um": round(float(x["r_fi"]), 2)}
    if p["taper_um"] < 1.0:
        p["taper_um"] = 0.0
    if p["radius_um"] < 1.0:
        p["radius_um"] = 0.0
    return {"name": name, "type": "faired", "params": p,
            "description": f"optimizer round 2: shoulder {p['radius_um']} um, inset fillet {p['inset_fillet_um']} um, "
                           f"taper {p['taper_um']} um to {p['edge_thickness_um']} um"}


def add_to_config(entries):
    """Append design entries to config/experiment.json (replacing any with the same name)."""
    path = os.path.join(CFD, "config", "experiment.json")
    cfg = json.load(open(path))
    names = {e["name"] for e in entries}
    cfg["designs"] = [d for d in cfg["designs"] if d["name"] not in names] + list(entries)
    tmp = f"{path}.{os.getpid()}.tmp"            # write then rename, so a run starting at the same moment
    with open(tmp, "w") as f:                    # never reads a half-written file
        json.dump(cfg, f, indent=2)
    os.replace(tmp, path)


def fabrication(x):
    """Simple fabrication score in [0, 1] and the thinnest feature (um). Laser cutting plus
    electropolishing is taken to hold features of 25 um and up. A concave base fillet cannot be
    made by electropolishing, so any fillet costs 0.3; features under 25 um cost the rest."""
    rf = x.get("r_f", 0.0) or x.get("r_fi", 0.0)
    thin = min(x.get("e", E_FIXED) if x["L"] > 0 else 100.0, 10.0 if rf > 0 else 100.0)
    score = 1.0 - (0.3 if rf > 0 else 0.0) - (0.5 if (x["L"] > 0 and x.get("e", E_FIXED) < 25) else 0.0)
    return max(score, 0.0), thin


BOUNDS_R3 = {"w": (90.0, 130.0), "r_top": (0.0, 50.0), "L": (0.0, 40.0)}   # round 3, strut width, no fillets


def entry_r3(name, x):
    """Round 3 design entry: strut width w (um; FairingParams.width_um, thickness stays 100 um),
    shoulder radius r_top and side taper L to edge thickness e. No base fillet: round 1's fillets
    outside the footprint collided when crimped and round 2's inset fillets cost too much strength."""
    p = {"style": "combo", "radius_um": round(float(x["r_top"]), 2), "taper_um": round(float(x["L"]), 2),
         "edge_thickness_um": round(float(x.get("e", E_FIXED)), 2), "fillet_um": 0.0,
         "width_um": round(float(x["w"]), 2)}
    if p["taper_um"] < 1.0:
        p["taper_um"] = 0.0
    if p["radius_um"] < 1.0:
        p["radius_um"] = 0.0
    return {"name": name, "type": "faired", "params": p,
            "description": f"optimizer round 3: width {p['width_um']} um, shoulder {p['radius_um']} um, "
                           f"taper {p['taper_um']} um to {p['edge_thickness_um']} um"}
