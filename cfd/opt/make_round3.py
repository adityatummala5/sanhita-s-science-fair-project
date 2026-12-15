"""Write opt/round3_candidates.json: 24 Sobol-spread strut shapes around R2 with the strut width as
a new variable, one point testing the beam-theory guess (R2 10% wider), plus bare and R2 as references (they keep their own names and entries).

Round 2 showed that carving a fillet into the 100 um strut costs too much strength, and beam
theory says R2 about 10% wider would recover bare's crush resistance. Round 3 varies (um):
  w      strut width 90 to 130 (thickness stays 100)
  r_top  shoulder radius 0 to 50 (R2 is 45)
  L      side taper length 0 to 40, edge thickness e held at 25
No base fillet: fillets outside the footprint fail crimping (round 1) and inset ones cost strength
(round 2). Points with L or r_top under 4 um are set to 0, as in round 2.
"""
import json, os
import numpy as np
from scipy.stats import qmc
from designs import BOUNDS_R3, E_FIXED, entry_r3, SEEDS, HERE

names = list(BOUNDS_R3)
lo = np.array([BOUNDS_R3[k][0] for k in names]); hi = np.array([BOUNDS_R3[k][1] for k in names])
pts = qmc.scale(qmc.Sobol(d=len(names), scramble=True, seed=13).random(32)[:24], lo, hi)
cands = []
for ref in ("bare", "R2_big_round"):              # references: screened and crimped again in round 3
    cands.append({"name": ref, "params": dict(w=100.0, r_top=float(SEEDS[ref]["r_top"]), L=0.0, e=E_FIXED),
                  "seed_design": True, "reference": True})
for i, p in enumerate(pts, start=1):
    x = {k: float(v) for k, v in zip(names, p)}; x["e"] = E_FIXED
    if x["L"] < 4: x["L"] = 0.0
    if x["r_top"] < 4: x["r_top"] = 0.0
    x = {k: round(v, 1) for k, v in x.items()}
    cands.append({"name": f"O3_{i:02d}", "params": x, "seed_design": False, "entry": entry_r3(f"O3_{i:02d}", x)})
# beam theory's guess, tested directly: R2's 45 um shoulders on a strut 10% wider
x = dict(w=110.0, r_top=45.0, L=0.0, e=E_FIXED)
cands.append({"name": "O3_R2w110", "params": x, "seed_design": False, "entry": entry_r3("O3_R2w110", x)})
json.dump(cands, open(os.path.join(HERE, "round3_candidates.json"), "w"), indent=1)
print(len(cands), "candidates")
for c in cands:
    print(c["name"], c["params"])
