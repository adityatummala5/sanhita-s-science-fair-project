"""Write opt/round2_candidates.json: inset-fillet versions of the two best round 1 shapes plus
19 Sobol points. Round 2 keeps every base fillet inside the strut's 100 um footprint, so the
struts crimp like bare's (round 1's fillets widened the footprint and collided at 2.3 to 2.5 mm).

Parameters (um): r_top shoulder radius 0 to 35, r_fi inset fillet radius 5 to 30, L side
taper length 0 to 40, with the taper's edge thickness e held at 25. An inset fillet of radius r
removes about r (10 + 0.21 r) um^2 from each half of the cross-section (a 45 um fillet leaves a
10 um rib), so the range stops at 30 um to leave a chance of meeting bare's crush resistance.
"""
import json, os
import numpy as np
from scipy.stats import qmc
from designs import BOUNDS_R2, E_FIXED, entry_r2, HERE

names = list(BOUNDS_R2)
lo = np.array([BOUNDS_R2[k][0] for k in names]); hi = np.array([BOUNDS_R2[k][1] for k in names])
pts = qmc.scale(qmc.Sobol(d=len(names), scramble=True, seed=11).random(32)[:19], lo, hi)
carried = [("O2_C15", dict(r_top=26.4, r_fi=30.0, L=36.7)),     # O1_15 with its 60 um fillet inset (capped at 30)
           ("O2_C17", dict(r_top=35.3, r_fi=30.0, L=27.9))]     # O1_17 likewise
cands = []
for n, x in carried:
    x = dict(x, e=E_FIXED)
    cands.append({"name": n, "params": x, "seed_design": False, "entry": entry_r2(n, x)})
for i, p in enumerate(pts, start=1):
    x = {k: float(v) for k, v in zip(names, p)}; x["e"] = E_FIXED
    if x["L"] < 4: x["L"] = 0.0
    if x["r_top"] < 4: x["r_top"] = 0.0
    x = {k: round(v, 1) for k, v in x.items()}
    cands.append({"name": f"O2_{i:02d}", "params": x, "seed_design": False, "entry": entry_r2(f"O2_{i:02d}", x)})
json.dump(cands, open(os.path.join(HERE, "round2_candidates.json"), "w"), indent=1)
print(len(cands), "candidates")
