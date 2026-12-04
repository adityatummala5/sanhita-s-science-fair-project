"""Write opt/round1_candidates.json: the seven seed designs plus 25 Sobol points around H2."""
import json, os
import numpy as np
from scipy.stats import qmc
from designs import SEEDS, BOUNDS, E_FIXED, entry, HERE

names = list(BOUNDS)
lo = np.array([BOUNDS[k][0] for k in names]); hi = np.array([BOUNDS[k][1] for k in names])
pts = qmc.scale(qmc.Sobol(d=len(names), scramble=True, seed=7).random(32)[:25], lo, hi)
cands = [{"name": n, "params": SEEDS[n], "seed_design": True} for n in SEEDS]
for i, p in enumerate(pts, start=1):
    x = {k: float(v) for k, v in zip(names, p)}; x["e"] = E_FIXED
    if x["L"] < 4: x["L"] = 0.0
    cands.append({"name": f"O1_{i:02d}", "params": {k: round(v, 1) for k, v in x.items()}, "seed_design": False,
                  "entry": entry(f"O1_{i:02d}", x)})
json.dump(cands, open(os.path.join(HERE, "round1_candidates.json"), "w"), indent=1)
print(len(cands), "candidates")
