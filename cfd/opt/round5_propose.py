"""Optimizer round 5 proposals (26 Dec 2026): constrained multi-objective Bayesian optimization.

Variables: crown width w, mid-arm width a, thickness t, shoulder radius r (round5_model.py).
Objectives: fewest adhered platelets (% vs bare) and most crush resistance (% vs bare).
Constraints, all vs bare on the fixed strength model: crush >= 0, crimp strain, expansion strain, balloon
pressure and metal <= +10%. Shapes: a <= w, r <= a / 2, a vertical side of at least 10 um above the artery
wall (r <= t - 20 um), so nothing is thinner than 25 um.
Platelet model: platelets are linear in the wetted section perimeter (1.4% leave-one-out error on the nine
designs run), plus a GP on what the line leaves over.

    python3 opt/round5_propose.py --q 16 --batch 1        # writes opt/round5_candidates.json (appends)
Batch 1 searched crowns up to 140 um. From batch 2 crowns stop at 125 um: the crown arc has a 75 um
centreline radius, so the slot inside it is 150 - w um wide, and a laser kerf is roughly 20 to 50 um.

    python3 opt/round5_propose.py --report                # models' errors, predicted trade-off curve
"""
import argparse, json, os, warnings
import numpy as np, torch
warnings.filterwarnings("ignore")
from scipy.stats import qmc
from botorch.acquisition.logei import qLogNoisyExpectedImprovement
from botorch.acquisition.objective import GenericMCObjective
from botorch.acquisition.multi_objective.logei import qLogNoisyExpectedHypervolumeImprovement
from botorch.acquisition.multi_objective.objective import GenericMCMultiOutputObjective
from botorch.models import ModelListGP
from botorch.optim import optimize_acqf_discrete
import round5_model as R

OUT = os.path.join(R.HERE, "round5_candidates.json")
CK = ["d_crush", "d_strain", "d_xstrain", "d_press", "d_metal"]
LIMIT = 10.0


def perimeter(x):
    """Wetted section perimeter (um), averaged along the strut: rounded top plus the two side walls above
    the artery wall (10 um up). Mean width: 16% of a ring at the crown width, the rest linear to mid-arm."""
    w, a, t, r = x[..., 0], x[..., 1], x[..., 2], x[..., 3]
    return .16 * w + .84 * (a + w) / 2 - 2 * r + np.pi * r + 2 * (t - 10 - r)


class Models:
    def __init__(self):
        self.S = R.strength_data(); self.P = R.platelet_data()
        self.names = list(self.S); self.Xs = R.U([self.S[n]["x"] for n in self.names])
        self.m = [R.gp(self.Xs, [self.S[n][k] for n in self.names]) for k in CK]
        P = self.P; b = P["bare"]["mean"]; self.pn = list(P)
        x = np.array([P[n]["x"] for n in P]); y = np.array([100 * (P[n]["mean"] / b - 1) for n in P]); s = np.array([100 * P[n]["sem"] / b for n in P])
        W = 1 / s; M = np.c_[np.ones(len(y)), perimeter(x)]
        self.c = np.linalg.lstsq(M * W[:, None], y * W, rcond=None)[0]
        res = y - M @ self.c
        self.res = R.gp(R.U(x), res, s ** 2 + .5 ** 2)
        self.model = ModelListGP(self.res, *self.m)

    def line(self, Xu):
        """Linear platelet term for unit-cube tensors."""
        lo, hi = torch.tensor(R.LO), torch.tensor(R.HI)
        return self.c[0] + self.c[1] * perimeter(lo + Xu * (hi - lo))

    def predict(self, x):
        Xu = R.U(x); out = {k: R.pred(m, Xu) for k, m in zip(CK, self.m)}
        mu, sd = R.pred(self.res, Xu); out["d_plt"] = (self.line(torch.tensor(np.atleast_2d(Xu))).numpy() + mu, sd)
        return out


def pool(n=2 ** 14, seed=5):
    """Sobol points on a 1 um grid that satisfy the shape rules."""
    x = np.round(R.LO + qmc.Sobol(4, seed=seed).random(n) * (R.HI - R.LO))
    w, a, t, r = x.T
    return np.unique(x[(a <= w) & (r <= a / 2) & (r <= t - 20)], axis=0)


def propose(q, batch, w_max, crush_min=None):
    M = Models(); x = pool(); p = M.predict(x)
    ok = (x[:, 0] <= w_max) & (p["d_crush"][0] > (-3 if crush_min is None else crush_min)) & np.all([p[k][0] < LIMIT + (3 if crush_min is None else 0) for k in CK[1:]], axis=0)
    x = x[ok]; choices = torch.tensor(R.U(x))
    obj = GenericMCMultiOutputObjective(lambda Z, X=None: torch.stack([-(Z[..., 0] + M.line(X)), Z[..., 1]], -1))
    cons = [lambda Z: -Z[..., 1]] + [lambda Z, i=i: Z[..., i] - LIMIT for i in (2, 3, 4, 5)]
    acq = qLogNoisyExpectedHypervolumeImprovement(model=M.model, ref_point=torch.tensor([15.0, 0.0]), X_baseline=torch.tensor(M.Xs),
                                                  objective=obj, constraints=cons, prune_baseline=True)
    if crush_min is not None:
        # batches for full flow runs: fewest platelets with a set crush margin over bare
        cons[0] = lambda Z: crush_min - Z[..., 1]
        acq = qLogNoisyExpectedImprovement(model=M.model, X_baseline=torch.tensor(M.Xs), constraints=cons, prune_baseline=True,
                                           objective=GenericMCObjective(lambda Z, X=None: -(Z[..., 0] + M.line(X))))
    # discrete greedy choice; keep picks at least 3 um apart in one variable
    cand, _ = optimize_acqf_discrete(acq, q=q, choices=choices, unique=True, max_batch_size=512)
    old = json.load(open(OUT)) if os.path.exists(OUT) else []
    X = np.round(R.LO + cand.numpy() * (R.HI - R.LO)); pr = M.predict(X)
    for i, (w, a, t, r) in enumerate(X):
        n = f"R5_{batch}{i + 1:02d}"
        e = {"name": n, "type": "faired", "params": {"style": "round", "radius_um": r, "width_um": w, "thickness_um": t},
             "description": f"round 5 batch {batch}: crown {w:g}, arm {a:g}, thickness {t:g}, shoulders {r:g} um"}
        if a < w:
            e["params"]["width_arm_um"] = a
        old.append({"name": n, "batch": batch, "params": dict(w=w, a=a, t=t, r=r), "entry": e,
                    "predicted": {k: [round(float(v[0][i]), 2), round(float(v[1][i]), 2)] for k, v in pr.items()}})
        print(n, dict(w=w, a=a, t=t, r=r), " ".join(f"{k[2:]} {v[0][i]:+.1f}±{v[1][i]:.1f}" for k, v in pr.items()))
    json.dump(old, open(OUT, "w"), indent=1)


def report():
    M = Models(); x = pool(); p = M.predict(x)
    good = np.all([p[k][0] <= LIMIT for k in CK[1:]], axis=0)
    print(f"platelet line: {M.c[0]:.1f} + {M.c[1]:.3f} * perimeter; pool {len(x)}, feasible {int((good & (p['d_crush'][0] >= 0)).sum())}")
    for lo in (0, 3, 5, 8):
        g = np.where(good & (p["d_crush"][0] >= lo))[0]
        for i in g[np.argsort(p["d_plt"][0][g])[:3]]:
            print(f"crush>={lo}: ", dict(zip("wart", x[i][[0, 1, 3, 2]])), " ".join(f"{k[2:]} {v[0][i]:+.1f}±{v[1][i]:.1f}" for k, v in p.items()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--q", type=int, default=16); ap.add_argument("--batch", type=int, default=1)
    ap.add_argument("--w-max", type=float, default=140, help="widest crown (um); 125 keeps the slot inside a crown at 25 um or more")
    ap.add_argument("--crush-min", type=float, default=None, help="single objective: fewest platelets with crush at least this %% over bare")
    ap.add_argument("--report", action="store_true"); a = ap.parse_args()
    torch.manual_seed(5)
    report() if a.report else propose(a.q, a.batch, a.w_max, a.crush_min)
