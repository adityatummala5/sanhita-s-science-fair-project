"""Optimizer round 5 (26 Dec 2026): data and models.

Search space (um): crown width w, mid-arm width a (a <= w), thickness t, shoulder radius r. No taper and
no fillet: rounds 1 to 3 ruled them out (fillets collide when crimped, tapers cost crush resistance).
Strength data: every fixed-constraint (APEX_SNAP_UM = 1) crown and crimp result of round 4 and round 5 that
is a point of this space. Platelet data: fixed-model medium-mesh seeds (parcel weight 8).
"""
import glob, json, os, sys
import numpy as np, torch
from botorch.fit import fit_gpytorch_mll
from botorch.models import SingleTaskGP
from botorch.models.transforms import Standardize
from gpytorch.mlls import ExactMarginalLogLikelihood
torch.set_default_dtype(torch.double)
HERE = os.path.dirname(os.path.abspath(__file__)); CFD = os.path.dirname(HERE)
KEYS = ["w", "a", "t", "r"]
LO, HI = np.array([95., 70., 60., 0.]), np.array([140., 140., 100., 50.])
FIXED = os.path.join(CFD, "results/3_lad_waveform/fixed_model_medium")
SPECIAL = {"bare": (100, 100, 100, 0), "F1_rounded": (100, 100, 100, 25), "R2_big_round": (100, 100, 100, 45),
           "O3b_02": (115.4, 115.4, 100, 48.6), "O3t_s38": (115.4, 115.4, 100, 38.6)}


def space():
    """name -> (w, a, t, r) for every design that lies in the round 5 space."""
    out = {k: tuple(map(float, v)) for k, v in SPECIAL.items()}
    for f in ("round4_candidates.json", "round5_candidates.json"):
        p = os.path.join(HERE, f)
        if os.path.exists(p):
            for c in json.load(open(p)):
                q = c["entry"]["params"]
                if q.get("groove_um") or q.get("scale_um"):
                    continue                              # denticle-shaped struts are not points of the space
                w = q["width_um"]
                out[c["name"]] = (w, q.get("width_arm_um") or w, q["thickness_um"], q["radius_um"])
    return out


def U(x):
    return (np.asarray(x, float) - LO) / (HI - LO)


def strength_data():
    sp, rows = space(), {}
    for rnd in ("round4", "round5"):
        for f in glob.glob(os.path.join(HERE, "results", rnd, "strength", "*.json")):
            n = os.path.basename(f)[:-5]; g = os.path.join(HERE, "results", rnd, "crimp", n + ".json")
            if n in sp and os.path.exists(g):
                s, c = json.load(open(f)), json.load(open(g))
                if abs(s["apex_snap_um"] - 1) > 1e-9:
                    continue
                rows[n] = dict(x=sp[n], crush=s["radial_strength_kPa"], strain=c["strain_crimp"]["p99_9"],
                               xstrain=c["strain_expand"]["p99_9"], press=c["pressure_to_nominal_kPa"], metal=s["volume_mm3"],
                               recoil=c["recoil_pct"], short=c["foreshortening_pct"], crimps=c["reaches_target_without_interference"])
    b = rows["bare"]
    for r in rows.values():
        for k in ("crush", "strain", "xstrain", "press", "metal"):
            r["d_" + k] = 100 * (r[k] / b[k] - 1)
        r["feasible"] = bool(r["crimps"] and r["d_crush"] >= 0 and r["d_strain"] <= 10 and r["d_xstrain"] <= 10 and r["d_press"] <= 10
                             and r["d_metal"] <= 10 and r["recoil"] <= max(1.1 * b["recoil"], b["recoil"] + .5)
                             and r["short"] <= max(1.1 * b["short"], b["short"] + .5))
    return rows


def platelet_data(names=None):
    sp, out = space(), {}
    for n in sp:
        v = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(FIXED, n, "seed*", "summary.json")))]
        if len(v) >= 2:
            y = [q["platelets_adhered_to_stent"] for q in v]
            out[n] = dict(x=sp[n], mean=np.mean(y), sem=np.std(y, ddof=1) / len(y) ** .5, n=len(y), wet=v[0]["stent_wetted_area_mm2"])
    return out


def gp(X, y, yvar=None):
    X, y = torch.tensor(np.atleast_2d(X)), torch.tensor(np.asarray(y, float))[:, None]
    kw = {} if yvar is None else {"train_Yvar": torch.tensor(np.asarray(yvar, float))[:, None]}
    m = SingleTaskGP(X, y, outcome_transform=Standardize(1), **kw)
    fit_gpytorch_mll(ExactMarginalLogLikelihood(m.likelihood, m))
    return m


def pred(m, X, chunk=1024):
    """Posterior mean and SD, in chunks: one call on n points builds an n x n covariance matrix."""
    X = np.atleast_2d(X); mu, sd = [], []
    with torch.no_grad():
        for i in range(0, len(X), chunk):
            p = m.posterior(torch.tensor(X[i:i + chunk]))
            mu.append(p.mean.squeeze(-1).numpy()); sd.append(p.variance.sqrt().squeeze(-1).numpy())
    return np.concatenate(mu), np.concatenate(sd)


def loo(X, y, yvar=None):
    X, y = np.asarray(X), np.asarray(y, float); e = []
    for i in range(len(y)):
        k = np.arange(len(y)) != i
        e.append(pred(gp(X[k], y[k], None if yvar is None else np.asarray(yvar)[k]), X[i])[0][0] - y[i])
    return np.array(e)


if __name__ == "__main__":
    S = strength_data(); print(len(S), "strength points; feasible:", [n for n in S if S[n]["feasible"]])
    X = U([S[n]["x"] for n in S])
    for k in ("d_crush", "d_strain", "d_xstrain", "d_press", "d_metal"):
        e = loo(X, [S[n][k] for n in S]); print(f"LOO {k}: rmse {np.sqrt((e**2).mean()):.2f} pts, max {abs(e).max():.1f} ({list(S)[abs(e).argmax()]})")
    P = platelet_data(); XP = U([P[n]["x"] for n in P]); y = np.array([P[n]["mean"] for n in P])
    e = loo(XP, y, [P[n]["sem"] ** 2 for n in P]); print("LOO platelets %:", dict(zip(P, np.round(100 * e / y, 1))))
