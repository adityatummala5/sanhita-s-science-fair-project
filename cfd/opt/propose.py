#!/usr/bin/env python3
"""Pick the full-fidelity batch for optimizer round 1 with multi-objective Bayesian optimization.

Data:
  opt/results/round1/screen/*.json   low fidelity for the 7 seed designs and 25 new shapes
  results/3_lad_waveform/new_designs_medium_lad/summary.csv, results/4_structural/strength/summary.csv   full fidelity for the seeds

Models (Gaussian processes, BoTorch):
  slow-flow area   GP on the screen values, mapped to full fidelity with a straight-line fit on the seeds
  crush resistance GP on the screen values (the coarse crown test is within about 1.5% of the standard one)
  platelets        GP on the seeds' full-fidelity means, with their run-to-run noise (T2 left out: unreliable)
  metal            GP on the screen geometry
Objectives: lower slow-flow area, fewer platelets, higher crush resistance.
Constraints: crush resistance at least bare's, metal at most +10%.
The batch is chosen from the screened shapes with qLogNEHVI (discrete optimization), so every
proposed shape has already been meshed and solved once.

Run from cfd/:  python3 opt/propose.py --q 8
Writes opt/results/round1/proposal.json.
"""
import argparse, glob, json, os, sys
import numpy as np, pandas as pd, torch

HERE = os.path.dirname(os.path.abspath(__file__)); CFD = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(CFD, "pipeline"))
import paths
from designs import SEEDS, E_FIXED

torch.set_default_dtype(torch.float64)
KEYS = ["r_top", "r_f", "L", "e"]
LO = np.array([0.0, 0.0, 0.0, 5.0]); HI = np.array([60.0, 60.0, 60.0, 60.0])


def X_of(p):
    return (np.array([p[k] if k != "e" else (p.get("e", E_FIXED) if p["L"] > 0 else 60.0) for k in KEYS]) - LO) / (HI - LO)


def fit(X, y, noise=None):
    from botorch.models import SingleTaskGP
    from botorch.models.transforms import Normalize, Standardize
    from botorch.fit import fit_gpytorch_mll
    from gpytorch.mlls import ExactMarginalLogLikelihood
    X = torch.tensor(np.asarray(X, dtype=float)); Y = torch.tensor(np.asarray(y, dtype=float)).reshape(-1, 1)
    kw = {"train_Yvar": torch.tensor(np.asarray(noise, dtype=float)).reshape(-1, 1)} if noise is not None else {}
    m = SingleTaskGP(X, Y, outcome_transform=Standardize(1), **kw)
    fit_gpytorch_mll(ExactMarginalLogLikelihood(m.likelihood, m)); return m


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--q", type=int, default=8); a = ap.parse_args()
    scr = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(os.path.join(HERE, "results", "round1", "screen", "*.json"))}
    full = pd.read_csv(os.path.join(paths.LAD, "new_designs_medium_lad", "summary.csv")).set_index("design")
    strg = pd.read_csv(os.path.join(paths.STRUCTURAL, "strength", "summary.csv")).set_index("design")
    names = sorted(scr)
    X = np.array([X_of(scr[n]["params"]) for n in names])
    # slow-flow: screen -> full fidelity calibration on the seeds
    seeds = [s for s in SEEDS if s in scr]
    lo_ = np.array([scr[s]["lowshear_wall_plus_strut_mm2"] for s in seeds]); hi_ = np.array([full.loc[s, "lowWSS_wall_plus_stent_mm2"] for s in seeds])
    A = np.polyfit(lo_, hi_, 1); r = np.corrcoef(lo_, hi_)[0, 1]
    rank = pd.Series(lo_).rank().corr(pd.Series(hi_).rank())
    crush_lo = np.array([scr[s]["crush_kPa"] for s in seeds]); crush_hi = np.array([strg.loc[s, "radial_strength_kPa"] for s in seeds])
    calib = {"slow_flow_fit": A.tolist(), "slow_flow_pearson": r, "slow_flow_spearman": rank,
             "crush_max_abs_pct_error": float(np.max(np.abs(crush_lo / crush_hi - 1)) * 100),
             "seeds": {s: {"screen_slow_flow": scr[s]["lowshear_wall_plus_strut_mm2"], "full_slow_flow": float(full.loc[s, "lowWSS_wall_plus_stent_mm2"]),
                           "screen_crush": scr[s]["crush_kPa"], "full_crush": float(strg.loc[s, "radial_strength_kPa"])} for s in seeds}}
    slow = np.polyval(A, [scr[n]["lowshear_wall_plus_strut_mm2"] for n in names])
    crush = np.array([scr[n]["crush_kPa"] for n in names]); metal = np.array([scr[n]["metal_change_pct"] for n in names])
    m_slow, m_crush, m_metal = fit(X, slow), fit(X, crush), fit(X, metal)
    ps = [s for s in SEEDS if s != "T2_long_taper"]
    Xp = np.array([X_of(SEEDS[s]) for s in ps]); yp = np.array([full.loc[s, "adhered_mean"] for s in ps])
    vp = np.array([(full.loc[s, "adhered_sd"] ** 2) / 5 for s in ps])
    m_plt = fit(Xp, yp, vp)
    from botorch.models import ModelListGP
    from botorch.acquisition.multi_objective.logei import qLogNoisyExpectedHypervolumeImprovement
    from botorch.acquisition.multi_objective.objective import IdentityMCMultiOutputObjective
    from botorch.optim import optimize_acqf_discrete
    model = ModelListGP(m_slow, m_plt, m_crush, m_metal)
    # maximize: -slow, -platelets, crush ; constraints <= 0: 92.7 - crush, metal - 10
    obj = IdentityMCMultiOutputObjective(outcomes=[0, 1, 2])
    class Neg(IdentityMCMultiOutputObjective):
        def forward(self, samples, X=None):
            s = samples[..., :3]; return torch.stack([-s[..., 0], -s[..., 1], s[..., 2]], dim=-1)
    bare_crush = float(strg.loc["bare", "radial_strength_kPa"])
    cons = [lambda Z: bare_crush - Z[..., 2], lambda Z: Z[..., 3] - 10.0]
    ref = torch.tensor([-float(full.loc["bare", "lowWSS_wall_plus_stent_mm2"]), -float(full.loc["bare", "adhered_mean"]), bare_crush])
    Xb = torch.tensor(np.vstack([X, Xp]))
    acq = qLogNoisyExpectedHypervolumeImprovement(model=model, ref_point=ref, X_baseline=Xb, objective=Neg(), constraints=cons, prune_baseline=True)
    pool = [n for n in names if n.startswith("O1_")]
    choices = torch.tensor(np.array([X_of(scr[n]["params"]) for n in pool]))
    cand, _ = optimize_acqf_discrete(acq, q=a.q, choices=choices, unique=True)
    picked = [pool[int(np.argmin(np.abs(choices - c).sum(1)))] for c in cand]
    with torch.no_grad():
        pp = m_plt.posterior(choices).mean.squeeze(-1).numpy()
    table = [{"name": n, "params": scr[n]["params"], "pred_slow_flow_full_mm2": float(np.polyval(A, scr[n]["lowshear_wall_plus_strut_mm2"])),
              "screen_crush_kPa": scr[n]["crush_kPa"], "metal_change_pct": scr[n]["metal_change_pct"], "pred_platelets": float(pp[i]),
              "fabrication_score": scr[n]["fabrication_score"], "picked": n in picked} for i, n in enumerate(pool)]
    out = {"picked": picked, "calibration": calib, "pool": table}
    json.dump(out, open(os.path.join(HERE, "results", "round1", "proposal.json"), "w"), indent=1)
    print(json.dumps({"picked": picked, "calibration": {k: v for k, v in calib.items() if k != "seeds"}}, indent=1))
    for t in sorted(table, key=lambda t: t["pred_slow_flow_full_mm2"]):
        print(("* " if t["picked"] else "  ") + f"{t['name']} {t['params']} slow {t['pred_slow_flow_full_mm2']:.2f} crush {t['screen_crush_kPa']:.0f} metal {t['metal_change_pct']:+.1f} plt {t['pred_platelets']:.0f}")


if __name__ == "__main__":
    main()
