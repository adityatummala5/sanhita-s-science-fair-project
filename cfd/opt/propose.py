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

Round 3 (python3 opt/propose.py --round 3 --q 8 [--fixed-dir DIR]): see propose_round3 below.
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
    ap = argparse.ArgumentParser(); ap.add_argument("--q", type=int, default=8); a, _ = ap.parse_known_args()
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


# ------------------------------------------------------------------ round 3: strut width
BARE_CRUSH_KPA = 92.7          # bare's crush resistance, standard crown test (4 December)
R3_KEYS, R3_LO, R3_HI = ["w", "r_top", "L"], np.array([90.0, 0.0, 0.0]), np.array([130.0, 50.0, 40.0])
IN_R3_SPACE = {"bare": dict(w=100.0, r_top=0.0, L=0.0), "F1_rounded": dict(w=100.0, r_top=25.0, L=0.0),
               "R2_big_round": dict(w=100.0, r_top=45.0, L=0.0)}   # earlier designs that are points of the round 3 space


def X3(p):
    return (np.array([p[k] for k in R3_KEYS]) - R3_LO) / (R3_HI - R3_LO)


def fixed_model_means(fixed_dir, names):
    """Mean, variance of the mean, and seed count of adhered platelets (fixed model, shared parcel
    weight) for each design with at least 2 seeds under fixed_dir/<design>/seed*/summary.json."""
    out = {}
    for n in names:
        v = [json.load(open(f))["platelets_adhered_to_stent"] for f in sorted(glob.glob(os.path.join(fixed_dir, n, "seed*", "summary.json")))]
        if len(v) >= 2:
            out[n] = (float(np.mean(v)), float(np.var(v, ddof=1) / len(v)), len(v))
    return out


def propose_round3(q, fixed_dir):
    """Round 3 batch for full evaluation.

    Hard constraints, applied exactly to the screened shapes (each was screened and crimped, so no
    model is needed for them): crimps to 1.1 mm with no strut passing more than 3 um through a
    neighbour's mirror plane; screen crush resistance at least bare's 92.7 kPa (the coarse crown
    test was within 4% of the standard one in round 1); metal at most +10% against bare (flow slice).
    Objectives (both minimized): slow-flow area (wall + strut, low-shear area below 0.4 Pa) at full
    fidelity, from a GP on the screen values mapped through round 1's screen-to-full straight-line
    fit on the seven earlier designs; and adhered platelets (fixed model, shared parcel weight), from
    a GP over (width, shoulder, taper) fitted to every design in this space with at least 2 fixed-
    model seeds in fixed_dir (bare, F1 and R2 at 100 um from the step 1 rerun, then round 3 shapes
    as their full runs finish), each with its mean's run-to-run variance as noise.
    Before any fixed-model platelet result exists (fewer than 2 such designs) there is nothing to fit,
    so the platelet objective is left out and the batch is the qLogNEHVI choice on slow-flow area
    alone, with the rest of the batch spread over width so the platelet runs that follow can see
    the width effect. The README says which case applied.
    """
    from botorch.acquisition.multi_objective.logei import qLogNoisyExpectedHypervolumeImprovement
    from botorch.acquisition.logei import qLogNoisyExpectedImprovement
    from botorch.acquisition.multi_objective.objective import IdentityMCMultiOutputObjective
    from botorch.acquisition.objective import GenericMCObjective
    from botorch.models import ModelListGP
    from botorch.optim import optimize_acqf_discrete
    R3 = os.path.join(HERE, "results", "round3")
    scr = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(os.path.join(R3, "screen", "*.json"))}
    crm = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(os.path.join(R3, "crimp", "*.json"))}
    # screen -> full slow-flow calibration from round 1 (flow results are unaffected by the platelet fix)
    s1 = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(os.path.join(HERE, "results", "round1", "screen", "*.json"))}
    full = pd.read_csv(os.path.join(paths.LAD, "new_designs_medium_lad", "summary.csv")).set_index("design")
    seeds = [d for d in SEEDS if d in s1 and d in full.index]
    lo_ = np.array([s1[d]["lowshear_wall_plus_strut_mm2"] for d in seeds]); hi_ = np.array([full.loc[d, "lowWSS_wall_plus_stent_mm2"] for d in seeds])
    A = np.polyfit(lo_, hi_, 1)
    names = sorted(n for n in scr if n in crm)
    rows = []
    for n in names:
        sc, cr = scr[n], crm[n]
        p = dict(sc["params"]); p.setdefault("w", 100.0)
        ok_crimp = bool(cr["reaches_target_without_interference"])
        ok_crush = sc["crush_kPa"] >= BARE_CRUSH_KPA
        ok_metal = sc["metal_change_pct"] <= 10.0
        rows.append({"name": n, "params": p, "screen_slow_flow_mm2": sc["lowshear_wall_plus_strut_mm2"],
                     "pred_slow_flow_full_mm2": float(np.polyval(A, sc["lowshear_wall_plus_strut_mm2"])),
                     "screen_crush_kPa": sc["crush_kPa"], "metal_change_pct": sc["metal_change_pct"],
                     "first_interference_mm": cr["first_interference_mm"], "crimp_ok": ok_crimp, "crush_ok": ok_crush,
                     "metal_ok": ok_metal, "feasible": ok_crimp and ok_crush and ok_metal})
    X = np.array([X3(r["params"]) for r in rows]); slow = np.array([r["pred_slow_flow_full_mm2"] for r in rows])
    m_slow = fit(X, slow)
    pts = fixed_model_means(fixed_dir, list(IN_R3_SPACE) + names) if fixed_dir else {}
    par = {**IN_R3_SPACE, **{r["name"]: r["params"] for r in rows}}
    pool = [r for r in rows if r["feasible"] and r["name"].startswith("O3_")]
    if not pool:
        raise SystemExit("no feasible round 3 shape")
    choices = torch.tensor(np.array([X3(r["params"]) for r in pool]))
    Xb = torch.tensor(X)
    if len(pts) >= 2:
        mode = f"two objectives; platelet GP on {len(pts)} designs with fixed-model seeds: {sorted(pts)}"
        Xp = np.array([X3(par[n]) for n in pts]); yp = np.array([pts[n][0] for n in pts]); vp = np.array([max(pts[n][1], 1.0) for n in pts])
        m_plt = fit(Xp, yp, vp)
        class Neg(IdentityMCMultiOutputObjective):
            def forward(self, samples, X=None):
                return -samples[..., :2]
        bare_plt = pts.get("bare", (float(yp.max()), 0, 0))[0]
        ref = torch.tensor([-float(np.polyval(A, scr["bare"]["lowshear_wall_plus_strut_mm2"])) if "bare" in scr else -float(slow.max()), -bare_plt])
        acq = qLogNoisyExpectedHypervolumeImprovement(model=ModelListGP(m_slow, m_plt), ref_point=ref, X_baseline=Xb, objective=Neg(), prune_baseline=True)
        cand, _ = optimize_acqf_discrete(acq, q=min(q, len(pool)), choices=choices, unique=True)
        with torch.no_grad():
            pp = m_plt.posterior(choices).mean.squeeze(-1).numpy(); ps = m_plt.posterior(choices).variance.sqrt().squeeze(-1).numpy()
        for i, r in enumerate(pool):
            r["pred_platelets"], r["pred_platelets_sd"] = float(pp[i]), float(ps[i])
    else:
        mode = "slow-flow area only (no fixed-model platelet results yet); batch spread over width"
        k = min(max(q // 2, 1), len(pool))
        acq = qLogNoisyExpectedImprovement(model=m_slow, X_baseline=Xb, objective=GenericMCObjective(lambda Z, X=None: -Z[..., 0]))
        cand, _ = optimize_acqf_discrete(acq, q=k, choices=choices, unique=True)
    picked = [pool[int(np.argmin(np.abs(choices - c).sum(1)))]["name"] for c in cand]
    if len(pts) < 2:                             # fill the batch: best predicted slow flow in each width band not yet covered
        bands = np.linspace(90, 130, q - len(picked) + 1)
        for lo_b, hi_b in zip(bands[:-1], bands[1:]):
            left = [r for r in pool if r["name"] not in picked and lo_b <= r["params"]["w"] <= hi_b]
            if left:
                picked.append(min(left, key=lambda r: r["pred_slow_flow_full_mm2"])["name"])
        for r in sorted(pool, key=lambda r: r["pred_slow_flow_full_mm2"]):
            if len(picked) >= min(q, len(pool)):
                break
            if r["name"] not in picked:
                picked.append(r["name"])
    for r in rows:
        r["picked"] = r["name"] in picked
    out = {"mode": mode, "picked": picked, "slow_flow_fit": A.tolist(), "fixed_model_points": pts, "table": rows}
    json.dump(out, open(os.path.join(R3, "proposal.json"), "w"), indent=1)
    print(mode); print("picked:", picked)
    for r in sorted(rows, key=lambda r: r["pred_slow_flow_full_mm2"]):
        print(("* " if r["picked"] else "  ") + f"{r['name']:<13s} w {r['params']['w']:5.1f} r {r['params']['r_top']:4.1f} L {r['params']['L']:4.1f} "
              f"slow {r['pred_slow_flow_full_mm2']:.2f} crush {r['screen_crush_kPa']:6.1f} metal {r['metal_change_pct']:+5.1f} "
              f"crimp {'ok' if r['crimp_ok'] else 'X'} {'FEASIBLE' if r['feasible'] else ''}")


def propose_round3b(q, n_pool=4096, min_prob=0.8):
    """Round 3b: new shapes proposed from models of the round 3 screen, because only one screened
    shape (O3_24) met every constraint. GPs over (width, shoulder, taper) on the 27 screened shapes
    model full-fidelity slow-flow area (screen values through round 1's straight-line fit), screen
    crush resistance and metal change. A scrambled Sobol pool of n_pool shapes in the round 3 box
    is kept where the probability of crush >= 92.7 kPa and metal <= +10% is at least min_prob
    (posterior spread plus the leave-one-out error, added in quadrature), and qLogNEI on least slow-flow area, with both constraints in the acquisition, picks q
    of them. Every crimp in the round 3 screen passed (widths 90 to 128 um), so crimp is not modelled
    but is checked by running the crimp test on each new shape. Platelets cannot be modelled yet (no
    fixed-model results exist for any shape in this space), so slow-flow area is the only objective.
    Writes opt/results/round3/proposal_3b.json and the shapes to opt/round3b_candidates.json."""
    from botorch.acquisition.logei import qLogNoisyExpectedImprovement
    from botorch.acquisition.objective import GenericMCObjective
    from botorch.models import ModelListGP
    from botorch.optim import optimize_acqf_discrete
    from scipy.stats import norm, qmc
    from designs import entry_r3
    R3 = os.path.join(HERE, "results", "round3")
    scr = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(os.path.join(R3, "screen", "*.json"))}
    s1 = {os.path.basename(f)[:-5]: json.load(open(f)) for f in glob.glob(os.path.join(HERE, "results", "round1", "screen", "*.json"))}
    full = pd.read_csv(os.path.join(paths.LAD, "new_designs_medium_lad", "summary.csv")).set_index("design")
    seeds = [d for d in SEEDS if d in s1 and d in full.index]
    A = np.polyfit([s1[d]["lowshear_wall_plus_strut_mm2"] for d in seeds], [full.loc[d, "lowWSS_wall_plus_stent_mm2"] for d in seeds], 1)
    names = sorted(scr)
    X = np.array([X3(scr[n]["params"]) for n in names])
    slow = np.polyval(A, [scr[n]["lowshear_wall_plus_strut_mm2"] for n in names])
    crush = np.array([scr[n]["crush_kPa"] for n in names]); metal = np.array([scr[n]["metal_change_pct"] for n in names])
    ms, mc, mm = fit(X, slow), fit(X, crush), fit(X, metal)
    # leave-one-out check of the constraint models
    loo = {}
    for key, y in (("crush_kPa", crush), ("metal_pct", metal), ("slow_flow_mm2", slow)):
        err = []
        for i in range(len(names)):
            k = np.arange(len(names)) != i
            m_ = fit(X[k], y[k])
            with torch.no_grad():
                err.append(float(m_.posterior(torch.tensor(X[i:i + 1])).mean.item() - y[i]))
        loo[key] = {"rmse": float(np.sqrt(np.mean(np.square(err)))), "max_abs": float(np.max(np.abs(err)))}
    P = qmc.Sobol(d=3, scramble=True, seed=31).random(n_pool)
    Pt = torch.tensor(P)
    with torch.no_grad():
        pc, pm, pslow = mc.posterior(Pt), mm.posterior(Pt), ms.posterior(Pt)
        c_mu, c_sd = pc.mean.squeeze(-1).numpy(), pc.variance.sqrt().squeeze(-1).numpy()
        m_mu, m_sd = pm.mean.squeeze(-1).numpy(), pm.variance.sqrt().squeeze(-1).numpy()
        s_mu = pslow.mean.squeeze(-1).numpy()
    # the GP's own spread is narrower than its leave-one-out error, so add that error in quadrature
    c_sd = np.sqrt(c_sd ** 2 + loo["crush_kPa"]["rmse"] ** 2); m_sd = np.sqrt(m_sd ** 2 + loo["metal_pct"]["rmse"] ** 2)
    prob = norm.sf((BARE_CRUSH_KPA - c_mu) / c_sd) * norm.cdf((10.0 - m_mu) / m_sd)
    keep = prob >= min_prob
    if keep.sum() < q:
        raise SystemExit(f"only {keep.sum()} pool shapes reach probability {min_prob}")
    model = ModelListGP(ms, mc, mm)
    acq = qLogNoisyExpectedImprovement(model=model, X_baseline=torch.tensor(X),
                                       objective=GenericMCObjective(lambda Z, X=None: -Z[..., 0]),
                                       constraints=[lambda Z: BARE_CRUSH_KPA - Z[..., 1], lambda Z: Z[..., 2] - 10.0])
    cand, _ = optimize_acqf_discrete(acq, q=q, choices=Pt[keep], unique=True)
    picked = []
    for i, c in enumerate(cand.numpy()):
        j = int(np.argmin(np.abs(P - c).sum(1)))
        x = {k: round(float(v), 1) for k, v in zip(R3_KEYS, R3_LO + c * (R3_HI - R3_LO))}
        if x["L"] < 4: x["L"] = 0.0
        if x["r_top"] < 4: x["r_top"] = 0.0
        x["e"] = E_FIXED
        picked.append({"name": f"O3b_{i + 1:02d}", "params": x, "pred_slow_flow_full_mm2": float(s_mu[j]),
                       "pred_crush_kPa": float(c_mu[j]), "pred_crush_sd": float(c_sd[j]), "pred_metal_pct": float(m_mu[j]),
                       "pred_metal_sd": float(m_sd[j]), "prob_feasible": float(prob[j])})
    json.dump({"slow_flow_fit": A.tolist(), "leave_one_out": loo, "pool": int(n_pool), "pool_feasible": int(keep.sum()),
               "min_prob": min_prob, "picked": picked}, open(os.path.join(R3, "proposal_3b.json"), "w"), indent=1)
    json.dump([{"name": c["name"], "params": c["params"], "seed_design": False, "entry": entry_r3(c["name"], c["params"])} for c in picked],
              open(os.path.join(HERE, "round3b_candidates.json"), "w"), indent=1)
    print("leave-one-out:", json.dumps(loo)); print(f"pool feasible: {keep.sum()} of {n_pool}")
    for c in picked:
        print(c["name"], c["params"], f"slow {c['pred_slow_flow_full_mm2']:.2f} crush {c['pred_crush_kPa']:.1f}+-{c['pred_crush_sd']:.1f} "
              f"metal {c['pred_metal_pct']:+.1f}+-{c['pred_metal_sd']:.1f} p {c['prob_feasible']:.2f}")


if __name__ == "__main__":
    _ap = argparse.ArgumentParser(add_help=False); _ap.add_argument("--round", default="1"); _ap.add_argument("--q", type=int, default=8)
    _ap.add_argument("--fixed-dir", default=os.path.join(paths.LAD, "fixed_model_medium"))
    _a, _rest = _ap.parse_known_args()
    if _a.round == "3":
        propose_round3(_a.q, _a.fixed_dir)
    elif _a.round == "3b":
        propose_round3b(_a.q)
    else:
        main()
