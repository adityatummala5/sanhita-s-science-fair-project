#!/usr/bin/env python3
"""Repeat the platelet simulation with different random seeds on an existing pulsatile flow case,
in parallel.

    python3 seeds.py --design H1_hybrid --seeds 2,3,4,5 --jobs 4
    python3 seeds.py --design bare --seeds 1-10 --jobs 10 --weight 6 --out-root results/3_lad_waveform/fixed_model_medium
    python3 seeds.py --design bare --seeds 1-3 --param k_rs_m_s=1.85e-6 --param k_as_m_s=2.3e-5 \
        --out-root results/3_lad_waveform/sensitivity/kinetics_x0.5

By default the flow case is runs/medium-pulsatile/<design> and each seed writes
results/3_lad_waveform/seeds_medium_lad/<design>/seed<N>/ (summary.json etc.).
--case points at another flow case (e.g. runs/fine-pulsatile/bare); --out-root sets the folder that
gets <design>/seed<N>/. --param KEY=VALUE overrides any PlateletParams field (repeatable).
--weight fixes the parcel weight (platelets per parcel); otherwise DENTIFLOW_PARCEL_WEIGHT or
target_parcels sets it.
"""
import argparse, dataclasses, json, os, sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "pipeline"))
import paths


def _seeds(text):
    out = []
    for part in text.split(","):
        if "-" in part:
            a, b = part.split("-")
            out += list(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out


def _params(overrides):
    import platelets as pl
    types = {f.name: f.type for f in dataclasses.fields(pl.PlateletParams)}
    kw = {}
    for item in overrides:
        k, v = item.split("=", 1)
        if k not in types:
            raise SystemExit(f"unknown PlateletParams field {k}")
        t = types[k] if isinstance(types[k], type) else {"float": float, "int": int, "str": str, "bool": bool}[types[k]]
        kw[k] = (v.lower() in ("1", "true", "yes")) if t is bool else t(v)
    return kw


def one(design, seed, case_dir, out_root, overrides, stl):
    import case as fc, animate, platelets as pl
    cfg = json.load(open(os.path.join(HERE, "config/experiment.json")))
    w = cfg["window"]
    dom = fc.Domain(x0=w["x0"], x1=w["x1"], theta0_deg=w["theta0_deg"], theta1_deg=w["theta1_deg"],
                    **cfg.get("domain", {}))
    period = cfg["inlet"]["period_s"]
    cdir = case_dir or os.path.join(HERE, "runs", "medium-pulsatile", design)
    out = os.path.join(out_root, design, f"seed{seed}")
    if os.path.exists(os.path.join(out, "summary.json")):
        return design, seed, "exists"
    os.makedirs(out, exist_ok=True)
    times = animate.snapshot_times(cdir, period)
    kw = dict(n_cycles=2.0, seed=seed)
    kw.update(_params(overrides))
    pl.simulate(cdir, times, period, dom, stl or os.path.join(HERE, "geometry_out", f"{design}.stl"), out,
                pl.PlateletParams(**kw), title=f"{design} seed {seed}",
                timeseries_name="platelet_timeseries.csv")
    return design, seed, "done"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True)
    ap.add_argument("--seeds", default="2,3,4,5", help="comma list and ranges, e.g. 1-5 or 2,3,4")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--case", default=None, help="flow case folder (default runs/medium-pulsatile/<design>)")
    ap.add_argument("--stl", default=None, help="strut STL (default geometry_out/<design>.stl)")
    ap.add_argument("--out-root", default=os.path.join(paths.LAD, "seeds_medium_lad"))
    ap.add_argument("--weight", type=float, default=None, help="platelets per parcel")
    ap.add_argument("--param", action="append", default=[], help="PlateletParams override KEY=VALUE")
    ap.add_argument("--no-media", action="store_true", help="skip platelets.gif and frames.npz")
    ap.add_argument("--threads", type=int, default=None, help="k-d tree threads per seed (speed only)")
    ap.add_argument("--prepare", type=int, default=0, metavar="NPROC",
                    help="only build the case's cached flow field, reading snapshots with NPROC processes")
    a = ap.parse_args()
    if a.prepare:
        os.environ["DENTIFLOW_FLOWFIELD_PROCS"] = str(a.prepare)
        import case as fc, animate, platelets as pl
        cfg = json.load(open(os.path.join(HERE, "config/experiment.json")))
        w = cfg["window"]
        dom = fc.Domain(x0=w["x0"], x1=w["x1"], theta0_deg=w["theta0_deg"], theta1_deg=w["theta1_deg"],
                        **cfg.get("domain", {}))
        period = cfg["inlet"]["period_s"]
        cdir = os.path.abspath(a.case) if a.case else os.path.join(HERE, "runs", "medium-pulsatile", a.design)
        pl.FlowField(cdir, animate.snapshot_times(cdir, period), period, dom, pl.PlateletParams())
        print("flow field cached for", cdir)
        sys.exit(0)
    if a.no_media:
        os.environ["DENTIFLOW_NO_MEDIA"] = "1"
    if a.threads:
        os.environ["DENTIFLOW_KDTREE_WORKERS"] = str(a.threads)
    if a.weight:
        a.param.append(f"parcel_weight={a.weight}")
    seeds = _seeds(a.seeds)
    case_dir = os.path.abspath(a.case) if a.case else None
    out_root = os.path.abspath(a.out_root)
    n = len(seeds)
    with ProcessPoolExecutor(a.jobs) as ex:
        for r in ex.map(one, [a.design] * n, seeds, [case_dir] * n, [out_root] * n, [a.param] * n, [a.stl] * n):
            print(*r, flush=True)
