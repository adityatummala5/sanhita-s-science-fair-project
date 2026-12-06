#!/usr/bin/env python3
"""Repeat the platelet simulation with different random seeds on an existing medium-mesh
pulsatile flow case (runs/medium-pulsatile/<design>), in parallel.

    python3 seeds.py --design H1_hybrid --seeds 2,3,4,5 --jobs 4

Each seed writes results/3_lad_waveform/seeds_medium_lad/<design>/seed<N>/ (summary.json etc.).
Seed 1 is the run in results/3_lad_waveform/platelet_comparison_medium_lad/<design>/.
"""
import argparse, json, os, sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "pipeline"))
import paths


def one(design, seed):
    import case as fc, animate, platelets as pl
    cfg = json.load(open(os.path.join(HERE, "config/experiment.json")))
    w = cfg["window"]
    dom = fc.Domain(x0=w["x0"], x1=w["x1"], theta0_deg=w["theta0_deg"], theta1_deg=w["theta1_deg"],
                    **cfg.get("domain", {}))
    period = cfg["inlet"]["period_s"]
    cdir = os.path.join(HERE, "runs", "medium-pulsatile", design)
    out = os.path.join(paths.LAD, "seeds_medium_lad", design, f"seed{seed}")
    if os.path.exists(os.path.join(out, "summary.json")):
        return design, seed, "exists"
    os.makedirs(out, exist_ok=True)
    times = animate.snapshot_times(cdir, period)
    pl.simulate(cdir, times, period, dom, os.path.join(HERE, "geometry_out", f"{design}.stl"), out,
                pl.PlateletParams(n_cycles=2.0, seed=seed), title=f"{design} seed {seed}",
                timeseries_name="platelet_timeseries.csv")
    return design, seed, "done"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True)
    ap.add_argument("--seeds", default="2,3,4,5")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    seeds = [int(s) for s in a.seeds.split(",")]
    with ProcessPoolExecutor(a.jobs) as ex:
        for r in ex.map(one, [a.design] * len(seeds), seeds):
            print(*r, flush=True)
