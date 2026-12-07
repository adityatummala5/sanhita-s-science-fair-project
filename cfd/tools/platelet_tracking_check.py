"""Short platelet run on a finished flow case, to check the tracking at the strut surface.

Runs the platelet model for a fraction of a heartbeat with fewer parcels than a full run and
prints the adhesion count with the tracking counters from summary.json. Used to find and check
the T2 tracking fault (see docs/PROJECT_CONTEXT.md):

    python3 tools/platelet_tracking_check.py --case runs/coarse-steady/T2_long_taper \
        --stl geometry_out/T2_long_taper.stl --wall-mode stay --surface-distance plane --out /tmp/t2_old
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, "pipeline"))
import animate            # noqa: E402
import case as fc         # noqa: E402
import platelets as pl    # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", required=True, help="OpenFOAM case folder (steady or pulsatile)")
    ap.add_argument("--stl", required=True, help="strut STL used for the flow case")
    ap.add_argument("--out", required=True)
    ap.add_argument("--wall-mode", default="reflect", choices=["stay", "reflect"])
    ap.add_argument("--surface-distance", default="edge", choices=["edge", "plane"])
    ap.add_argument("--cycles", type=float, default=0.5)
    ap.add_argument("--parcels", type=int, default=150_000,
                    help="target_parcels for a full 2-cycle run; scaled down with --cycles so the parcel weight matches")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    cfg = json.load(open(os.path.join(HERE, "config/experiment.json")))
    w = cfg["window"]
    dom = fc.Domain(x0=w["x0"], x1=w["x1"], theta0_deg=w["theta0_deg"], theta1_deg=w["theta1_deg"],
                    **cfg.get("domain", {}))
    period = cfg["inlet"]["period_s"]
    times = animate.snapshot_times(a.case, period)
    p = pl.PlateletParams(n_cycles=a.cycles, target_parcels=int(a.parcels * a.cycles / 2.0),
                          wall_mode=a.wall_mode, surface_distance=a.surface_distance, seed=a.seed)
    s = pl.simulate(a.case, times, period, dom, a.stl, a.out, p, title=os.path.basename(a.case.rstrip("/")))
    keep = ("platelets_injected", "platelets_adhered_to_stent", "platelets_adhered_luminal_face",
            "platelets_adhered_strut_sides", "mean_deposit_density_per_mm2", "parcel_weight_platelets",
            "parcels_free_at_end", "parcels_removed", "tracking", "runtime_min")
    print(json.dumps({k: s[k] for k in keep}, indent=1))


if __name__ == "__main__":
    main()
