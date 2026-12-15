"""Platelet run with a reactive (collagen-coated) vessel wall, for the validation cases.

This is the step loop of pipeline/platelets.py `simulate()` (the fixed model of 7 December 2026:
edge distance, reflecting struts) with one change: when `reactive_wall` is on, a platelet that
sticks to the vessel wall is recorded as a wall deposit (site "wall", placed on the wall at
r = R - d_p/2), not as a strut deposit. In `simulate()` such a platelet takes a strut label and is
placed at its nearest strut sample, which puts its activation radius and aggregation in the wrong
place. Everything else is identical, including the order of random draws: with
reactive_wall=False this loop gives the same deposits as `simulate()` for the same seed, which
`check_equivalence()` tests.

It imports PlateletParams, FlowField and Surface from pipeline/platelets.py unchanged. It makes no
GIFs or frames.npz.
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
import time
from dataclasses import asdict

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "pipeline"))
import platelets as pl  # noqa: E402

RESTING, ACTIVATED = pl.RESTING, pl.ACTIVATED


class NoStent:
    """Stand-in for pl.Surface in a vessel without a stent (every point is 1 mm from any strut)."""
    q = np.zeros((1, 3))
    n = np.zeros((1, 3))
    kind = np.ones(1, int)
    wetted_area = 0.0

    def signed(self, x):
        return np.ones(len(x)), np.zeros(len(x), int)


def simulate(cdir, times, period, dom, stent_stl, out_dir, p: pl.PlateletParams, reactive_wall: bool = True,
             title: str = ""):
    os.makedirs(out_dir, exist_ok=True)
    rng = np.random.default_rng(p.seed)
    ff = pl.FlowField(cdir, times, period, dom, p)
    surf = pl.Surface(stent_stl, dom.radius, mode=p.surface_distance) if stent_stl else NoStent()
    R = dom.radius
    th0, th1 = math.radians(dom.theta0_deg), math.radians(dom.theta1_deg)
    alpha = 0.15 * (p.rbc_radius_um * 1e-3) ** 2 * p.hematocrit * (1 - p.hematocrit) ** 0.8
    D_B = p.D_brownian_m2_s * 1e6
    conc = p.concentration_per_uL
    delta = p.reaction_layer_um * 1e-3
    d_p = p.diameter_um * 1e-3
    r_act = p.activation_radius_um * 1e-3
    pr = {k: 1 - math.exp(-getattr(p, k) * 1e3 * p.dt_s / delta) for k in ("k_rs_m_s", "k_as_m_s", "k_aa_m_s")}
    x_seed = dom.x0 - p.seed_offset_mm
    x_end = dom.x1 + p.track_end_mm

    nc = 40000
    rs = np.sqrt(rng.uniform(p.seed_r_min_mm ** 2, R ** 2, nc))
    ts = rng.uniform(th0, th1, nc)
    cand = np.c_[np.full(nc, x_seed), rs * np.cos(ts), rs * np.sin(ts)]
    area = 0.5 * (th1 - th0) * (R ** 2 - p.seed_r_min_mm ** 2)
    seed_u = []
    for k in range(len(ff.phase)):
        u, _, ok = ff.sample(cand, ff.phase[k])
        seed_u.append(np.where(ok, np.clip(u[:, 0], 0, None), 0.0))
    seed_u = np.array(seed_u)
    q_seed = seed_u.mean(1) * area
    total_platelets = conc * q_seed.mean() * p.n_cycles * period
    weight = p.parcel_weight if p.parcel_weight > 0 else max(1.0, total_platelets / p.target_parcels)
    print(f"    platelets reaching the seed annulus: {conc * q_seed.mean():.3g}/s; parcel weight = {weight:.1f}",
          flush=True)

    pos = np.zeros((0, 3))
    state = np.zeros(0, int)
    pid = np.zeros(0, int)
    ads_pos, ads_rec = [], []
    next_id = 0
    t, t_end = 0.0, p.n_cycles * period
    next_frame = 0.0
    n_frames = 0
    carry = 0.0
    counts = dict(injected=0, removed=0, activated=0)
    ads_tree, ads_dirty = None, False
    t_start = time.time()
    while t < t_end:
        k0, k1, a = ff._weights(t)
        qs = (1 - a) * q_seed[k0] + a * q_seed[k1]
        carry += conc * qs * p.dt_s / weight
        n_new = int(carry)
        carry -= n_new
        if n_new:
            wts = (1 - a) * seed_u[k0] + a * seed_u[k1]
            pick = rng.choice(nc, n_new, p=wts / wts.sum())
            pos = np.vstack([pos, cand[pick]])
            state = np.r_[state, np.zeros(n_new, int)]
            pid = np.r_[pid, np.arange(next_id, next_id + n_new)]
            next_id += n_new
            counts["injected"] += n_new
        if len(pos):
            u, g, ok = ff.sample(pos, t)
            D = D_B + alpha * g
            new = pos + u * p.dt_s + np.sqrt(2 * D * p.dt_s)[:, None] * rng.standard_normal(pos.shape)
            rr = np.hypot(new[:, 1], new[:, 2])
            th = np.arctan2(new[:, 2], new[:, 1])
            rr = np.where(rr > R, 2 * R - rr, rr)
            th = np.where(th < th0, 2 * th0 - th, th)
            th = np.where(th > th1, 2 * th1 - th, th)
            new = np.c_[new[:, 0], rr * np.cos(th), rr * np.sin(th)]
            sd, si = surf.signed(new)
            inside = sd < 0
            held = inside.copy()
            if inside.any():
                idx = np.where(inside)[0]
                if p.wall_mode == "reflect":
                    refl = new[idx] - 2.0 * sd[idx, None] * surf.n[si[idx]]
                    sd2, si2 = surf.signed(refl)
                    out = sd2 >= 0
                    new[idx[out]], sd[idx[out]], si[idx[out]] = refl[out], sd2[out], si2[out]
                    held[idx[out]] = False
                hidx = np.where(held)[0]
                new[hidx] = pos[hidx]
                sd[hidx], si[hidx] = surf.signed(new[hidx])
            pos = new
            near = sd < delta
            prob = np.where(state == ACTIVATED, pr["k_as_m_s"], pr["k_rs_m_s"])
            stick = near & (rng.random(len(pos)) < prob)
            stick_wall = np.zeros(len(pos), bool)
            if reactive_wall:
                # same draw as simulate() (its wall test uses rr before the strut step); a platelet
                # that already stuck to a strut this step stays a strut deposit
                nearw = (R - rr) < delta
                stick_wall = nearw & (rng.random(len(pos)) < prob) & ~stick
            agg = np.zeros(len(pos), bool)
            if ads_pos:
                if ads_dirty or ads_tree is None:
                    ads_tree = cKDTree(np.array(ads_pos))
                    ads_dirty = False
                dist, j = ads_tree.query(pos, distance_upper_bound=r_act)
                close = np.isfinite(dist)
                newly = close & (state == RESTING)
                counts["activated"] += int(newly.sum())
                state[newly] = ACTIVATED
                contact = (dist < d_p + delta) & (state == ACTIVATED) & ~(stick | stick_wall)
                agg = contact & (rng.random(len(pos)) < pr["k_aa_m_s"])
            for idx in np.where(stick | stick_wall | agg)[0]:
                if stick[idx]:
                    qi = si[idx]
                    xp = surf.q[qi] + surf.n[qi] * (d_p / 2)
                    kind = "stent_luminal" if surf.kind[qi] == 1 else "stent_side"
                elif stick_wall[idx]:
                    r_i = math.hypot(pos[idx, 1], pos[idx, 2])
                    f = (R - d_p / 2) / max(r_i, 1e-9)
                    xp = np.array([pos[idx, 0], pos[idx, 1] * f, pos[idx, 2] * f])
                    kind = "wall"
                else:
                    _, jj = ads_tree.query(pos[idx])
                    base = np.array(ads_pos[jj])
                    v = pos[idx] - base
                    xp = base + v / (np.linalg.norm(v) + 1e-12) * d_p
                    kind = "aggregate"
                ads_pos.append(xp)
                ads_rec.append((int(pid[idx]), t, *xp, kind, int(state[idx] == ACTIVATED)))
                ads_dirty = True
            dep = stick | stick_wall | agg
            gone = dep | ~ok | (pos[:, 0] > x_end) | (np.hypot(pos[:, 1], pos[:, 2]) < p.track_r_min_mm)
            counts["removed"] += int((gone & ~dep).sum())
            pos, state, pid = pos[~gone], state[~gone], pid[~gone]
        t += p.dt_s
        if t >= next_frame:
            # simulate() draws a frame subsample here; draw the same numbers to keep the streams in step
            if len(pos):
                rng.choice(len(pos), min(len(pos), 6000), replace=False)
            next_frame += p.frame_interval_s
            n_frames += 1
            if n_frames % 10 == 0:
                print(f"      t = {t:.2f} s  free parcels {len(pos):6d}  deposits {len(ads_rec):6d}"
                      f"  ({time.time() - t_start:.0f} s)", flush=True)

    with open(os.path.join(out_dir, "adhered_platelets.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["parcel_id", "platelets_represented", "time_s", "x_mm", "y_mm", "z_mm", "site", "was_activated"])
        for rec in ads_rec:
            w.writerow([rec[0], f"{weight:.2f}", f"{rec[1]:.5f}", f"{rec[2]:.5f}", f"{rec[3]:.5f}",
                        f"{rec[4]:.5f}", rec[5], rec[6]])
    kinds = np.array([r[5] for r in ads_rec])
    xa = np.array([r[2] for r in ads_rec]) if ads_rec else np.zeros(0)
    in_win = (xa >= dom.x0) & (xa <= dom.x1)
    # wall area of the sector between x positions a and b (mm2)
    wall_area = lambda a, b: (th1 - th0) * R * (b - a)  # noqa: E731
    up0 = x_seed
    summary = {
        "title": title, "parameters": asdict(p), "reactive_wall": reactive_wall,
        "parcel_weight_platelets": weight, "simulated_time_s": t_end, "flow_case": cdir,
        "platelets_injected": counts["injected"] * weight,
        "platelets_adhered_to_stent": float(np.isin(kinds, ["stent_luminal", "stent_side"]).sum() * weight),
        "platelets_adhered_luminal_face": float((kinds == "stent_luminal").sum() * weight),
        "platelets_adhered_strut_sides": float((kinds == "stent_side").sum() * weight),
        "platelets_aggregated": float((kinds == "aggregate").sum() * weight),
        "platelets_on_wall": float((kinds == "wall").sum() * weight),
        "platelets_on_wall_stented": float(((kinds == "wall") & in_win).sum() * weight),
        "platelets_on_wall_upstream": float(((kinds == "wall") & (xa < dom.x0)).sum() * weight),
        "platelets_on_wall_downstream": float(((kinds == "wall") & (xa > dom.x1)).sum() * weight),
        "platelets_total_in_stented_segment": float((in_win & (kinds != "")).sum() * weight),
        "wall_area_stented_mm2": wall_area(dom.x0, dom.x1),
        "wall_area_upstream_mm2": wall_area(up0, dom.x0),
        "wall_area_downstream_mm2": wall_area(dom.x1, x_end),
        "stent_wetted_area_mm2": surf.wetted_area,
        "runtime_min": (time.time() - t_start) / 60,
        "parcels_free_at_end": int(len(pos)), "parcels_removed": counts["removed"],
    }
    json.dump(summary, open(os.path.join(out_dir, "summary.json"), "w"), indent=2)
    return summary


def check_equivalence(cdir, times, period, dom, stl, out_dir, p: pl.PlateletParams):
    """Short run of simulate() and of this loop (reactive_wall=False) with the same seed; their
    deposits must match one for one."""
    a = os.path.join(out_dir, "pipeline")
    b = os.path.join(out_dir, "validation_loop")
    pl.simulate(cdir, times, period, dom, stl, a, p, title="equivalence check")
    simulate(cdir, times, period, dom, stl, b, p, reactive_wall=False)
    ra = list(csv.reader(open(os.path.join(a, "adhered_platelets.csv"))))
    rb = list(csv.reader(open(os.path.join(b, "adhered_platelets.csv"))))
    same = ra == rb
    res = {"deposits_pipeline": len(ra) - 1, "deposits_validation_loop": len(rb) - 1, "identical": same}
    json.dump(res, open(os.path.join(out_dir, "equivalence.json"), "w"), indent=2)
    print("equivalence:", res, flush=True)
    return res
