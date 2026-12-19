#!/usr/bin/env python3
"""Rebuild the structural and optimizer result tables that were first written by hand.

    python3 tools/build_tables.py crimp_expand      results/4_structural/crimp_expand/summary.csv
    python3 tools/build_tables.py round1            opt/results/round1/full_summary.csv
    python3 tools/build_tables.py round2            opt/results/round2/summary.csv (README table)
    python3 tools/build_tables.py round3            opt/results/round3/screen_summary.csv, full_summary.csv (README tables)
    python3 tools/build_tables.py tolerance         opt/results/round3/tolerance/summary.csv
    python3 tools/build_tables.py ring_mesh_check   results/4_structural/ring_mesh_check/summary.csv (README table)
    python3 tools/build_tables.py all

Paths are relative to cfd/, found from this file, so the script runs from any folder. Each table is
written as CSV, and the tables that live in a README are also printed as Markdown. Only numpy and
the standard library are used; the Welch t-test p-value comes from the regularised incomplete beta
function below (same result as scipy.stats.ttest_ind(equal_var=False)).

Inputs, per table:
  crimp_expand     results/4_structural/crimp_expand/<design>.json (strength/crimp_expand.py output)
  round1           opt/results/round1/full_runs/<shape>/ (flow/metrics.json, flow/geometry.json,
                   platelets_seed1/summary.json, seed<N>/summary.json, strength/result.json); H2 and bare
                   references from results/3_lad_waveform/medium-pulsatile_lad/, platelet_comparison_medium_lad/,
                   seeds_medium_lad/ and results/4_structural/strength/summary.csv
  round2           opt/results/round2/screen/ and crimp/; bare and R2 references from opt/results/round1/screen/
                   and results/4_structural/crimp_expand/
  round3           opt/results/round3/screen/, crimp/, full/<shape>_flow.json; platelet seeds 1 to 5 from
                   results/3_lad_waveform/fixed_model_medium/<shape>/; screen-to-full slow-flow fit from
                   opt/results/round1/screen/ and results/3_lad_waveform/new_designs_medium_lad/summary.csv
  tolerance        opt/results/round3/screen/ and crimp/; fatigue safety factors from the per-run JSON in
                   results/4_structural/fatigue_tolerance/ and, for bare and O3b_02, results/4_structural/fatigue/
  ring_mesh_check  results/4_structural/ring_contact/ (60 um, 1 layer) and ring_mesh_check/ (40 um, 2 layers)

Crimp pass rule (results/4_structural/crimp_expand/README.md): a measure fails when it is more than 10%
worse than bare's; recoil and foreshortening get half a percentage point of slack on top
(limit 1.1 x bare + 0.5). A design that collides fails unless bare also collides at a diameter no
more than 10% smaller.
"""
import csv, glob, json, math, os, sys
import numpy as np

CFD = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(CFD, "results")
LAD = os.path.join(RES, "3_lad_waveform")
STRUCT = os.path.join(RES, "4_structural")
OPT = os.path.join(CFD, "opt", "results")
MINUS = "−"     # the crimp and round 1 READMEs write negative percentages with a minus sign


# ---------------------------------------------------------------------------------------------- helpers
def J(*p):
    return json.load(open(os.path.join(*p)))


def write_csv(path, rows):
    """Write rows as CSV, keeping the line ending of the file already there (CRLF, csv's default, otherwise)."""
    fields = list(dict.fromkeys(k for r in rows for k in r))
    eol = "\r\n"
    if os.path.exists(path):
        with open(path, "rb") as fh:
            first = fh.readline()
        eol = "\r\n" if first.endswith(b"\r\n") else "\n"
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator=eol)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {os.path.relpath(path, CFD)} ({len(rows)} rows)")


def md(header, rows):
    line = lambda cells: "|" + "|".join(f" {c} " if str(c) else " " for c in cells) + "|"
    out = [line(header), "|" + "---|" * len(header)] + [line(r) for r in rows]
    print("\n".join(out) + "\n")


def r_(x, nd):
    """round() that passes None through."""
    return None if x is None else round(x, nd)


def pct(a, b):
    return 100.0 * (a / b - 1.0)


def spct(x, nd=0, minus="-"):
    """Signed percentage text: +5%, -2% (or with a minus sign), 0% when it rounds to zero."""
    s = f"{x:+.{nd}f}"
    if float(s) == 0:
        return f"{0:.{nd}f}%"
    return s.replace("-", minus) + "%"


def _betacf(a, b, x):
    """Continued fraction for the incomplete beta function (modified Lentz)."""
    tiny, qab, qap, qam = 1e-300, a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 500):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d; d = 1.0 / (d if abs(d) > tiny else tiny)
        c = 1.0 + aa / c; c = c if abs(c) > tiny else tiny
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d; d = 1.0 / (d if abs(d) > tiny else tiny)
        c = 1.0 + aa / c; c = c if abs(c) > tiny else tiny
        de = d * c
        h *= de
        if abs(de - 1.0) < 1e-15:
            break
    return h


def betai(a, b, x):
    """Regularised incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    lb = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1.0 - x)
    if x < (a + 1.0) / (a + b + 2.0):
        return math.exp(lb) * _betacf(a, b, x) / a
    return 1.0 - math.exp(lb) * _betacf(b, a, 1.0 - x) / b


def welch_p(a, b):
    """Two-sided p-value of Welch's t-test (unequal variances)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    t = (a.mean() - b.mean()) / math.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    return betai(df / 2.0, 0.5, df / (df + t * t))


def slow_flow(m):
    """Slow-flow area (mm2): wall plus strut surface with TAWSS below 0.4 Pa, from a metrics.json."""
    return m["wall_stented_area_mm2"] * m["wall_stented_lowWSS_area_pct"] / 100 + \
        m["stent_area_mm2"] * m["stent_lowWSS_area_pct"] / 100


def crimp_fails(c, b):
    """Measures of crimp result c more than 10% worse than bare's result b (see the module docstring)."""
    out = []
    if not c["reaches_target_without_interference"]:
        if b["reaches_target_without_interference"] or c["first_interference_mm"] > 1.1 * b["first_interference_mm"]:
            out.append("crimp target")
    if c.get("expansion_failed"):
        out.append("expansion diverged")
        return out
    for key, label in (("strain_crimp", "crimp strain"), ("strain_expand", "expand strain")):
        if c[key]["p99_9"] > 1.1 * b[key]["p99_9"]:
            out.append(label)
    if c["pressure_to_nominal_kPa"] > 1.1 * b["pressure_to_nominal_kPa"]:
        out.append("balloon pressure")
    for key, label in (("recoil_pct", "recoil"), ("foreshortening_pct", "foreshortening")):
        if c[key] > 1.1 * b[key] + 0.5:
            out.append(label)
    return out


def seed_summaries(folder, seeds=None):
    """summary.json of folder/seed<N>/, sorted by N; only the listed seeds if given."""
    fs = glob.glob(os.path.join(folder, "seed*", "summary.json"))
    fs = sorted(fs, key=lambda s: int(os.path.basename(os.path.dirname(s))[4:]))
    if seeds is not None:
        fs = [f for f in fs if int(os.path.basename(os.path.dirname(f))[4:]) in seeds]
    return [json.load(open(f)) for f in fs]


# ---------------------------------------------------------------------------------------------- 1. crimp and expand
CE_ORDER = ["bare", "F1_rounded", "R2_big_round", "F2_faired", "T2_long_taper", "H1_hybrid", "H2_round_bigfillet",
            "O1_17", "O1_15", "O1_01", "O1_05", "O1_25", "O1_03", "O1_14"]
SHORT = {"F1_rounded": "F1", "R2_big_round": "R2", "F2_faired": "F2", "T2_long_taper": "T2", "H1_hybrid": "H1",
         "H2_round_bigfillet": "H2"}


def crimp_expand():
    folder = os.path.join(STRUCT, "crimp_expand")
    found = sorted(os.path.basename(f)[:-5] for f in glob.glob(os.path.join(folder, "*.json")))
    designs = [d for d in CE_ORDER if d in found] + [d for d in found if d not in CE_ORDER]
    C = {d: J(folder, f"{d}.json") for d in designs}
    b = C["bare"]
    rows, table = [], []
    fixed = "apex_snap_um" in b      # bare run with the 18 Dec crown-tip fix
    for d in designs:
        c = C[d]
        old = fixed and "apex_snap_um" not in c   # not rerun with the fix: only its collision diameter is shown
        done = not c.get("expansion_failed", False) and not old
        g = lambda key, sub=None: None if not done else (c[key][sub] if sub else c[key])
        rows.append({"design": d, "crown_model": "fixed (1 um snap)" if "apex_snap_um" in c else "before 18 Dec fix",
                     "reaches_1p1mm_without_interference": c["reaches_target_without_interference"],
                     "first_interference_mm": r_(c["first_interference_mm"], 2),
                     "crimp_strain_p999": r_(g("strain_crimp", "p99_9"), 3),
                     "expand_strain_p999": r_(g("strain_expand", "p99_9"), 3),
                     "expand_volume_pct_past_fracture": r_(g("strain_expand", "volume_pct_past_fracture"), 3),
                     "pressure_to_nominal_kPa": r_(g("pressure_to_nominal_kPa"), 1),
                     "recoil_pct": r_(g("recoil_pct"), 2),
                     "foreshortening_pct": r_(g("foreshortening_pct"), 2),
                     "metal_coverage_pct": r_(g("metal_coverage_released_pct"), 1),
                     "crimp_force_N": r_(g("crimp_force_N"), 3),
                     "expansion_completed": done})
        reach = "yes" if c["reaches_target_without_interference"] else f"no, collides at {c['first_interference_mm']:.2f} mm"
        fails = ["crimp target (earlier model)"] if old else crimp_fails(c, b)
        if d == "bare":
            cells = [f"{b['strain_crimp']['p99_9']:.2f}", f"{b['strain_expand']['p99_9']:.2f}",
                     f"{b['pressure_to_nominal_kPa']:.0f} kPa"]
            verdict = "reference"
        elif done:
            cells = [spct(pct(c["strain_crimp"]["p99_9"], b["strain_crimp"]["p99_9"]), 0, MINUS),
                     spct(pct(c["strain_expand"]["p99_9"], b["strain_expand"]["p99_9"]), 0, MINUS),
                     spct(pct(c["pressure_to_nominal_kPa"], b["pressure_to_nominal_kPa"]), 0, MINUS)]
            verdict = "fail" if fails else "pass"
        elif old:
            cells = ["not rerun"] * 3
            verdict = "fail (collision; earlier model, rerun timed out)"
        else:
            cells = ["n/a"] * 3
            verdict = "fail (expansion run diverged)"
        tail = [f"{c['recoil_pct']:.1f}%", f"{c['foreshortening_pct']:.1f}%", f"{c['metal_coverage_released_pct']:.0f}%"] \
            if done else ["n/a"] * 3
        table.append([SHORT.get(d, d), reach] + cells + tail + [verdict])
        if fails and d != "bare":
            print(f"  {d}: fails {', '.join(fails)}")
    write_csv(os.path.join(folder, "summary.csv"), rows)
    md(["Design", "Reaches 1.1 mm crimp?", "Strain, crimp", "Strain, expand", "Pressure to 3.2 mm", "Recoil",
        "Foreshortening", "Wall coverage", "Verdict"], table)


# ---------------------------------------------------------------------------------------------- 2. optimizer round 1
def _lad_runs(d):
    """The five superseded-model platelet runs of an earlier design (seed 1 plus seeds 2 to 5)."""
    fs = [os.path.join(LAD, "platelet_comparison_medium_lad", d, "summary.json")]
    fs += [os.path.join(LAD, "seeds_medium_lad", d, f"seed{s}", "summary.json") for s in range(2, 6)]
    return [json.load(open(f)) for f in fs]


def _strength_csv():
    return {r["design"]: r for r in csv.DictReader(open(os.path.join(STRUCT, "strength", "summary.csv")))}


def round1():
    """References as the committed table used them: H2's and bare's published numbers in
    new_designs_medium_lad/summary.csv (rounded) and strength/summary.csv. H2's five platelet runs are
    read from their summary.json files for the t-test. Differences from full-precision references are
    printed (they move slow_vs_H2 and recirc_vs_H2 by at most 2 points)."""
    R1 = os.path.join(OPT, "round1")
    cands = {c["name"]: c for c in J(CFD, "opt", "round1_candidates.json")}
    h2 = "H2_round_bigfillet"
    pub = {r["design"]: {k: float(v) for k, v in r.items() if k not in ("design", "adhered_ci95")}
           for r in csv.DictReader(open(os.path.join(LAD, "new_designs_medium_lad", "summary.csv")))}
    h2_runs = _lad_runs(h2)
    h2_adh = np.array([r["platelets_adhered_to_stent"] for r in h2_runs])
    h2_flow = J(LAD, "medium-pulsatile_lad", h2, "metrics.json")
    st = _strength_csv()
    ref = {"slow": pub[h2]["lowWSS_wall_plus_stent_mm2"], "plt": pub[h2]["adhered_mean"], "dens": pub[h2]["density_mean"],
           "recirc": pub[h2]["recirc_mm3"], "crush": float(st[h2]["radial_strength_kPa"]),
           "plt_bare": pub["bare"]["adhered_mean"], "crush_bare": float(st["bare"]["radial_strength_kPa"])}
    raw = {"slow": slow_flow(h2_flow), "plt": h2_adh.mean(),
           "dens": np.mean([r["mean_deposit_density_per_mm2"] for r in h2_runs]), "recirc": h2_flow["recirc_volume_mm3"],
           "crush": ref["crush"], "plt_bare": np.mean([r["platelets_adhered_to_stent"] for r in _lad_runs("bare")]),
           "crush_bare": ref["crush_bare"]}
    print("references (published / full precision): " + ", ".join(f"{k} {ref[k]:g} / {raw[k]:.6g}" for k in ref))
    rows, alt = [], []
    for d in sorted(os.listdir(os.path.join(R1, "full_runs"))):
        base = os.path.join(R1, "full_runs", d)
        m, g = J(base, "flow", "metrics.json"), J(base, "flow", "geometry.json")
        s = J(base, "strength", "result.json")
        runs = [J(base, "platelets_seed1", "summary.json")] + seed_summaries(base)
        adh = np.array([r["platelets_adhered_to_stent"] for r in runs])
        dens = np.mean([r["mean_deposit_density_per_mm2"] for r in runs])
        p = cands[d]["params"]
        sf, crush, recirc = slow_flow(m), s["radial_strength_kPa"], m["recirc_volume_mm3"]
        vs = lambda R: {"slow_vs_H2": round(pct(sf, R["slow"])), "plt_vs_H2": round(pct(adh.mean(), R["plt"])),
                        "dens_vs_H2": round(pct(dens, R["dens"])), "crush_vs_H2": round(pct(crush, R["crush"])),
                        "recirc_vs_H2": round(pct(recirc, R["recirc"])), "plt_vs_bare": round(pct(adh.mean(), R["plt_bare"])),
                        "crush_vs_bare": round(pct(crush, R["crush_bare"]))}
        v, vr = vs(ref), vs(raw)
        alt += [f"{d} {k}: {v[k]} (full precision {vr[k]})" for k in v if v[k] != vr[k]]
        rows.append({"name": d, "r_top": p["r_top"], "r_f": p["r_f"], "L": p["L"], "e": p["e"],
                     "slow": round(sf, 2), "slow_vs_H2": v["slow_vs_H2"],
                     "plt": round(adh.mean()), "plt_sd": round(adh.std(ddof=1)), "plt_vs_H2": v["plt_vs_H2"],
                     "p": round(welch_p(adh, h2_adh), 2), "dens": round(dens), "dens_vs_H2": v["dens_vs_H2"],
                     "crush": round(crush), "crush_vs_H2": v["crush_vs_H2"],
                     "metal": round(g["volume_change_pct"], 1), "tawss": round(m["wall_stented_TAWSS_mean_Pa"], 3),
                     "recirc_vs_H2": v["recirc_vs_H2"], "recoil": round(s["recoil_pct"], 2),
                     "plt_vs_bare": v["plt_vs_bare"], "crush_vs_bare": v["crush_vs_bare"], "_slow": sf})
        # cross-check against the per-shape summary written by opt/evaluate.py full
        fj = os.path.join(R1, "full", f"{d}.json")
        if os.path.exists(fj):
            f = J(fj)
            for a, bb in ((sf, f["lowshear_wall_plus_strut_mm2"]), (adh.mean(), f["platelets_mean"]),
                          (crush, f["crush_kPa"]), (g["volume_change_pct"], f["metal_change_pct"])):
                if abs(a - bb) > 1e-6 * max(1.0, abs(bb)):
                    print(f"  WARNING {d}: full_runs gives {a}, full/{d}.json gives {bb}")
    rows.sort(key=lambda r: r.pop("_slow"))
    write_csv(os.path.join(R1, "full_summary.csv"), rows)
    if alt:
        print("with full-precision H2/bare references these entries would change:\n  " + "\n  ".join(alt))


# ---------------------------------------------------------------------------------------------- 3. optimizer round 2
def round2():
    R2d = os.path.join(OPT, "round2")
    names = sorted(os.path.basename(f)[:-5] for f in glob.glob(os.path.join(R2d, "screen", "*.json")))
    ce = os.path.join(STRUCT, "crimp_expand")
    refs = [(d, J(OPT, "round1", "screen", f"{d}.json"), J(ce, f"{d}.json")) for d in ("bare", "R2_big_round")]
    items = [(n, J(R2d, "screen", f"{n}.json"), J(R2d, "crimp", f"{n}.json")) for n in names]
    items.sort(key=lambda t: t[1]["lowshear_wall_plus_strut_mm2"])
    rows, table = [], []
    for n, s, c in items + refs:
        p = s["params"]
        ref = n in ("bare", "R2_big_round")
        rows.append({"design": n, "source": "round 1 screen, crimp_expand" if ref else "round 2",
                     "shoulder_um": p["r_top"], "inset_fillet_um": p.get("r_fi", 0), "taper_um": p["L"],
                     "slowflow_screen_mm2": round(s["lowshear_wall_plus_strut_mm2"], 3),
                     "wall_TAWSS_screen_Pa": round(s["wall_TAWSS_Pa"], 3),
                     "crush_screen_kPa": round(s["crush_kPa"], 1), "metal_pct": round(s["metal_change_pct"], 1),
                     "crimp_reaches_1p1": c["reaches_target_without_interference"],
                     "first_interference_mm": r_(c["first_interference_mm"], 2),
                     "crimp_strain_p999": round(c["strain_crimp"]["p99_9"], 3),
                     "expand_strain_p999": round(c["strain_expand"]["p99_9"], 3),
                     "pressure_to_nominal_kPa": round(c["pressure_to_nominal_kPa"], 1),
                     "recoil_pct": round(c["recoil_pct"], 2), "foreshortening_pct": round(c["foreshortening_pct"], 2)})
        label = {"bare": "bare (round 1)", "R2_big_round": "R2 (round 1)"}.get(n, n)
        table.append([label, f"{p['r_top']:g}, {p.get('r_fi', 0):g}, {p['L']:g}", f"{s['lowshear_wall_plus_strut_mm2']:.2f}",
                      f"{s['crush_kPa']:.1f}", spct(s["metal_change_pct"], 1),
                      "yes" if c["reaches_target_without_interference"] else f"no ({c['first_interference_mm']:.2f} mm)",
                      f"{c['strain_crimp']['p99_9']:.2f} / {c['strain_expand']['p99_9']:.2f}",
                      f"{c['pressure_to_nominal_kPa']:.0f}"])
    write_csv(os.path.join(R2d, "summary.csv"), rows)
    md(["Shape", "Shoulder, inset fillet, taper (µm)", "Slow-flow area, screen (mm²)", "Crush, screen (kPa)",
        "Metal vs bare", "Crimps to 1.1 mm", "Crimp / expand strain (99.9th pct)", "Pressure to 3.2 mm (kPa)"], table)
    o2 = rows[:len(items)]
    print(f"round 2: {len(o2)} shapes, {sum(r['crimp_reaches_1p1'] for r in o2)} crimp to 1.1 mm; metal "
          f"{min(r['metal_pct'] for r in o2)} to {max(r['metal_pct'] for r in o2)}%; crush "
          f"{min(r['crush_screen_kPa'] for r in o2)} to {max(r['crush_screen_kPa'] for r in o2)} kPa\n")


# ---------------------------------------------------------------------------------------------- 4. optimizer round 3
R3_CRUSH, R3_METAL = 92.7, 10.0          # bare's standard crown test; metal limit (%)
R3_SEEDS = range(1, 6)                   # the README's full table uses seeds 1 to 5


def slow_fit():
    """Round 1 straight-line fit of full-fidelity slow-flow area against the screen (as opt/propose.py)."""
    full = {r["design"]: float(r["lowWSS_wall_plus_stent_mm2"])
            for r in csv.DictReader(open(os.path.join(LAD, "new_designs_medium_lad", "summary.csv")))}
    seeds = ["bare", "F1_rounded", "R2_big_round", "F2_faired", "T2_long_taper", "H1_hybrid", "H2_round_bigfillet"]
    x = [J(OPT, "round1", "screen", f"{d}.json")["lowshear_wall_plus_strut_mm2"] for d in seeds]
    return np.polyfit(x, [full[d] for d in seeds], 1)


def _wst(p):
    return p.get("w", 100.0), p["r_top"], p["L"]


def round3():
    R3 = os.path.join(OPT, "round3")
    A = slow_fit()
    prop = os.path.join(R3, "proposal.json")
    if os.path.exists(prop) and not np.allclose(A, J(prop)["slow_flow_fit"], rtol=1e-9):
        print(f"  WARNING slow-flow fit {A} differs from proposal.json {J(prop)['slow_flow_fit']}")
    print(f"slow-flow fit: full = {A[0]:.3f} x screen + {A[1]:.3f} mm2")
    names = [c["name"] for c in J(CFD, "opt", "round3_candidates.json")]
    rows, table = [], []
    items = sorted(((n, J(R3, "screen", f"{n}.json"), J(R3, "crimp", f"{n}.json")) for n in names),
                   key=lambda t: t[1]["lowshear_wall_plus_strut_mm2"])
    for n, s, c in items:
        w, r, L = _wst(s["params"])
        sf = s["lowshear_wall_plus_strut_mm2"]
        ok_crush, ok_metal = s["crush_kPa"] >= R3_CRUSH, s["metal_change_pct"] <= R3_METAL
        ok_crimp = c["reaches_target_without_interference"]
        rows.append({"design": n, "width_um": w, "shoulder_um": r, "taper_um": L, "slowflow_screen_mm2": round(sf, 3),
                     "slowflow_pred_full_mm2": round(float(np.polyval(A, sf)), 3), "crush_screen_kPa": round(s["crush_kPa"], 1),
                     "metal_pct": round(s["metal_change_pct"], 2), "crimp_reaches_1p1": ok_crimp,
                     "crimp_strain_p999": round(c["strain_crimp"]["p99_9"], 3), "expand_strain_p999": round(c["strain_expand"]["p99_9"], 3),
                     "pressure_to_nominal_kPa": round(c["pressure_to_nominal_kPa"], 1),
                     "crush_ok": ok_crush, "metal_ok": ok_metal, "feasible": ok_crush and ok_metal and ok_crimp})
        table.append([n, f"{w:.1f}, {r:.1f}, {L:.1f}", f"{sf:.2f}", f"{np.polyval(A, sf):.2f}",
                      f"{s['crush_kPa']:.1f} {'' if ok_crush else '(fail)'}",
                      f"{s['metal_change_pct']:+.1f}% {'' if ok_metal else '(fail)'}", "yes" if ok_crimp else "no",
                      f"{c['strain_crimp']['p99_9']:.2f} / {c['strain_expand']['p99_9']:.2f}",
                      f"{c['pressure_to_nominal_kPa']:.0f}", "yes" if ok_crush and ok_metal and ok_crimp else "no"])
    write_csv(os.path.join(R3, "screen_summary.csv"), rows)
    print("Screen (README section \"Screen\"):\n")
    md(["Shape", "Width, shoulder, taper (µm)", "Slow-flow area, screen (mm²)", "Predicted full (mm²)", "Crush (kPa)",
        "Metal vs bare", "Crimps to 1.1 mm", "Crimp / expand strain (99.9th pct)", "Pressure to 3.2 mm (kPa)", "Passes all"], table)

    full_names = ["O3_24"] + [c["name"] for c in J(CFD, "opt", "round3b_candidates.json")]
    full_names = [n for n in full_names if os.path.exists(os.path.join(R3, "full", f"{n}_flow.json"))]
    fixed = os.path.join(LAD, "fixed_model_medium")
    rows, table, adh_by = [], [], {}
    items = []
    for n in full_names:
        f = J(R3, "full", f"{n}_flow.json")
        c = J(R3, "crimp", f"{n}.json")
        sm = seed_summaries(os.path.join(fixed, n), R3_SEEDS)
        items.append((n, f, c, sm))
    items.sort(key=lambda t: t[1]["lowshear_wall_plus_strut_mm2"])
    for n, f, c, sm in items:
        w, r, L = _wst(f["params"])
        adh = np.array([x["platelets_adhered_to_stent"] for x in sm])
        adh_by[n] = adh
        dens = np.mean([x["mean_deposit_density_per_mm2"] for x in sm])
        lum = np.mean([x["platelets_adhered_luminal_face"] for x in sm])
        side = np.mean([x["platelets_adhered_strut_sides"] for x in sm])
        rows.append({"design": n, "width_um": w, "shoulder_um": r, "taper_um": L,
                     "slowflow_mm2": round(f["lowshear_wall_plus_strut_mm2"], 3), "wall_TAWSS_Pa": round(f["wall_TAWSS_Pa"], 3),
                     "wall_lowWSS_pct": round(f["wall_lowWSS_pct"], 1), "recirc_mm3": round(f["recirc_mm3"], 5),
                     "pressure_drop_Pa": round(f["pressure_drop_Pa"], 2), "platelet_seeds": len(adh),
                     "adhered_mean": round(adh.mean(), 1), "adhered_sd": round(adh.std(ddof=1), 1),
                     "deposits_per_mm2_mean": round(dens, 1), "luminal_mean": round(lum, 1), "side_mean": round(side, 1),
                     "luminal_pct": round(100 * lum / (lum + side), 1),
                     "crush_kPa": round(f["crush_kPa"], 1), "crown_recoil_pct": round(f["recoil_pct"], 2),
                     "metal_pct": round(f["metal_change_pct"], 2), "crimp_reaches_1p1": c["reaches_target_without_interference"],
                     "crimp_strain_p999": round(c["strain_crimp"]["p99_9"], 3), "expand_strain_p999": round(c["strain_expand"]["p99_9"], 3),
                     "crimp_recoil_pct": round(c["recoil_pct"], 2)})
        table.append([n, f"{w:g}, {r:g}, {L:g}", f"{f['lowshear_wall_plus_strut_mm2']:.2f}", f"{f['wall_TAWSS_Pa']:.3f}",
                      f"{f['wall_lowWSS_pct']:.1f}%", f"{f['recirc_mm3']:.5f}", f"{adh.mean():,.0f} ± {adh.std(ddof=1):,.0f}",
                      f"{dens:,.0f}", f"{f['crush_kPa']:.1f}", f"{f['metal_change_pct']:+.1f}%",
                      "yes" if c["reaches_target_without_interference"] else "no",
                      f"{c['strain_crimp']['p99_9']:.2f} / {c['strain_expand']['p99_9']:.2f}", f"{c['recoil_pct']:.1f}%"])
    write_csv(os.path.join(R3, "full_summary.csv"), rows)
    print("Full evaluation (README section \"Full evaluation\", seeds 1 to 5):\n")
    md(["Shape", "Width, shoulder, taper (µm)", "Slow-flow area (mm²)", "Wall shear, mean (Pa)", "Exposed wall below 0.4 Pa",
        "Recirculation (mm³)", "Platelets adhered, 5 seeds (mean ± SD)", "Deposits per mm²", "Crush (kPa)", "Metal vs bare",
        "Crimps to 1.1 mm", "Strain after crimp / expand", "Recoil (crimp test)"], table)
    print("Pairwise Welch t-tests on adhered platelets (uncorrected):")
    ns = [r["design"] for r in rows]
    for i, a in enumerate(ns):
        for b in ns[i + 1:]:
            print(f"  {a} vs {b}: {spct(pct(adh_by[a].mean(), adh_by[b].mean()), 1)}, p = {welch_p(adh_by[a], adh_by[b]):.3f}")
    print(f"luminal share {min(r['luminal_pct'] for r in rows)} to {max(r['luminal_pct'] for r in rows)}%; "
          f"luminal {min(r['luminal_mean'] for r in rows):,.0f} to {max(r['luminal_mean'] for r in rows):,.0f}, "
          f"sides {min(r['side_mean'] for r in rows):,.0f} to {max(r['side_mean'] for r in rows):,.0f}; "
          f"pressure drop {min(r['pressure_drop_Pa'] for r in rows)} to {max(r['pressure_drop_Pa'] for r in rows)} Pa; "
          f"crown recoil {min(r['crown_recoil_pct'] for r in rows)} to {max(r['crown_recoil_pct'] for r in rows)}%\n")


# ---------------------------------------------------------------------------------------------- 5. O3b_02 tolerance
TOL = ["O3b_02", "O3t_s38", "O3t_s58", "O3t_w110", "O3t_w120", "O3t_s38w110", "O3t_s58w120", "bare"]


def _fatigue_sf(d):
    """Goodman safety factor (tensor method) at the worst 0.1%, artery case, standard mesh, from the per-run JSON."""
    for folder in ("fatigue_tolerance", "fatigue"):
        p = os.path.join(STRUCT, folder, f"{d}_vessel_h0.015_nz3.json")
        if os.path.exists(p):
            return J(p)["sf_goodman_tensor"]["p0_1"]
    return None


def tolerance():
    R3 = os.path.join(OPT, "round3")
    S = {d: J(R3, "screen", f"{d}.json") for d in TOL}
    C = {d: J(R3, "crimp", f"{d}.json") for d in TOL}
    sb, cb, fb = S["bare"], C["bare"], _fatigue_sf("bare")
    rows, table = [], []
    for d in TOL:
        s, c, sf = S[d], C[d], _fatigue_sf(d)
        w, r, _ = _wst(s["params"])
        fails = []
        if s["crush_kPa"] < sb["crush_kPa"]:
            fails.append("crush")
        if s["metal_change_pct"] > 10.0:
            fails.append("metal")
        fails += crimp_fails(c, cb)
        if sf is not None and sf < 0.9 * fb:
            fails.append("fatigue")
        num = lambda x: int(x) if x == int(x) else x       # 100 and 0 for bare, as committed
        rows.append({"design": d, "width_um": num(w), "shoulder_um": num(r),
                     "slowflow_screen_mm2": round(s["lowshear_wall_plus_strut_mm2"], 3), "crush_screen_kPa": round(s["crush_kPa"], 1),
                     "metal_pct": round(s["metal_change_pct"], 2), "crimp_reaches_1p1": c["reaches_target_without_interference"],
                     "crimp_strain_vs_bare_pct": round(pct(c["strain_crimp"]["p99_9"], cb["strain_crimp"]["p99_9"]), 1),
                     "expand_strain_vs_bare_pct": round(pct(c["strain_expand"]["p99_9"], cb["strain_expand"]["p99_9"]), 1),
                     "pressure_vs_bare_pct": round(pct(c["pressure_to_nominal_kPa"], cb["pressure_to_nominal_kPa"]), 1),
                     "recoil_pct": round(c["recoil_pct"], 2), "foreshortening_pct": round(c["foreshortening_pct"], 2),
                     "fatigue_SF_p0_1": r_(sf, 3), "fails": "; ".join(fails) or "none"})
    for row in [rows[-1]] + rows[:-1]:
        d = row["design"]
        if d == "bare":
            table.append(["bare", f"{row['slowflow_screen_mm2']:.2f}", f"{row['crush_screen_kPa']:.1f}", "0", "", "", "",
                          f"{row['fatigue_SF_p0_1']:.3f}", ""])
        else:
            table.append([d, f"{row['slowflow_screen_mm2']:.2f}", f"{row['crush_screen_kPa']:.1f}", f"{row['metal_pct']:+.1f}%",
                          f"{row['crimp_strain_vs_bare_pct']:+.1f}%", f"{row['expand_strain_vs_bare_pct']:+.1f}%",
                          f"{row['pressure_vs_bare_pct']:+.1f}%", f"{row['fatigue_SF_p0_1']:.3f}", row["fails"].replace("; ", ", ")])
    write_csv(os.path.join(R3, "tolerance", "summary.csv"), rows)
    md(["Design", "Slow-flow area, screen (mm²)", "Crush, screen (kPa)", "Metal vs bare", "Crimp strain vs bare",
        "Expand strain vs bare", "Balloon pressure vs bare", "Fatigue SF, 0.1%", "Fails"], table)
    pen = [C[d]["max_penetration_in_crimp_um"] for d in TOL if d != "bare"]
    print(f"deepest mirror-plane crossing {max(pen):.2f} to {min(pen):.2f} um (negative = none)\n")


def tolerance_snapfix():
    """O3b_02 tolerance rerun with the 1 um crown-tip snap (18 Dec 2026). Crown (screen fidelity), crimp and
    fatigue come from opt/results/round3/tolerance/snapfix/; slow-flow area and metal are geometric or flow
    quantities the fix does not touch, so they come from the 16 December screen JSONs. Fatigue for bare and
    O3b_02 is read from results/4_structural/fatigue/ when a run with apex_snap_um = 1 is there, else left blank."""
    R3 = os.path.join(OPT, "round3"); F = os.path.join(R3, "tolerance", "snapfix")
    S0 = {d: J(R3, "screen", f"{d}.json") for d in TOL}
    K = {d: J(F, "screen", f"{d}.json") for d in TOL}
    C = {d: J(F, "crimp", f"{d}.json") for d in TOL}

    def sf_of(d):
        for p in (os.path.join(F, "fatigue", f"{d}_vessel_h0.015_nz3.json"),
                  os.path.join(STRUCT, "fatigue", f"{d}_vessel_h0.015_nz3.json")):
            if os.path.exists(p):
                j = J(p)
                if j.get("apex_snap_um", 0.01) >= 1.0 or "snapfix" in p:
                    return j["sf_goodman_tensor"]["p0_1"]
        return None
    cb, kb, fb = C["bare"], K["bare"], sf_of("bare")
    rows, table = [], []
    for d in TOL:
        s0, k, c, sf = S0[d], K[d], C[d], sf_of(d)
        w, r, _ = _wst(s0["params"])
        fails = []
        if k["radial_strength_kPa"] < kb["radial_strength_kPa"]:
            fails.append("crush")
        if s0["metal_change_pct"] > 10.0:
            fails.append("metal")
        fails += crimp_fails(c, cb)
        if sf is not None and fb is not None and sf < 0.9 * fb:
            fails.append("fatigue")
        rows.append({"design": d, "width_um": w, "shoulder_um": r,
                     "slowflow_screen_mm2": round(s0["lowshear_wall_plus_strut_mm2"], 3),
                     "crush_screen_kPa": round(k["radial_strength_kPa"], 1), "metal_pct": round(s0["metal_change_pct"], 2),
                     "crimp_reaches_1p1": c["reaches_target_without_interference"],
                     "crimp_strain_vs_bare_pct": round(pct(c["strain_crimp"]["p99_9"], cb["strain_crimp"]["p99_9"]), 1),
                     "expand_strain_vs_bare_pct": round(pct(c["strain_expand"]["p99_9"], cb["strain_expand"]["p99_9"]), 1),
                     "pressure_vs_bare_pct": round(pct(c["pressure_to_nominal_kPa"], cb["pressure_to_nominal_kPa"]), 1),
                     "recoil_pct": round(c["recoil_pct"], 2), "foreshortening_pct": round(c["foreshortening_pct"], 2),
                     "fatigue_SF_p0_1": r_(sf, 3), "fails": "; ".join(fails) or "none"})
    for row in [rows[-1]] + rows[:-1]:
        sfs = "" if row["fatigue_SF_p0_1"] is None else f"{row['fatigue_SF_p0_1']:.3f}"
        if row["design"] == "bare":
            table.append(["bare", f"{row['slowflow_screen_mm2']:.2f}", f"{row['crush_screen_kPa']:.1f}", "0", "", "", "", sfs, ""])
        else:
            table.append([row["design"], f"{row['slowflow_screen_mm2']:.2f}", f"{row['crush_screen_kPa']:.1f}",
                          f"{row['metal_pct']:+.1f}%", f"{row['crimp_strain_vs_bare_pct']:+.1f}%",
                          f"{row['expand_strain_vs_bare_pct']:+.1f}%", f"{row['pressure_vs_bare_pct']:+.1f}%", sfs,
                          row["fails"].replace("; ", ", ")])
    write_csv(os.path.join(R3, "tolerance", "summary_snapfix.csv"), rows)
    md(["Design", "Slow-flow area, screen (mm²)", "Crush, screen (kPa)", "Metal vs bare", "Crimp strain vs bare",
        "Expand strain vs bare", "Balloon pressure vs bare", "Fatigue SF, 0.1%", "Fails"], table)


# ---------------------------------------------------------------------------------------------- 6. ring mesh check
def ring_mesh_check():
    cases = [("bare", "60 µm × 1", os.path.join(STRUCT, "ring_contact", "ring_bare.json"),
              os.path.join(STRUCT, "ring_contact", "unit_bare_h0.06_nz1.json")),
             ("bare", "40 µm × 2", os.path.join(STRUCT, "ring_mesh_check", "ring_bare_h0.04_nz2.json"),
              os.path.join(STRUCT, "ring_mesh_check", "unit_bare_h0.04_nz2.json")),
             ("O3b_02", "60 µm × 1", os.path.join(STRUCT, "ring_contact", "ring_O3b_02.json"),
              os.path.join(STRUCT, "ring_contact", "unit_O3b_02_h0.06_nz1.json")),
             ("O3b_02", "40 µm × 2", os.path.join(STRUCT, "ring_mesh_check", "ring_O3b_02_h0.04_nz2.json"),
              os.path.join(STRUCT, "ring_mesh_check", "unit_O3b_02_h0.04_nz2.json"))]
    rows, cols = [], []
    for d, mesh, rp, up in cases:
        r, u = json.load(open(rp)), json.load(open(up))
        reach = r["crimp_reached_mm"] < 1.1 + 1e-3
        contact = r["first_contact_D_mm"] is not None
        rows.append({"design": d, "mesh": f"h{r['h_mm']:g}_nz{r['nz']}", "ring_nodes": r["nodes"],
                     "ring_reaches_1p1mm": reach, "ring_contact_engaged": contact,
                     "ring_min_gap_at_1p1mm_um": round(r["min_gap_at_crimp_um"], 1),
                     "ring_crush_10pct_kPa": round(r["radial_strength_kPa"], 1), "unit_crush_10pct_kPa": round(u["radial_strength_kPa"], 1),
                     "ring_over_unit_crush": round(r["radial_strength_kPa"] / u["radial_strength_kPa"], 3),
                     "ring_recoil_pct": round(r["recoil_pct"], 2), "ring_foreshortening_pct": round(r["foreshortening_pct"], 2),
                     "ring_strain_crimp_p99_9": r["strain_crimp"]["p99_9"], "ring_strain_expand_p99_9": r["strain_expand"]["p99_9"],
                     "ring_release_ramped": r["release_ramped"], "_r": r, "_u": u})
        cols.append(f"{d}, {mesh}")
    R = lambda fmt: [fmt(x) for x in rows]
    table = [["Ring reaches 1.1 mm"] + R(lambda x: ("yes" if x["ring_reaches_1p1mm"] else "no") +
                                         (", contact" if x["ring_contact_engaged"] else ", no contact")),
             ["Closest approach between arms at 1.1 mm"] + R(lambda x: f"{x['ring_min_gap_at_1p1mm_um']:.1f} µm"),
             ["Ring crush at 10%"] + R(lambda x: f"{x['ring_crush_10pct_kPa']:.1f} kPa"),
             ["Unit crush at 10%"] + R(lambda x: f"{x['unit_crush_10pct_kPa']:.1f} kPa"),
             ["Ring / unit crush"] + R(lambda x: f"{x['_r']['radial_strength_kPa'] / x['_u']['radial_strength_kPa']:.2f}"),
             ["Ring recoil"] + R(lambda x: f"{x['_r']['recoil_pct']:.2f}%"),
             ["Ring foreshortening"] + R(lambda x: f"{x['_r']['foreshortening_pct']:.2f}%"),
             ["Ring strain after crimp, 99.9th percentile"] + R(lambda x: f"{x['ring_strain_crimp_p99_9']:.2f}"),
             ["Ring strain after expansion, 99.9th percentile"] + R(lambda x: f"{x['ring_strain_expand_p99_9']:.2f}")]
    out = os.path.join(STRUCT, "ring_mesh_check", "summary.csv")
    write_csv(out, [{k: v for k, v in x.items() if not k.startswith("_")} for x in rows])
    md([""] + cols, table)
    bc, bf, oc, of = rows
    for name, c, f in (("bare", bc, bf), ("O3b_02", oc, of)):
        print(f"{name}: gap {f['_r']['min_gap_at_crimp_um'] - c['_r']['min_gap_at_crimp_um']:+.1f} um, ring crush "
              f"{pct(f['_r']['radial_strength_kPa'], c['_r']['radial_strength_kPa']):+.1f}%, unit crush "
              f"{pct(f['_u']['radial_strength_kPa'], c['_u']['radial_strength_kPa']):+.1f}%, expand strain "
              f"{pct(f['_r']['strain_expand']['p99_9'], c['_r']['strain_expand']['p99_9']):+.1f}%")
    for mesh, b, o in (("60 um x 1", bc, oc), ("40 um x 2", bf, of)):
        print(f"O3b_02 vs bare, {mesh}: ring {pct(o['_r']['radial_strength_kPa'], b['_r']['radial_strength_kPa']):+.1f}%, "
              f"unit {pct(o['_u']['radial_strength_kPa'], b['_u']['radial_strength_kPa']):+.1f}%")
    print()


TABLES = {"crimp_expand": crimp_expand, "round1": round1, "round2": round2, "round3": round3,
          "tolerance": tolerance, "tolerance_snapfix": tolerance_snapfix, "ring_mesh_check": ring_mesh_check}

if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in list(TABLES) + ["all"]:
        sys.exit(__doc__)
    for name in (TABLES if sys.argv[1] == "all" else [sys.argv[1]]):
        print(f"== {name}")
        TABLES[name]()
