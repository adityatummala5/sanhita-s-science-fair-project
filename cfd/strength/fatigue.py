#!/usr/bin/env python3
"""Pulsatile fatigue (Goodman) check of one stent crown unit (same model as crown_fea.py).

Load history (one CalculiX job, large deformation and plasticity):
  1 crimp     close the ring from 3.2 mm to the crimp target (default 1.1 mm)
  2 expand    open it to 3.4 mm (balloon)
  3 deploy    let go inside the artery at diastolic pressure: the artery, overstretched by the
              stent, squeezes it (the residual, mean part of the fatigue load)
  4.. cycles  diastole -> systole -> diastole ..., repeated so that any plastic shakedown is over;
              the last systole and diastole give the mean and alternating stress at every node.

Two ways to apply the heartbeat (--mode):
  vessel  the artery is a linear spring on the ring's hoop motion, with a compliance C
          (fractional diameter change per unit pressure) and an unstented diameter D_v at
          diastolic pressure. Per crown unit, the hoop force on the ring is
              F(D, P) = R L [ (P - P_dia) - (D / D_v - 1) / C ]
          (R deployed radius, L stent length per ring). Blood pressure pushes the ring open; the
          stretched artery pulls it closed. The stented segment then moves much less than the
          native artery because the stent is stiffer than the artery.
  disp    the ring is forced through the full diameter change of the native (unstented) artery,
          D_sys / D_dia = 1 + C (P_sys - P_dia), starting from the deployed diastolic state of the
          vessel run. This is the conservative bound: a stent as compliant as the artery.
          Needs the diastolic hoop displacement from the vessel run (read from its result file).

Output per run (work folder): fatigue.json (safety factors, percentiles, history) and
nodes.npz (per-node mean and alternating stress, volume weight, coordinates) for plots.

Run from cfd/:
  python3 strength/fatigue.py --design bare --mode vessel --out /workspace/fatigue
  python3 strength/fatigue.py --design bare --mode disp   --out /workspace/fatigue
"""
import argparse, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); CFD = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(CFD, "opt"))
import crown_fea as cf

MMHG = 133.322e-6          # MPa per mmHg


def load_extra_designs():
    """Optimizer candidates (round*_candidates.json) are not in experiment.json; add them, as
    crimp_expand.py does."""
    try:
        import designs as dz, glob
        for f in sorted(glob.glob(os.path.join(CFD, "opt", "round*_candidates.json"))):
            dz.add_to_config([c["entry"] for c in json.load(open(f)) if "entry" in c])
    except (FileNotFoundError, ImportError):
        pass


def build(d, h, nz):
    """crown_fea.build_mesh, with a strut width parameter if crown_fea has one (helper C adds it)."""
    return cf.build_mesh(d, h, nz)


def write_inp(path, ntag, X, etag, conn, steps, spring_k):
    """Crown unit as in crown_fea.write_inp (apex plane A held in hoop, plane B tied to node NM),
    plus a grounded hoop spring on NM (the artery). The spring is there from the start, but while
    NM's displacement is prescribed (crimp, expand) its force goes into NM's support, not the strut.
    steps: list of dicts {kind: disp|load, val: number, amp: (start, end) or None, out: bool}."""
    sA = np.abs(X[:, 1]) < 1e-7; sB = np.abs(X[:, 1] - cf.DS) < 1e-7; z0 = np.abs(X[:, 2]) < 1e-7
    nA, nB = ntag[sA], ntag[sB]
    xA = ntag[sA][np.argmin(np.abs(X[sA, 0] - (-cf.RHO)) + np.abs(X[sA, 2]))]
    master = int(nB[0])
    with open(path, "w") as f:
        f.write("*NODE\n")
        for t, (x, y, z) in zip(ntag, X):
            f.write(f"{t},{x:.9g},{y:.9g},{z:.9g}\n")
        f.write("*ELEMENT,TYPE=C3D10,ELSET=EALL\n")
        for t, c in zip(etag, conn):
            f.write(f"{t}," + ",".join(str(v) for v in c) + "\n")
        def nset(name, ids):
            f.write(f"*NSET,NSET={name}\n")
            for i in range(0, len(ids), 12):
                f.write(",".join(str(v) for v in ids[i:i + 12]) + "\n")
        nset("NA", nA); nset("NAZ", ntag[sA & z0]); nset("NBZ", ntag[sB & z0])
        nset("NX", [xA]); nset("NM", [master]); nset("NA1", [int(nA[0])])
        f.write("*EQUATION\n")
        for n in nB:
            if n != master:
                f.write(f"2\n{n},2,1.,{master},2,-1.\n")
        f.write(f"*ELEMENT,TYPE=SPRING1,ELSET=ESPR\n{int(etag.max()) + 1},{master}\n")
        f.write(f"*SPRING,ELSET=ESPR\n2\n{spring_k:.9g}\n")
        f.write("*MATERIAL,NAME=L605\n*ELASTIC\n%g,%g\n" % (cf.E_MPA, cf.NU))
        f.write("*PLASTIC\n%g,0.\n%g,%g\n" % (cf.SY, cf.SU_TRUE, cf.EP_U))
        f.write("*SOLID SECTION,ELSET=EALL,MATERIAL=L605\n")
        for i, s in enumerate(steps):
            if s.get("amp"):
                f.write(f"*AMPLITUDE,NAME=A{i}\n0.,{s['amp'][0]:.9g},1.,{s['amp'][1]:.9g}\n")
        f.write("*BOUNDARY\nNA,2,2,0.\nNAZ,3,3,0.\nNBZ,3,3,0.\nNX,1,1,0.\n")
        base = "NA,2,2,0.\nNAZ,3,3,0.\nNBZ,3,3,0.\nNX,1,1,0.\n"
        prev = None
        for i, s in enumerate(steps):
            inc = s.get("inc", 0.05)
            f.write(f"*STEP,NLGEOM,INC=2000\n*STATIC\n{inc},1.,1e-6,{max(inc, 0.2)}\n")
            if s["kind"] == "disp":
                if prev == "load":
                    f.write("*BOUNDARY,OP=NEW\n" + base + "*CLOAD,OP=NEW\nNM,2,0.\n")
                f.write(f"*BOUNDARY\nNM,2,2,{s['val']:.9g}\n")
            else:                                   # hoop load on NM, ramped by its amplitude
                if prev != "load":
                    f.write("*BOUNDARY,OP=NEW\n" + base)
                f.write(f"*CLOAD,OP=NEW,AMPLITUDE=A{i}\nNM,2,1.\n")
            prev = s["kind"]
            f.write("*NODE PRINT,NSET=NA,TOTALS=ONLY,FREQUENCY=10000\nRF\n*NODE PRINT,NSET=NM,FREQUENCY=10000\nU\n"
                    "*NODE PRINT,NSET=NA1,FREQUENCY=10000\nU\n")
            if s.get("out", True):
                f.write("*NODE FILE,FREQUENCY=10000\nU\n*EL FILE,FREQUENCY=10000\nS,E,PEEQ\n")
            f.write("*END STEP\n")
    return master


def read_frd_steps(path, ids, want):
    """Stress (6 components), total strain (6) and PEEQ at every node for the step-end times in want."""
    pos = {n: i for i, n in enumerate(ids)}
    out, tm, name, cur, ncomp = {}, None, None, None, 0
    for line in open(path):
        if line.startswith("  100C"):
            tm = float(line[12:25])
        elif line.startswith(" -4"):
            name = line[5:13].strip()
            key = next((k for k in want if abs(tm - k) < 1e-6), None) if tm is not None else None
            if key is not None and name.split()[0] in ("STRESS", "TOSTRAIN", "PE"):
                ncomp = 1 if name.startswith("PE") else 6
                cur = np.zeros((len(ids), ncomp)); ckey = (key, name.split()[0])
            else:
                cur = None
        elif line.startswith(" -1") and cur is not None:
            i = pos.get(int(line[3:13]))
            if i is not None:
                cur[i] = [float(line[13 + 12 * j:25 + 12 * j]) for j in range(ncomp)]
        elif line.startswith(" -3") and cur is not None:
            out[ckey] = cur; cur = None
    return out


def vm(s):
    """von Mises of an (n, 6) tensor array (xx, yy, zz, xy, yz, zx)."""
    return np.sqrt(0.5 * ((s[:, 0] - s[:, 1]) ** 2 + (s[:, 1] - s[:, 2]) ** 2 + (s[:, 2] - s[:, 0]) ** 2)
                   + 3 * (s[:, 3] ** 2 + s[:, 4] ** 2 + s[:, 5] ** 2))


def principal_max(s):
    m = np.zeros((len(s), 3, 3))
    m[:, 0, 0], m[:, 1, 1], m[:, 2, 2] = s[:, 0], s[:, 1], s[:, 2]
    m[:, 0, 1] = m[:, 1, 0] = s[:, 3]; m[:, 1, 2] = m[:, 2, 1] = s[:, 4]; m[:, 0, 2] = m[:, 2, 0] = s[:, 5]
    return np.linalg.eigvalsh(m)[:, -1]


def principal_all(s):
    m = np.zeros((len(s), 3, 3))
    m[:, 0, 0], m[:, 1, 1], m[:, 2, 2] = s[:, 0], s[:, 1], s[:, 2]
    m[:, 0, 1] = m[:, 1, 0] = s[:, 3]; m[:, 1, 2] = m[:, 2, 1] = s[:, 4]; m[:, 0, 2] = m[:, 2, 0] = s[:, 5]
    return np.linalg.eigvalsh(m)


def goodman(sa, sm, se, su):
    """Goodman safety factor per node; a compressive mean stress is given no credit (taken as 0)."""
    return 1.0 / np.maximum(sa / se + np.maximum(sm, 0.0) / su, 1e-12)


def wpct(v, w, q):
    """Volume-weighted q-quantile of v (q in 0..1)."""
    o = np.argsort(v); cw = np.cumsum(w[o]) / w.sum()
    return float(v[o][min(np.searchsorted(cw, q), len(v) - 1)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True)
    ap.add_argument("--mode", choices=("vessel", "disp"), default="vessel")
    ap.add_argument("--h", type=float, default=0.015); ap.add_argument("--nz", type=int, default=3)
    ap.add_argument("--crimp-mm", type=float, default=1.1); ap.add_argument("--expand-mm", type=float, default=3.4)
    ap.add_argument("--p-dia", type=float, default=80.0, help="diastolic pressure, mmHg")
    ap.add_argument("--p-sys", type=float, default=160.0, help="systolic pressure, mmHg")
    ap.add_argument("--compliance", type=float, default=6.0, help="native artery compliance, %% diameter change per 100 mmHg")
    ap.add_argument("--vessel-mm", type=float, default=3.0, help="unstented artery diameter at diastolic pressure, mm")
    ap.add_argument("--cycles", type=int, default=3)
    ap.add_argument("--se", type=float, default=207.0, help="fatigue limit, MPa stress amplitude (Marrey et al. 2006: 207 MPa at 4e8 cycles); summarize_fatigue.py recomputes")
    ap.add_argument("--su", type=float, default=1449.0, help="ultimate tensile strength, MPa (true stress, Marrey et al. 2006)")
    ap.add_argument("--threads", type=int, default=8); ap.add_argument("--out", default=os.path.join(HERE, "fatigue_runs"))
    ap.add_argument("--release-force", type=float, default=None)
    a = ap.parse_args()
    load_extra_designs()
    d = cf.design_params(a.design)
    tag = f"{a.design}_h{a.h:g}_nz{a.nz}"
    wd = os.path.join(a.out, tag, a.mode); os.makedirs(wd, exist_ok=True)
    ntag, X, etag, conn, volume, bb, phi = build(d, a.h, a.nz)
    DS, L = cf.DS, cf.PITCH
    d_crimp = DS * (a.crimp_mm / cf.D_NOM - 1); d_exp = DS * (a.expand_mm / cf.D_NOM - 1)
    C = a.compliance / 100.0 / (100 * MMHG)              # fraction per MPa
    R = cf.R_MEAN                                         # ring radius for pressure -> hoop force (as crown_fea)
    Dv = a.vessel_mm
    k = R * L * cf.D_NOM / (C * Dv * DS)                  # spring on NM, N per mm of hoop displacement
    F0 = lambda p_mmhg: R * L * (p_mmhg - a.p_dia) * MMHG - R * L / C * (cf.D_NOM / Dv - 1)
    F_dia, F_sys = F0(a.p_dia), F0(a.p_sys)
    steps = [dict(kind="disp", val=d_crimp, out=False), dict(kind="disp", val=d_exp, out=True)]
    if a.mode == "vessel":
        rel_start = a.release_force
        steps.append(dict(kind="load", amp=(rel_start if rel_start is not None else F_dia, F_dia), out=True))
        for c in range(a.cycles):
            steps.append(dict(kind="load", amp=(F_dia, F_sys), inc=0.25, out=c == a.cycles - 1))
            steps.append(dict(kind="load", amp=(F_sys, F_dia), inc=0.25, out=c == a.cycles - 1))
    else:
        vres = json.load(open(os.path.join(a.out, tag, "vessel", "fatigue.json")))
        u_dia = vres["u_deployed_diastole_mm"]; rel_start = vres.get("release_force_N")
        D_dia = cf.D_NOM * (1 + u_dia / DS)
        u_sys = DS * (D_dia * (1 + C * (a.p_sys - a.p_dia) * MMHG) / cf.D_NOM - 1)
        steps.append(dict(kind="load", amp=(rel_start if rel_start is not None else F_dia, F_dia), out=True))
        for c in range(a.cycles):
            steps.append(dict(kind="disp", val=u_sys, inc=0.25, out=c == a.cycles - 1))
            steps.append(dict(kind="disp", val=u_dia, inc=0.25, out=c == a.cycles - 1))
    inp = os.path.join(wd, "fat.inp")

    def go(release_start):
        if release_start is not None:
            steps[2]["amp"] = (release_start, F_dia)
        write_inp(inp, ntag, X, etag, conn, steps, k)
        return cf.run_ccx("fat", wd, a.threads)
    os.environ.setdefault("CCX_TIMEOUT_S", "10800")
    release_force = rel_start
    try:
        runtime = go(rel_start)
    except RuntimeError:
        if rel_start is not None:
            raise
        # the load jump at release did not converge: ramp the hoop load from the end-of-expansion
        # value (strut force plus spring force) down to the diastolic artery load
        h2 = [h for h in cf.read_dat(os.path.join(wd, "fat.dat")) if abs(h["t"] - 2.0) < 1e-9]
        if not h2:
            raise
        release_force = h2[-1]["N"] + k * h2[-1]["uB"]
        runtime = go(release_force)
    hist = cf.read_dat(os.path.join(wd, "fat.dat"))
    n = len(steps); t_sys, t_dia = float(n - 1), float(n)
    ends = {round(h["t"]): h for h in hist if abs(h["t"] - round(h["t"])) < 1e-9}
    u_dep = ends[3]["uB"]
    D_of = lambda u: cf.D_NOM * (1 + u / DS)
    # per-node fields
    ids = ntag
    fr = read_frd_steps(os.path.join(wd, "fat.frd"), ids, (2.0, 3.0, t_sys, t_dia))
    Ss, Sd = fr[(t_sys, "STRESS")], fr[(t_dia, "STRESS")]
    Es, Ed = fr[(t_sys, "TOSTRAIN")], fr[(t_dia, "TOSTRAIN")]
    pe = fr.get((t_dia, "PE"), np.zeros((len(ids), 1)))[:, 0]
    Sm, Sa = 0.5 * (Ss + Sd), 0.5 * (Ss - Sd)
    sa_vm = vm(Sa); sm_vm = vm(Sm) * np.sign(Sm[:, 0] + Sm[:, 1] + Sm[:, 2])   # mean: von Mises signed by the trace
    # scalar method (Marrey et al. 2006): maximum principal stress at systole and diastole
    p1s, p1d = principal_max(Ss), principal_max(Sd)
    sa_p1, sm_p1 = 0.5 * np.abs(p1s - p1d), 0.5 * (p1s + p1d)
    # tensor method (Marrey et al. 2018): principal values of the mean and alternating tensors
    sm_t = principal_max(Sm); ev_a = principal_all(Sa); sa_t = np.abs(ev_a).max(1)
    # alternating strain (engineering shear in CalculiX's E output is tensor shear: use vm-equivalent of tensor)
    Ea = 0.5 * (Es - Ed)
    ea_eq = np.sqrt(2.0 / 9.0 * ((Ea[:, 0] - Ea[:, 1]) ** 2 + (Ea[:, 1] - Ea[:, 2]) ** 2 + (Ea[:, 2] - Ea[:, 0]) ** 2
                                 + 6 * (Ea[:, 3] ** 2 + Ea[:, 4] ** 2 + Ea[:, 5] ** 2)))
    c0 = conn - 1
    v6 = np.abs(np.einsum("ij,ij->i", np.cross(X[c0[:, 1]] - X[c0[:, 0]], X[c0[:, 2]] - X[c0[:, 0]]), X[c0[:, 3]] - X[c0[:, 0]]))
    w = np.zeros(len(ids)); np.add.at(w, c0.ravel(), np.repeat(v6 / 60, 10))
    sf_vm = goodman(sa_vm, sm_vm, a.se, a.su); sf_p1 = goodman(sa_p1, sm_p1, a.se, a.su); sf_t = goodman(sa_t, sm_t, a.se, a.su)
    imin = int(np.argmin(sf_vm))
    summ = lambda sf: {"min": float(sf.min()), "p0_1": wpct(sf, w, 0.001), "p1": wpct(sf, w, 0.01), "median": wpct(sf, w, 0.5)}
    res = {"design": a.design, "mode": a.mode, "h_mm": a.h, "nz": a.nz, "nodes": int(len(ids)),
           "crimp_mm": a.crimp_mm, "expand_mm": a.expand_mm, "p_dia_mmHg": a.p_dia, "p_sys_mmHg": a.p_sys,
           "compliance_pct_per_100mmHg": a.compliance, "vessel_mm": Dv, "spring_N_per_mm": k,
           "F_dia_N": F_dia, "F_sys_N": F_sys, "se_MPa": a.se, "su_MPa": a.su, "release_force_N": release_force,
           "u_deployed_diastole_mm": float(ends[3]["uB"]), "u_expanded_mm": float(ends[2]["uB"]),
           "D_expanded_mm": D_of(ends[2]["uB"]), "D_deployed_diastole_mm": D_of(u_dep),
           "D_last_systole_mm": D_of(ends[n - 1]["uB"]), "D_last_diastole_mm": D_of(ends[n]["uB"]),
           "pulsatile_diameter_change_pct": float(100 * (D_of(ends[n - 1]["uB"]) - D_of(ends[n]["uB"])) / D_of(ends[n]["uB"])),
           "sf_goodman_tensor": summ(sf_t), "sf_goodman_vm": summ(sf_vm), "sf_goodman_p1": summ(sf_p1),
           "sigma_a_vm_MPa": {"max": float(sa_vm.max()), "p99_9": wpct(sa_vm, w, 0.999), "p99": wpct(sa_vm, w, 0.99)},
           "sigma_m_vm_MPa": {"max": float(sm_vm.max()), "p99_9": wpct(sm_vm, w, 0.999), "p99": wpct(sm_vm, w, 0.99)},
           "strain_a_eq": {"max": float(ea_eq.max()), "p99_9": wpct(ea_eq, w, 0.999)},
           "worst_node": {"id": int(ids[imin]), "xyz_mm": X[imin].tolist(), "sigma_a": float(sa_vm[imin]),
                          "sigma_m": float(sm_vm[imin]), "peeq": float(pe[imin])},
           "peeq_after_deploy_max": float(pe.max()), "runtime_s": runtime,
           "history": [{"t": h["t"], "D_mm": D_of(h["uB"]), "N": h["N"]} for h in hist]}
    json.dump(res, open(os.path.join(wd, "fatigue.json"), "w"), indent=1)
    np.savez_compressed(os.path.join(wd, "nodes.npz"), xyz=X.astype(np.float32), w=w.astype(np.float32),
                        sa_vm=sa_vm.astype(np.float32), sm_vm=sm_vm.astype(np.float32),
                        sa_p1=sa_p1.astype(np.float32), sm_p1=sm_p1.astype(np.float32),
                        sa_t=sa_t.astype(np.float32), sm_t=sm_t.astype(np.float32),
                        ea_eq=ea_eq.astype(np.float32), peeq=pe.astype(np.float32))
    np.savez_compressed(os.path.join(wd, "tensors.npz"), Sm=Sm.astype(np.float32), Sa=Sa.astype(np.float32))
    print(json.dumps({k_: v for k_, v in res.items() if k_ != "history"}, indent=1))


if __name__ == "__main__":
    main()
