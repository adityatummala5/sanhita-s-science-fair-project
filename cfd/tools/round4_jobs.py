#!/usr/bin/env python3
"""Round 4 (18 Dec 2026) job lists for tools/worker_queue.py.

    python3 tools/round4_jobs.py screen-K-N                 strength screen, worker K of N (screen-a/-b: 1 and 2 of 2)
    python3 tools/round4_jobs.py missing                    screen jobs with no result file yet (reruns)
    python3 tools/round4_jobs.py full DESIGN [SEEDS]        medium pulsatile flow + 10 platelet seeds

Screen: the standard crown test and the crimp test for every round 4 candidate plus bare, R2 and
O3b_02 as references, 2 CalculiX threads each (16 jobs at once on a 32-vCPU worker).
Full: medium-mesh pulsatile flow on 16 MPI ranks (LAD waveform, 2 cycles, run.py exactly as the
step 1 / Run B jobs), the flow-field cache (seeds.py --prepare 8), then platelet seeds 1..SEEDS
(default 10) with the fixed model at parcel weight 8, each with an explicit 3 k-d tree threads and
OMP/BLAS threads pinned to 3, so 10 seeds use 30 of 32 vCPUs. Every command runs under `timeout`.
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s12_jobs_lib import F, S, P

LAD = "results/3_lad_waveform"
HERE = os.path.dirname(os.path.abspath(__file__))
PY = "../.venv/bin/python"
SEED_CORES = 3
PIN = f"OMP_NUM_THREADS={SEED_CORES} OPENBLAS_NUM_THREADS={SEED_CORES} MKL_NUM_THREADS={SEED_CORES} NUMBA_NUM_THREADS={SEED_CORES}"


def timed(job, secs):
    job["cmd"] = job["cmd"].replace(f"{PY} ", f"timeout {secs} {PY} ", 1)
    return job


def screen_jobs():
    cands = [c["name"] for c in json.load(open(os.path.join(HERE, "..", "opt", "round4_candidates.json")))]
    names = ["bare", "R2_big_round", "O3b_02"] + cands
    jobs = []
    for n in names:
        for mode in ("strength", "crimp"):
            jobs.append({"id": f"{mode}_{n}", "cores": 2, "after": [],
                         "cmd": f"cd /workspace/dentiflow/cfd && DENTIFLOW_APEX_SNAP_UM=1.0 timeout 9000 {PY} opt/round4_screen.py {mode} {n} --threads 2"})
    return jobs


if "+" in sys.argv[1:]:                 # several job sets for one worker: SET1 ARGS + SET2 ARGS ...
    import subprocess
    parts, cur = [], []
    for t in sys.argv[1:]:
        (parts.append(cur), cur := []) if t == "+" else cur.append(t)
    parts.append(cur)
    out = []
    for p_ in parts:
        out += json.loads(subprocess.run([sys.executable, os.path.abspath(__file__), *p_], capture_output=True, text=True, check=True).stdout)
    print(json.dumps(out, indent=1)); sys.exit(0)
which = sys.argv[1]
if which.startswith("screen"):
    # screen-K-N: worker K of N takes every Nth job (screen-a / screen-b were the first run, 2 workers)
    jobs = screen_jobs()
    jobs = jobs[0::2] + jobs[1::2]          # crown tests first, then crimp tests (the crown tests decide the finalists)
    if which in ("screen-a", "screen-b"):
        k, n = (0 if which == "screen-a" else 1), 2
    else:
        _, k, n = which.split("-"); k, n = int(k) - 1, int(n)
    jobs = jobs[k::n]
elif which == "missing":
    # screen jobs whose result file is not in opt/results/round4/<mode>/ (reruns after a failure)
    res = os.path.join(HERE, "..", "opt", "results", "round4")
    jobs = [j for j in screen_jobs() if not os.path.exists(os.path.join(res, j["id"].split("_", 1)[0], j["id"].split("_", 1)[1] + ".json"))]
elif which in ("mesh-coarse", "mesh-fine"):
    # Mesh check of a round 4 design with Run A's settings (tools/s12_jobs_lib.gci_queue): coarse, or fine5
    # (5 um at the stent) started from one medium cycle mapped at t = 0.9 s, cycle 2 solved on fine5.
    # Seeds 1..N at parcel weight 8 into results/3_lad_waveform/mesh_convergence/platelets/<mesh>/, each
    # with 2 explicit k-d tree threads (15 seeds use 30 of 32 vCPUs).
    d = sys.argv[2]; n_seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 15
    MC = "/workspace/dentiflow/cfd/results/3_lad_waveform/mesh_convergence/platelets"
    cfd = "cd /workspace/dentiflow/cfd && "
    def seedjob(mesh, case, k, after):
        j = S(d, k, 8, f"{MC}/{mesh}", case=case, extra=" --threads 2", jid=f"seed_{mesh}_{d}_{k}", after=after, threads_ok=False)
        j["cmd"] = j["cmd"].replace("PYTHONUNBUFFERED=1 ", "PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 ")
        j["cores"] = 2
        return timed(j, 8 * 3600)
    if which == "mesh-coarse":
        case = f"runs/coarse-pulsatile/{d}"
        jobs = [timed(F(d, "coarse", 16), 4 * 3600), timed(P(d, 8, case=case, jid=f"prep_{d}_coarse", after=[f"{d}_coarse"]), 2 * 3600)]
        jobs += [seedjob("coarse", case, k, [f"prep_{d}_coarse"]) for k in range(1, n_seeds + 1)]
    else:
        c1 = f"runs/medium-pulsatile-c1map/{d}"; src = f"/workspace/src_c1_{d}"; case = f"runs/fine5-pulsatile/{d}"
        jobs = [
            {"id": f"{d}_fine5_mesh", "cores": 10, "after": [],
             "cmd": cfd + f"timeout 7200 {PY} run.py --preset fine5 --mode pulsatile --only {d} --np 10 --cycles 2 --snapshots 20 --mesh-only"},
            {"id": f"{d}_medium_c1", "cores": 20, "after": [],
             "cmd": cfd + f"timeout 10800 {PY} run.py --config config/c1map.json --preset medium --mode pulsatile --only {d} --np 20 --cycles 1 --snapshots 2"},
            {"id": f"{d}_map", "cores": 4, "after": [f"{d}_fine5_mesh", f"{d}_medium_c1"],
             "cmd": cfd + f"rm -rf {src} && mkdir -p {src}/constant {src}/0.9 && cp -r {c1}/constant/polyMesh "
                          f"{c1}/constant/boundaryData {src}/constant/ && cp -r {c1}/system {src}/ && "
                          f"cp {c1}/0.9/U {c1}/0.9/p {src}/0.9/ && "
                          f"timeout 7200 {PY} tools/map_to_fine.py --fine {case} --src {src} --src-time 0.9 --np 28"},
            timed(F(d, "fine5", 28, after=[f"{d}_map"]), 8 * 3600),
            timed(P(d, 20, case=case, jid=f"prep_{d}_fine5", after=[f"{d}_fine5"]), 3 * 3600),
        ]
        jobs += [seedjob("fine5", case, k, [f"prep_{d}_fine5"]) for k in range(1, n_seeds + 1)]
elif which == "ring":
    # Whole ring with contact (40 um, 2 layers, as the 17 Dec ring mesh check) with the crown-tip fix,
    # 4 CalculiX threads each (a 16-vCPU worker).
    jobs = [{"id": f"ring_{n}", "cores": 4, "after": [],
             "cmd": f"cd /workspace/dentiflow/cfd && DENTIFLOW_APEX_SNAP_UM=1.0 CCX_TIMEOUT_S=36000 timeout 40000 {PY} strength/ring_fea.py "
                    f"--design {n} --h 0.04 --nz 2 --threads 4 --out /workspace/ring_runs"}
            for n in ("R4_TVW120_90", "bare", "R2_big_round", "O3b_02")]
elif which == "tolerance":
    # TVW120_90 tolerance variants (crown and crimp tests), then the fatigue check (vessel mode) of the
    # winner and the references, all with the crown-tip fix.
    tol = [c["name"] for c in json.load(open(os.path.join(HERE, "..", "opt", "round4_candidates.json"))) if c["name"].startswith("R4t_")]
    jobs = []
    for mode in ("strength", "crimp"):
        jobs += [{"id": f"{mode}_{n}", "cores": 2, "after": [],
                  "cmd": f"cd /workspace/dentiflow/cfd && DENTIFLOW_APEX_SNAP_UM=1.0 timeout 9000 {PY} opt/round4_screen.py {mode} {n} --threads 2"}
                 for n in tol]
    jobs += [{"id": f"fatigue_{n}", "cores": 2, "after": [],
              "cmd": f"cd /workspace/dentiflow/cfd && DENTIFLOW_APEX_SNAP_UM=1.0 CCX_TIMEOUT_S=14400 timeout 16000 {PY} strength/fatigue.py "
                     f"--design {n} --mode vessel --threads 2 --out /workspace/fat_runs"}
             for n in ("R4_TVW120_90", "bare", "R2_big_round", "O3b_02")]
elif which == "full":
    d = sys.argv[2]; n_seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 10
    jobs = [timed(F(d, "medium", 16), 8 * 3600), timed(P(d, 8, after=[f"{d}_medium"]), 2 * 3600)]
    for s in range(1, n_seeds + 1):
        j = S(d, s, 8, f"{LAD}/fixed_model_medium", extra=f" --threads {SEED_CORES}", jid=f"fm_{d}_{s}",
              after=[f"prep_{d}"], threads_ok=False)
        j["cmd"] = j["cmd"].replace("PYTHONUNBUFFERED=1 ", f"PYTHONUNBUFFERED=1 {PIN} ")
        j["cores"] = SEED_CORES
        jobs.append(timed(j, 6 * 3600))
else:
    raise SystemExit(f"unknown job set {which}")
print(json.dumps(jobs, indent=1))
