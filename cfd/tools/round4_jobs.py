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
