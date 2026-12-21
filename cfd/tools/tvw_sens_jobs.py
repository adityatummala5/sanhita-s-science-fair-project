#!/usr/bin/env python3
"""TVW120_90 robustness (21 Dec 2026): the Run B flow checks, now on the round 4 lead design.

    python3 tools/tvw_sens_jobs.py > /workspace/q/jobs/tvw.json

Same protocol as Run B on O3b_02 (tools/runb_jobs.py) and step 1D on R2: medium-mesh pulsatile flow for
three flow variants of R4_TVW120_90 (hyperemia x3, Newtonian blood, 50 um embedding; entries
R4_TVW120_90_hyp3 / _newt / _emb50 in config/experiment.json), the flow-field cache, then 3 platelet
seeds per variant at W = 8 with the fixed model, out to sensitivity/<variant>/R4_TVW120_90_<suffix>/.
The bare arm of each check is step 1D's (same settings, 3 seeds); the rest-flow baseline is round 4's
10 medium seeds in fixed_model_medium/R4_TVW120_90/.
Seeds get an explicit 3 k-d tree threads with OMP/BLAS pinned to 3 (as round 4), so every seed runs
multi-threaded, not just the last of a batch. Thread count changes speed only, not results.
Every command runs under `timeout`, so a hung job cannot keep the worker awake.
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s12_jobs_lib import F, S, P

LAD = "results/3_lad_waveform"
PY = "../.venv/bin/python"
SEED_CORES = 3
PIN = f"OMP_NUM_THREADS={SEED_CORES} OPENBLAS_NUM_THREADS={SEED_CORES} MKL_NUM_THREADS={SEED_CORES} NUMBA_NUM_THREADS={SEED_CORES}"
D = "R4_TVW120_90"


def timed(job, secs):
    job["cmd"] = job["cmd"].replace(f"{PY} ", f"timeout {secs} {PY} ", 1)
    return job


# ranks per flow: hyperemia is the slowest (Run B: 166 min at 12 ranks), so it gets the most
variants = [(f"{D}_hyp3", "hyperemia", 14), (f"{D}_newt", "newtonian", 8), (f"{D}_emb50", "embed50", 8)]
jobs = [timed(F(d, "medium", n), 8 * 3600) for d, _, n in variants]
jobs += [timed(P(d, 8, after=[f"{d}_medium"]), 2 * 3600) for d, _, _ in variants]
for d, var, _ in variants:
    for s in (1, 2, 3):
        j = S(d, s, 8, f"{LAD}/sensitivity/{var}", extra=f" --threads {SEED_CORES}", jid=f"{var}_{d}_{s}",
              after=[f"prep_{d}"], threads_ok=False)
        j["cmd"] = j["cmd"].replace("PYTHONUNBUFFERED=1 ", f"PYTHONUNBUFFERED=1 {PIN} ")
        j["cores"] = SEED_CORES
        jobs.append(timed(j, 6 * 3600))
print(json.dumps(jobs, indent=1))
