#!/usr/bin/env python3
"""Run B (16 Dec 2026) job list: robustness checks on O3b_02, the recommended round-3 design.

    python3 tools/runb_jobs.py > /workspace/q/jobs/runb.json

Medium-mesh pulsatile flow for O3b_02 at rest (re-solved, so the platelet seeds have a flow case on this
worker) and three flow variants (hyperemia x3, Newtonian blood, 50 um embedding), each followed by a
flow-field cache step and platelet seeds at W = 8 with the fixed model:
  * 3 seeds per variant, out to sensitivity/<variant>/O3b_02_<suffix>/
  * 3 seeds with the Ito drift term on the rest flow, out to sensitivity/ito_drift/O3b_02/
  * rest-flow seeds 6-10, out to fixed_model_medium/O3b_02/ (seeds 1-5 are from step 1A)
Seeds take 4 cores each (k-d tree threads), so at most 8 run at once on a 32-vCPU worker.
Every command runs under `timeout` so a hung job cannot keep the worker awake.
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s12_jobs_lib import F, S, P

LAD = "results/3_lad_waveform"
SEED_CORES = 4


def timed(job, secs):
    job["cmd"] = job["cmd"].replace("../.venv/bin/python", f"timeout {secs} ../.venv/bin/python")
    return job


def seed(case, s, out, jid, after, extra=""):
    j = S(case, s, 8, out, extra=f" --threads {SEED_CORES}{extra}", jid=jid, after=after, threads_ok=False)
    j["cores"] = SEED_CORES
    return timed(j, 6 * 3600)


flows = [("O3b_02", 8), ("O3b_02_hyp3", 12), ("O3b_02_newt", 8), ("O3b_02_emb50", 8)]
jobs = [timed(F(d, "medium", n), 7 * 3600) for d, n in flows]
jobs += [timed(P(d, 8, after=[f"{d}_medium"]), 2 * 3600) for d, _ in flows]
for s in range(6, 11):
    jobs.append(seed("O3b_02", s, f"{LAD}/fixed_model_medium", f"fm_O3b_02_{s}", ["prep_O3b_02"]))
for s in (1, 2, 3):
    jobs.append(seed("O3b_02", s, f"{LAD}/sensitivity/ito_drift", f"drift_O3b_02_{s}", ["prep_O3b_02"],
                     extra=" --param ito_drift=true"))
for d, var in (("O3b_02_hyp3", "hyperemia"), ("O3b_02_newt", "newtonian"), ("O3b_02_emb50", "embed50")):
    for s in (1, 2, 3):
        jobs.append(seed(d, s, f"{LAD}/sensitivity/{var}", f"{var}_{d}_{s}", [f"prep_{d}"]))
print(json.dumps(jobs, indent=1))
