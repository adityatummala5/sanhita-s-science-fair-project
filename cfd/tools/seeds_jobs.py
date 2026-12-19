#!/usr/bin/env python3
"""Extra platelet seeds (18 Dec 2026): seeds 6-15 on fine5 and 6-10 on coarse for bare, R2 and O3b_02.

The Run A flow fields were not kept, so each worker first regenerates its design's coarse and fine5
flow exactly as Run A did (tools/s12_jobs_lib.py gci_queue: one medium cycle, mapped onto fine5 at
t = 0.9 s, second cycle on fine5), then runs the new seeds. One dedicated 32-vCPU worker per design.
Every seed gets an explicit 2 k-d tree threads (--threads 2, "cores": 2), so 15 seeds fill 30 of
32 vCPUs and nothing is oversubscribed.

    python3 tools/seeds_jobs.py bare > /workspace/q/jobs/00.json
"""
import json, sys
sys.path.insert(0, __import__("os").path.dirname(__file__))
from s12_jobs_lib import gci_queue, MC

FINE5_SEEDS = range(6, 16)
COARSE_SEEDS = range(6, 11)
THREADS = 2


def seed_job(d, mesh, k):
    case = f"runs/{mesh}-pulsatile/{d}"
    return {"id": f"seed_{mesh}_{d}_{k}", "cores": THREADS, "after": [f"prep_{d}_{mesh}"],
            "threads_ok": False,
            "cmd": f"cd /workspace/dentiflow/cfd && PYTHONUNBUFFERED=1 ../.venv/bin/python seeds.py --design {d} "
                   f"--seeds {k} --jobs 1 --threads {THREADS} --weight 8 --no-media --out-root {MC}/{mesh} "
                   f"--case {case}"}


def queue(d):
    jobs = [j for j in gci_queue(d, ()) if not j["id"].startswith("seed_")]   # flow + prep jobs only
    jobs += [seed_job(d, "fine5", k) for k in FINE5_SEEDS]
    jobs += [seed_job(d, "coarse", k) for k in COARSE_SEEDS]
    return jobs


if __name__ == "__main__":
    print(json.dumps(queue(sys.argv[1]), indent=1))
