#!/usr/bin/env python3
"""Round 5 (26 Dec 2026) job lists for tools/worker_queue.py, same settings as round 4.

    round5_jobs.py strength BATCH K N        crown and crimp tests of batch BATCH's shapes, worker K of N
    round5_jobs.py full DESIGN [SEEDS]       medium pulsatile flow + platelet seeds (round4_jobs.py full)
"""
import json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
if sys.argv[1] == "strength":
    b, k, n = (int(v) for v in sys.argv[2:5])
    names = [c["name"] for c in json.load(open(os.path.join(HERE, "../opt/round5_candidates.json"))) if c["batch"] == b][k - 1::n]
    print(json.dumps([{"id": f"{m}_{d}", "cores": 2, "after": [],
                       "cmd": f"cd /workspace/dentiflow/cfd && DENTIFLOW_APEX_SNAP_UM=1.0 timeout 9000 ../.venv/bin/python opt/round4_screen.py {m} {d} --round round5 --threads 2"}
                      for m in ("strength", "crimp") for d in names], indent=1))
else:
    sys.exit(subprocess.run([sys.executable, os.path.join(HERE, "round4_jobs.py"), *sys.argv[1:]]).returncode)
