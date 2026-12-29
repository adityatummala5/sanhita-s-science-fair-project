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
elif sys.argv[1] in ("tolerance", "ring-fatigue"):
    # R5_203 checks with round 4's settings (references: results/4_structural/*_round4, round4 tolerance)
    run = "cd /workspace/dentiflow/cfd && DENTIFLOW_APEX_SNAP_UM=1.0 "
    if sys.argv[1] == "tolerance":
        names = [c["name"] for c in json.load(open(os.path.join(HERE, "../opt/round5_candidates.json"))) if c["batch"] == "tol"]
        jobs = [{"id": f"{m}_{d}", "cores": 2, "after": [],
                 "cmd": run + f"CCX_TIMEOUT_S=14400 timeout 30000 ../.venv/bin/python opt/round4_screen.py {m} {d} --round round5 --threads 2"}
                for m in ("strength", "crimp") for d in names]
    else:
        d = sys.argv[2] if len(sys.argv) > 2 else "R5_203"
        jobs = [{"id": f"ring_{d}", "cores": 4, "after": [],
                 "cmd": run + f"CCX_TIMEOUT_S=36000 timeout 40000 ../.venv/bin/python strength/ring_fea.py --design {d} --h 0.04 --nz 2 --threads 4 --out /workspace/ring_runs"},
                {"id": f"fatigue_{d}", "cores": 2, "after": [],
                 "cmd": run + f"CCX_TIMEOUT_S=14400 timeout 16000 ../.venv/bin/python strength/fatigue.py --design {d} --mode vessel --threads 2 --out /workspace/fat_runs"}]
    print(json.dumps(jobs, indent=1))
elif sys.argv[1] == "full+":
    # full run of one design (round4_jobs.py full) with its crown and crimp tests on the spare cores
    d = sys.argv[2]
    jobs = json.loads(subprocess.run([sys.executable, os.path.join(HERE, "round4_jobs.py"), "full", d, *sys.argv[3:]], capture_output=True, text=True, check=True).stdout)
    jobs += [{"id": f"{m}_{d}", "cores": 4, "after": [],
              "cmd": f"cd /workspace/dentiflow/cfd && [ -f opt/results/round5/{m}/{d}.json ] || DENTIFLOW_APEX_SNAP_UM=1.0 timeout 9000 ../.venv/bin/python opt/round4_screen.py {m} {d} --round round5 --threads 4"}
             for m in ("strength", "crimp")]
    print(json.dumps(jobs, indent=1))
elif sys.argv[1] == "denticle-strength":
    # denticle-shaped struts and the smooth strut they are carved from, on a finer strength mesh that
    # resolves the grooves (h 10 um, 4 layers), with bare on the same mesh as the reference
    jobs = []
    for d in ("bare", "R4_TVW120_90", "R5D_groove", "R5D_scale", "R5D_both"):
        for m, cmd in (("strength", f"strength/crown_fea.py --design {d} --h 0.010 --nz 4 --threads 4 --out /workspace/fine/strength"),
                       ("crimp", f"strength/crimp_expand.py --design {d} --h 0.010 --nz 4 --threads 4 --out /workspace/fine/crimp")):
            src = f"/workspace/fine/strength/{d}_h0.01_nz4/result.json" if m == "strength" else f"/workspace/fine/crimp/{d}/crimp_expand.json"
            out = f"opt/results/round5/{m}_h10"
            jobs.append({"id": f"{m}_{d}", "cores": 3, "after": [],
                         "cmd": f"cd /workspace/dentiflow/cfd && mkdir -p {out} && DENTIFLOW_APEX_SNAP_UM=1.0 CCX_TIMEOUT_S=21600 timeout 25000 "
                                f"../.venv/bin/python {cmd} && cp {src} {out}/{d}.json"})
    print(json.dumps(jobs, indent=1))
else:
    sys.exit(subprocess.run([sys.executable, os.path.join(HERE, "round4_jobs.py"), *sys.argv[1:]]).returncode)
