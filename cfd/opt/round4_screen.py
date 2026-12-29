#!/usr/bin/env python3
"""Round 4 strength screen for one design: the standard crown test (h 0.015 mm, 3 layers) or the
crimp test (crimp 3.2 -> 1.1 mm, expand to 3.4 mm, release), result copied to
opt/results/round4/<strength|crimp>/NAME.json. Run from cfd/.

    python3 opt/round4_screen.py strength NAME --threads 2
    python3 opt/round4_screen.py crimp NAME --threads 2

Round 4 designs come from opt/round4_candidates.json (added to config/experiment.json first);
bare, R2_big_round and O3b_02 run as references with the same code and settings.
CCX_TIMEOUT_S defaults to 5400 s (crown) and 7200 s (crimp), so a hung CalculiX run cannot keep
a worker busy.
"""
import argparse, glob, json, os, shutil, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__)); CFD = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import designs as dz

dz_entries = {}
for f in sorted(glob.glob(os.path.join(HERE, "round*_candidates.json"))):
    for c in json.load(open(f)):
        if "entry" in c:
            dz_entries.setdefault(c["name"], c["entry"])   # first round that lists a name wins, as in evaluate.py
dz.add_to_config(list(dz_entries.values()))

ap = argparse.ArgumentParser()
ap.add_argument("mode", choices=["strength", "crimp"]); ap.add_argument("name")
ap.add_argument("--round", default="round4"); ap.add_argument("--threads", type=int, default=2); ap.add_argument("--work", default="/workspace/r4work")
a = ap.parse_args()
out = os.path.join(HERE, "results", a.round, a.mode); os.makedirs(out, exist_ok=True)
os.makedirs(a.work, exist_ok=True)
t0 = time.time()
if a.mode == "strength":
    os.environ.setdefault("CCX_TIMEOUT_S", "5400")
    cmd = [sys.executable, "strength/crown_fea.py", "--design", a.name, "--h", "0.015", "--nz", "3",
           "--threads", str(a.threads), "--out", os.path.join(a.work, "strength")]
    src = os.path.join(a.work, "strength", f"{a.name}_h0.015_nz3", "result.json")
else:
    os.environ.setdefault("CCX_TIMEOUT_S", "7200")
    cmd = [sys.executable, "strength/crimp_expand.py", "--design", a.name, "--threads", str(a.threads),
           "--out", os.path.join(a.work, "crimp")]
    src = os.path.join(a.work, "crimp", a.name, "crimp_expand.json")
print(" ".join(cmd), flush=True)
r = subprocess.run(cmd, cwd=CFD)
if r.returncode:
    sys.exit(r.returncode)
res = json.load(open(src))
res["screen_wall_min"] = (time.time() - t0) / 60
res["threads"] = a.threads
res["ccx_timeout_s"] = float(os.environ["CCX_TIMEOUT_S"])
json.dump(res, open(os.path.join(out, f"{a.name}.json"), "w"), indent=1)
print("RESULT", json.dumps({k: v for k, v in res.items() if k != "crush_curve"}))
