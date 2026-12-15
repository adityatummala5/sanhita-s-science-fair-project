#!/usr/bin/env python3
"""Run shell commands from a file (one per line) P at a time, each logging to
/workspace/joblogs/<n>.log; append "<rc> <command>" to /workspace/joblogs/status.txt.
Exit 1 if any command failed."""
import subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

jobs = [l.strip() for l in open(sys.argv[1]) if l.strip() and not l.startswith("#")]
P = int(sys.argv[2]) if len(sys.argv) > 2 else 8


def run(i_cmd):
    i, cmd = i_cmd
    t = time.time()
    with open(f"/workspace/joblogs/{i:02d}.log", "w") as f:
        f.write(f"# {cmd}\n"); f.flush()
        rc = subprocess.run(cmd, shell=True, stdout=f, stderr=subprocess.STDOUT).returncode
    line = f"{rc} {(time.time() - t) / 60:.1f}min {cmd}"
    with open("/workspace/joblogs/status.txt", "a") as f:
        f.write(line + "\n")
    print(line, flush=True)
    return rc


with ThreadPoolExecutor(P) as ex:
    rcs = list(ex.map(run, enumerate(jobs)))
sys.exit(1 if any(rcs) else 0)
