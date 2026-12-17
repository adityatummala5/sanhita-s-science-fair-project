#!/usr/bin/env python3
"""Requeue the failed jobs of a running worker_queue.py queue under new ids.

    python3 tools/queue_retry.py QUEUE_DIR [--suffix _r1]

Reads QUEUE_DIR/status.json and every QUEUE_DIR/jobs/*.json, takes each failed job (including those
skipped because a dependency failed), and writes them to QUEUE_DIR/jobs/<suffix>.json with ids + suffix and
their "after" lists pointing at the new ids of requeued jobs (jobs that finished keep their ids). The
running queue picks the file up within 20 s.
"""
import argparse, glob, json, os

ap = argparse.ArgumentParser()
ap.add_argument("qdir")
ap.add_argument("--suffix", default="_r1")
a = ap.parse_args()
st = json.load(open(os.path.join(a.qdir, "status.json")))
jobs = [j for f in sorted(glob.glob(os.path.join(a.qdir, "jobs", "*.json"))) for j in json.load(open(f))]
allids = {j["id"] for j in jobs}
# a failed job that an earlier retry already requeued (its id + "_r...") is not requeued again
failed = [j for j in jobs if j["id"] in st["failed"]
          and not any(i.startswith(j["id"] + "_r") for i in allids)]
ids = {j["id"] for j in failed}
new = [dict(j, id=j["id"] + a.suffix, after=[d + a.suffix if d in ids else d for d in j.get("after", [])]) for j in failed]
tmp = os.path.join(a.qdir, f"retry{a.suffix}.tmp")
json.dump(new, open(tmp, "w"), indent=1)
os.replace(tmp, os.path.join(a.qdir, "jobs", f"zz{a.suffix}.json"))
print(f"requeued {len(new)} jobs: {', '.join(j['id'] for j in new)}")
