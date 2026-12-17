#!/usr/bin/env python3
"""Run a queue of jobs on one cloud worker, packing them onto its cores.

    python3 tools/worker_queue.py QUEUE_DIR --cores 32

Jobs come from QUEUE_DIR/jobs/*.json (each file a list of jobs), re-read every 20 s, so more jobs
can be added while the queue runs (write the file elsewhere and move it in). A job is
    {"id": "bare_med", "cores": 8, "cmd": "cd cfd && ...", "after": ["other_id"], "threads_ok": false}
It starts when every job in "after" finished successfully and enough cores are free, in file order
(file names sorted, then list order). A job whose dependency failed is marked failed without running.
"threads_ok": a 1-core platelet seed may take idle cores as k-d tree threads once nothing else waits
(DENTIFLOW_KDTREE_WORKERS), so the tail of the queue finishes sooner; results are unchanged.

QUEUE_DIR/cancel/<id> kills that job (its process group). QUEUE_DIR/CLOSED tells the queue that no
more jobs will come: it exits once every job has finished, 0 if all succeeded, 1 otherwise. Without
CLOSED it still exits after --idle-exit seconds (default 600) with nothing running or pending, so a
forgotten CLOSED file can never keep a finished worker awake (on 14-15 Dec 2026 it kept three workers
idle for 1 to 3.5 h each).
State goes to QUEUE_DIR/status.json and each job's output to QUEUE_DIR/logs/<id>.log.
"""
import argparse, glob, json, os, signal, subprocess, sys, time


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("qdir")
    ap.add_argument("--cores", type=int, default=os.cpu_count())
    ap.add_argument("--idle-exit", type=float, default=600.0, help="exit after this many idle seconds")
    a = ap.parse_args()
    idle_since = None
    q = os.path.abspath(a.qdir)
    for d in ("jobs", "logs", "cancel"):
        os.makedirs(os.path.join(q, d), exist_ok=True)
    jobs, order = {}, []
    running = {}            # id -> (Popen, cores, t0)
    done, failed = {}, {}
    while True:
        for f in sorted(glob.glob(os.path.join(q, "jobs", "*.json"))):
            try:
                lst = json.load(open(f))
            except Exception as e:          # half-written file: try again next round
                print(f"cannot read {f}: {e}", flush=True)
                continue
            for j in lst:
                if j["id"] not in jobs:
                    jobs[j["id"]] = j
                    order.append(j["id"])
        for c in glob.glob(os.path.join(q, "cancel", "*")):
            cid = os.path.basename(c)
            if cid in running:
                os.killpg(running[cid][0].pid, signal.SIGTERM)
                print(f"cancelled {cid}", flush=True)
            elif cid in jobs and cid not in done and cid not in failed:
                failed[cid] = "cancelled"
            os.remove(c)
        for jid, (p, n, t0) in list(running.items()):
            rc = p.poll()
            if rc is None:
                continue
            del running[jid]
            mins = round((time.time() - t0) / 60, 1)
            (done if rc == 0 else failed)[jid] = {"rc": rc, "minutes": mins}
            print(f"{time.strftime('%H:%M:%S')} {'done' if rc == 0 else 'FAILED'} {jid} rc={rc} {mins} min", flush=True)
        pending = [i for i in order if i not in done and i not in failed and i not in running]
        for jid in pending:
            if any(d in failed for d in jobs[jid].get("after", [])):
                failed[jid] = "dependency failed"
                print(f"skip {jid}: dependency failed", flush=True)
        pending = [i for i in pending if i not in failed]
        free = a.cores - sum(n for _, n, _ in running.values())
        ready = [i for i in pending if all(d in done for d in jobs[i].get("after", []))]
        for k, jid in enumerate(ready):
            j = jobs[jid]
            n = int(j.get("cores", 1))
            if n > free:
                continue
            env = dict(os.environ)
            if j.get("threads_ok"):
                # nothing else waiting: share the idle cores among the ready seeds
                # jobs still blocked by dependencies (16 Dec 2026: this used to count the other ready seeds
                # too, so every seed but the last started on 1 thread and ran ~2.5x slower)
                waiting = len(pending) - len(ready)
                rest = len(ready) - k
                if waiting == 0:
                    n = max(1, min(8, free // max(rest, 1)))
                env["DENTIFLOW_KDTREE_WORKERS"] = str(n)
            log = open(os.path.join(q, "logs", f"{jid}.log"), "w")
            p = subprocess.Popen(["bash", "-c", j["cmd"]], stdout=log, stderr=subprocess.STDOUT, env=env,
                                 start_new_session=True)
            running[jid] = (p, n, time.time())
            free -= n
            print(f"{time.strftime('%H:%M:%S')} start {jid} on {n} cores", flush=True)
        st = {"time": time.strftime("%Y-%m-%d %H:%M:%S"), "running": {k: v[1] for k, v in running.items()},
              "pending": [i for i in order if i not in done and i not in failed and i not in running],
              "done": done, "failed": failed}
        tmp = os.path.join(q, "status.json.tmp")
        json.dump(st, open(tmp, "w"), indent=1)
        os.replace(tmp, os.path.join(q, "status.json"))
        idle = not running and not st["pending"]
        idle_since = (idle_since or time.time()) if idle else None
        if idle and (os.path.exists(os.path.join(q, "CLOSED")) or time.time() - idle_since >= a.idle_exit):
            print(f"queue finished: {len(done)} done, {len(failed)} failed", flush=True)
            sys.exit(1 if failed else 0)
        time.sleep(20)


if __name__ == "__main__":
    main()
