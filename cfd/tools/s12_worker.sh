#!/usr/bin/env bash
# Step-1 (s12) cloud worker: run the job queue in /workspace/q, then save the results to git.
#   bash cfd/tools/s12_worker.sh NAME
# Jobs are in /workspace/q/jobs/*.json (see worker_queue.py). Exits nonzero if any job or the push failed.
set -uo pipefail
NAME=$1
R=/workspace/dentiflow
Q=/workspace/q
cd "$R"
.venv/bin/python cfd/tools/worker_queue.py "$Q" --cores "$(nproc)" >> "$Q/queue.log" 2>&1
RC=$?
bash cfd/tools/s12_push.sh "$NAME" >> "$Q/push.log" 2>&1 || RC=$((RC + 10))
tail -5 "$Q/queue.log"; tail -3 "$Q/push.log"
exit $RC
