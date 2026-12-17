#!/usr/bin/env bash
# Run A (fine5 GCI, 16 Dec 2026) cloud worker: run the job queue in /workspace/q and push the results to
# blob/gci-tmp-NAME after every job that ends, so nothing waits for the whole queue.
#   bash cfd/tools/gci_worker.sh NAME
# The queue is closed (all jobs are written before the start), so worker_queue.py exits as soon as the last
# job ends. Exits nonzero if any job or the final push failed.
set -uo pipefail
NAME=$1
R=/workspace/dentiflow
Q=/workspace/q
export PUSH_PREFIX=blob/gci-tmp COMMIT_MSG="Run A (fine5 GCI) results"
cd "$R"
touch "$Q/CLOSED"
.venv/bin/python cfd/tools/worker_queue.py "$Q" --cores "$(nproc)" >> "$Q/queue.log" 2>&1 &
QP=$!
last=0
while kill -0 "$QP" 2>/dev/null; do
  sleep 60
  n=$(grep -c -E " (done|FAILED) " "$Q/queue.log" || true)
  if [ "$n" != "$last" ]; then
    bash cfd/tools/s12_push.sh "$NAME" >> "$Q/push.log" 2>&1
    last=$n
  fi
done
wait "$QP"
RC=$?
bash cfd/tools/s12_push.sh "$NAME" >> "$Q/push.log" 2>&1 || RC=$((RC + 10))
tail -8 "$Q/queue.log"; tail -3 "$Q/push.log"
exit $RC
