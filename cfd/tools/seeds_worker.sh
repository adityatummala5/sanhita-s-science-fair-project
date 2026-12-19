#!/usr/bin/env bash
# Extra-seeds (18 Dec 2026) cloud worker for one design: set up, write the closed job queue, run it,
# and push results to blob/seeds-tmp-NAME after every job that ends.
#   bash cfd/tools/seeds_worker.sh NAME DESIGN
# Exits when the last job ends (the queue is closed before it starts); nonzero if a job or the push failed.
set -uo pipefail
NAME=$1; D=$2
R=/workspace/dentiflow
Q=/workspace/q
export PUSH_PREFIX=blob/seeds-tmp COMMIT_MSG="Extra seeds (fine5 6-15, coarse 6-10)"
cd "$R"
mkdir -p "$Q/jobs"
.venv/bin/python cfd/tools/seeds_jobs.py "$D" > "$Q/jobs.tmp" && mv "$Q/jobs.tmp" "$Q/jobs/00.json"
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
tail -20 "$Q/queue.log"; tail -3 "$Q/push.log"
exit $RC
