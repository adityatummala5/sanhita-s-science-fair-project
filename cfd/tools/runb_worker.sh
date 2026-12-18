#!/usr/bin/env bash
# Run B (16 Dec 2026) cloud worker: set up, run the O3b_02 robustness queue, push results as each job ends.
#   bash runb_worker.sh [NAME] [all|rest|variants]   (as the computer's own user, from a copy on local disk)
# Pushes to blob/o3b02-sensitivity-2026-12-16 after every finished job and once at the end.
# Exits 0 only if every job and the final push succeeded. worker_queue.py exits on its own when done.
set -uo pipefail
NAME=${1:-runb-w1}
SET=${2:-all}
BR=blob/o3b02-sensitivity-2026-12-16
R=/workspace/dentiflow
Q=/workspace/q
mkdir -p "$Q/jobs" "$Q/logs"
LOG=$Q/worker.log
echo "$(date) setup start" >> "$LOG"
curl -fsSL "https://raw.githubusercontent.com/adityatummala5/sanhita-s-science-fair-project/$BR/cfd/tools/cloud_setup.sh" -o /tmp/cloud_setup.sh \
  || { echo "cannot fetch setup script" >> "$LOG"; exit 2; }
bash /tmp/cloud_setup.sh "$BR" "$R" >> "$Q/setup.log" 2>&1
grep -q SETUP_OK "$Q/setup.log" || { echo "setup failed" >> "$LOG"; tail -20 "$Q/setup.log"; exit 3; }
cd "$R"
.venv/bin/python -c "import manifold3d, importlib.metadata as m; v=m.version('manifold3d'); assert int(v.split('.')[0]) < 4, v; print('manifold3d', v)" >> "$LOG" 2>&1 \
  || { echo "manifold3d >= 4" >> "$LOG"; exit 4; }
git config user.name "Blobbert"; git config user.email "blobbert@users.noreply.github.com"
.venv/bin/python cfd/tools/runb_jobs.py "$SET" > "$Q/runb.json.tmp" && mv "$Q/runb.json.tmp" "$Q/jobs/runb.json"
touch "$Q/CLOSED"
echo "$(date) queue start nproc=$(nproc)" >> "$LOG"

push() {
  cd "$R/cfd"
  OUT=results/3_lad_waveform/s12_flow_cases
  for m in runs/medium-pulsatile/O3b_02*/metrics.json; do
    [ -f "$m" ] || continue
    c=$(dirname "$m"); d=$(basename "$c")
    mkdir -p "$OUT/medium/$d"
    cp "$m" "$OUT/medium/$d/metrics.json"
    [ -f "$c/mesh.json" ] && cp "$c/mesh.json" "$OUT/medium/$d/"
    grep -h "^ExecutionTime" "$c/log.pimpleFoam" 2>/dev/null | tail -1 > "$OUT/medium/$d/solver_time.txt" || true
    for png in "$c"/*.png; do [ -f "$png" ] && cp "$png" "$OUT/medium/$d/"; done
    [ -f "geometry_out/$d.json" ] && cp "geometry_out/$d.json" "$OUT/medium/$d/geometry.json"
  done
  mkdir -p "$OUT/queue_logs/$NAME"
  cp "$Q/status.json" "$Q/queue.log" "$OUT/queue_logs/$NAME/" 2>/dev/null || true
  find results/3_lad_waveform/fixed_model_medium/O3b_02 results/3_lad_waveform/sensitivity \( -name frames.npz -o -name '*.gif' \) -delete 2>/dev/null
  git add -f -- results/3_lad_waveform/fixed_model_medium/O3b_02 results/3_lad_waveform/sensitivity "$OUT" 2>/dev/null
  git commit -qm "Run B: O3b_02 robustness results ($NAME, $1)" || { echo "nothing to commit"; return 0; }
  for i in 1 2 3 4 5; do
    git pull -q --rebase origin "$BR" 2>/dev/null
    git push -q origin "HEAD:refs/heads/$BR" && { echo "PUSH_OK $1"; return 0; }
    echo "push failed, retry $i"; sleep 20
  done
  echo "PUSH_FAILED $1"; return 1
}

.venv/bin/python cfd/tools/worker_queue.py "$Q" --cores "$(nproc)" >> "$Q/queue.log" 2>&1 &
QP=$!
seen=0
while kill -0 "$QP" 2>/dev/null; do
  sleep 120
  n=$(grep -cE " (done|FAILED) " "$Q/queue.log" 2>/dev/null); n=${n:-0}
  if [ "$n" != "$seen" ]; then seen=$n; push "after $n jobs" >> "$Q/push.log" 2>&1; fi
done
wait "$QP"; RC=$?
push "final" >> "$Q/push.log" 2>&1 || RC=$((RC + 10))
tail -1 "$Q/push.log" | grep -q PUSH_OK || grep -q "nothing to commit" <(tail -1 "$Q/push.log") || RC=$((RC + 10))
echo "$(date) worker end rc=$RC" >> "$LOG"
tail -30 "$Q/queue.log"; tail -3 "$Q/push.log"
exit $RC
