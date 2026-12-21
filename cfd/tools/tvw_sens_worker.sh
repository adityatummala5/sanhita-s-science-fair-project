#!/usr/bin/env bash
# TVW120_90 robustness (21 Dec 2026) cloud worker: set up, run tools/tvw_sens_jobs.py, push results as each job ends.
#   bash tvw_sens_worker.sh [NAME]      (as the computer's own user, from a copy on local disk)
# Pushes to blob/tvw-sensitivity-2026-12-21 (rebasing onto any other pushes) after every finished job and once
# at the end, then exits. worker_queue.py exits by itself once every job is done (CLOSED), or after 10 idle
# minutes. Exit 0 only if every job and the final push succeeded.
set -uo pipefail
NAME=${1:-tvw-sens-w1}
BR=blob/tvw-sensitivity-2026-12-21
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
.venv/bin/pip install -q scikit-image >> "$Q/setup.log" 2>&1
.venv/bin/python -c "import manifold3d, skimage, importlib.metadata as m; v=m.version('manifold3d'); assert int(v.split('.')[0]) < 4, v; print('manifold3d', v, 'skimage', skimage.__version__)" >> "$LOG" 2>&1 \
  || { echo "bad python env" >> "$LOG"; exit 4; }
.venv/bin/pip freeze > "$Q/pip_freeze.txt"; docker image inspect opencfd/openfoam-default:2406 --format '{{.Id}}' > "$Q/versions.txt" 2>&1
uname -a >> "$Q/versions.txt"; nproc >> "$Q/versions.txt"; git rev-parse HEAD >> "$Q/versions.txt"
git config user.name "Blobbert"; git config user.email "blobbert@users.noreply.github.com"
.venv/bin/python cfd/tools/tvw_sens_jobs.py > "$Q/tvw.json.tmp" && mv "$Q/tvw.json.tmp" "$Q/jobs/tvw.json" || { echo "job list failed" >> "$LOG"; exit 5; }
touch "$Q/CLOSED"
echo "$(date) queue start nproc=$(nproc)" >> "$LOG"

push() {
  cd "$R/cfd"
  for m in runs/medium-pulsatile/R4_TVW120_90_*/metrics.json; do
    [ -f "$m" ] || continue
    c=$(dirname "$m"); d=$(basename "$c"); o=results/3_lad_waveform/round4_flow_cases/medium/$d
    mkdir -p "$o"; cp "$m" "$o/metrics.json"
    [ -f "$c/mesh.json" ] && cp "$c/mesh.json" "$o/"
    grep -h "^ExecutionTime" "$c/log.pimpleFoam" 2>/dev/null | tail -1 > "$o/solver_time.txt" || true
    for png in "$c"/*.png; do [ -f "$png" ] && cp "$png" "$o/"; done
    [ -f "geometry_out/$d.json" ] && cp "geometry_out/$d.json" "$o/geometry.json"
  done
  L=results/3_lad_waveform/sensitivity/logs_tvw/$NAME
  mkdir -p "$L"
  cp "$Q/status.json" "$Q/queue.log" "$Q/pip_freeze.txt" "$Q/versions.txt" "$L/" 2>/dev/null || true
  for f in "$Q"/logs/*.log; do [ -f "$f" ] && tail -c 6000 "$f" > "$L/$(basename "$f")"; done
  find results/3_lad_waveform/sensitivity \( -name frames.npz -o -name '*.gif' \) -delete 2>/dev/null
  git add -f -- "$L" results/3_lad_waveform/round4_flow_cases/medium 2>/dev/null
  for p in results/3_lad_waveform/sensitivity/*/R4_TVW120_90_*; do [ -e "$p" ] && git add -f -- "$p"; done
  git commit -qm "TVW120_90 robustness results ($NAME, $1)" || { echo "nothing to commit"; return 0; }
  for i in 1 2 3 4 5 6; do
    git pull -q --rebase --autostash origin "$BR" 2>/dev/null || git rebase --abort 2>/dev/null
    git push -q origin "HEAD:refs/heads/$BR" && { echo "PUSH_OK $1"; return 0; }
    echo "push failed, retry $i"; sleep $((10 + RANDOM % 20))
  done
  echo "PUSH_FAILED $1"; return 1
}

.venv/bin/python cfd/tools/worker_queue.py "$Q" --cores "$(nproc)" >> "$Q/queue.log" 2>&1 &
QP=$!
seen=0
while kill -0 "$QP" 2>/dev/null; do
  sleep 60
  n=$(grep -cE " (done|FAILED) " "$Q/queue.log" 2>/dev/null); n=${n:-0}
  if [ "$n" != "$seen" ]; then seen=$n; push "after $n jobs" >> "$Q/push.log" 2>&1; fi
done
wait "$QP"; RC=$?
push "final" >> "$Q/push.log" 2>&1 || RC=$((RC + 10))
tail -1 "$Q/push.log" | grep -qE "PUSH_OK|nothing to commit" || RC=$((RC + 10))
echo "$(date) worker end rc=$RC" >> "$LOG"
tail -40 "$Q/queue.log"; tail -3 "$Q/push.log"
echo "WORKER_END rc=$RC"
exit $RC
