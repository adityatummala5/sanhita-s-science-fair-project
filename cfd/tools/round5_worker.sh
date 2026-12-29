#!/usr/bin/env bash
# Round 5 (26 Dec 2026) cloud worker: set up, run one job set, push results as each job ends.
#   bash round4_worker.sh NAME JOBSET [ARGS...]      e.g. r4-screen-a screen-a | r4-vw116 full R4_VW116_90 10
# Run as the computer's own user from a copy on local disk. Pushes to blob/round5-optimizer-2026-12-26
# (rebasing onto other workers' pushes) after every finished job and once at the end, then exits.
# worker_queue.py exits by itself once every job is done (CLOSED), or after 10 idle minutes.
# Exit 0 only if every job and the final push succeeded.
set -uo pipefail
NAME=$1; shift
BR=blob/round5-optimizer-2026-12-26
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
.venv/bin/pip freeze > "$Q/pip_freeze.txt"; ccx -v 2>/dev/null | head -2 > "$Q/versions.txt"; docker image inspect opencfd/openfoam-default:2406 --format '{{.Id}}' >> "$Q/versions.txt" 2>&1
uname -a >> "$Q/versions.txt"; nproc >> "$Q/versions.txt"; git rev-parse HEAD >> "$Q/versions.txt"
git config user.name "Blobbert"; git config user.email "blobbert@users.noreply.github.com"
# register the round 4 candidates in config/experiment.json (never committed; opt/round5_candidates.json is the record)
.venv/bin/python -c "import sys, json; sys.path.insert(0, 'cfd/opt'); import designs as dz; dz.add_to_config([c['entry'] for c in json.load(open('cfd/opt/round5_candidates.json'))])"
.venv/bin/python cfd/tools/round5_jobs.py "$@" > "$Q/r5.json.tmp" && mv "$Q/r5.json.tmp" "$Q/jobs/r5.json" || { echo "job list failed" >> "$LOG"; exit 5; }
touch "$Q/CLOSED"
echo "$(date) queue start nproc=$(nproc) jobs=$*" >> "$LOG"

push() {
  cd "$R/cfd"
  OUT=results/3_lad_waveform/round5_flow_cases/medium
  for m in runs/medium-pulsatile/R5*/metrics.json; do
    [ -f "$m" ] || continue
    c=$(dirname "$m"); d=$(basename "$c")
    mkdir -p "$OUT/$d"
    cp "$m" "$OUT/$d/metrics.json"
    [ -f "$c/mesh.json" ] && cp "$c/mesh.json" "$OUT/$d/"
    grep -h "^ExecutionTime" "$c/log.pimpleFoam" 2>/dev/null | tail -1 > "$OUT/$d/solver_time.txt" || true
    for png in "$c"/*.png; do [ -f "$png" ] && cp "$png" "$OUT/$d/"; done
    [ -f "geometry_out/$d.json" ] && cp "geometry_out/$d.json" "$OUT/$d/geometry.json"
  done
  for mesh in coarse fine5; do
    for m in runs/$mesh-pulsatile/R5*/metrics.json; do
      [ -f "$m" ] || continue
      c=$(dirname "$m"); d=$(basename "$c"); o=results/3_lad_waveform/round5_flow_cases/$mesh/$d
      mkdir -p "$o"; cp "$m" "$o/"; [ -f "$c/mesh.json" ] && cp "$c/mesh.json" "$o/"
      grep -h "^ExecutionTime" "$c/log.pimpleFoam" 2>/dev/null | tail -1 > "$o/solver_time.txt" || true
      for png in "$c"/*.png; do [ -f "$png" ] && cp "$png" "$o/"; done
    done
  done
  for kind in ring fat; do                     # whole-ring and fatigue results: the small json files only
    [ -d /workspace/${kind}_runs ] || continue
    dest=results/4_structural/$([ $kind = ring ] && echo ring_round5 || echo fatigue_round5)
    (cd /workspace/${kind}_runs && find . -name "*.json" -size -2M) | while read f; do mkdir -p "$dest/$(dirname "$f")"; cp "/workspace/${kind}_runs/$f" "$dest/$f"; done
  done
  L=opt/results/round5/logs/$NAME
  mkdir -p "$L"
  cp "$Q/status.json" "$Q/queue.log" "$Q/pip_freeze.txt" "$Q/versions.txt" "$L/" 2>/dev/null || true
  for f in "$Q"/logs/*.log; do [ -f "$f" ] && tail -c 6000 "$f" > "$L/$(basename "$f")"; done
  find results/3_lad_waveform/fixed_model_medium results/3_lad_waveform/mesh_convergence \( -name frames.npz -o -name '*.gif' \) -delete 2>/dev/null
  git add -f -- opt/results/round5 2>/dev/null
  for p in results/3_lad_waveform/fixed_model_medium/R5* "$OUT" results/3_lad_waveform/round5_flow_cases \
           results/3_lad_waveform/mesh_convergence/platelets/coarse/R5* results/3_lad_waveform/mesh_convergence/platelets/fine5/R5* \
           results/4_structural/ring_round5 results/4_structural/fatigue_round5; do [ -e "$p" ] && git add -f -- "$p"; done
  git commit -qm "Round 5 results ($NAME, $1)" || { echo "nothing to commit"; return 0; }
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
