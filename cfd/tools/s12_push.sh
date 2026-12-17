#!/usr/bin/env bash
# Collect the step-1 (s12) results on a cloud worker and push them to blob/s12-tmp-NAME
# (PUSH_PREFIX replaces blob/s12-tmp, e.g. blob/gci-tmp for Run A).
#   bash cfd/tools/s12_push.sh NAME
# Flow metrics of every solved case go to results/3_lad_waveform/s12_flow_cases/<preset>/<design>/.
# Only small files are committed: no OpenFOAM fields, frames.npz or GIFs.
set -uo pipefail
NAME=$1
R=/workspace/dentiflow
cd "$R/cfd"
OUT=results/3_lad_waveform/s12_flow_cases
for m in runs/*-pulsatile*/*/mesh.json; do        # every meshed case; metrics once it is solved
  [ -f "$m" ] || continue
  c=$(dirname "$m"); d=$(basename "$c"); preset=$(basename "$(dirname "$c")"); preset=${preset%-pulsatile}
  preset=${preset/-pulsatile-/_}          # runs/medium-pulsatile-c1map -> medium_c1map
  mkdir -p "$OUT/$preset/$d"
  cp "$m" "$OUT/$preset/$d/mesh.json"
  [ -f "$c/metrics.json" ] && cp "$c/metrics.json" "$OUT/$preset/$d/metrics.json"
  grep -h "^ExecutionTime" "$c/log.pimpleFoam" 2>/dev/null | tail -1 > "$OUT/$preset/$d/solver_time.txt" || true
  for png in "$c"/*.png; do [ -f "$png" ] && cp "$png" "$OUT/$preset/$d/"; done
  [ -f "geometry_out/$d.json" ] && cp "geometry_out/$d.json" "$OUT/$preset/$d/geometry.json"
done
find results/3_lad_waveform/fixed_model_medium results/3_lad_waveform/mesh_convergence \
     results/3_lad_waveform/sensitivity -name frames.npz -delete -o -name '*.gif' -delete 2>/dev/null
mkdir -p "$OUT/queue_logs/$NAME"
cp /workspace/q/status.json "$OUT/queue_logs/$NAME/" 2>/dev/null || true
cp /workspace/q/queue.log "$OUT/queue_logs/$NAME/" 2>/dev/null || true
git config user.name >/dev/null || git config user.name "Blobbert"
git config user.email >/dev/null || git config user.email "blobbert@users.noreply.github.com"
git add -f -- $(ls -d results/3_lad_waveform/fixed_model_medium results/3_lad_waveform/mesh_convergence \
     results/3_lad_waveform/sensitivity "$OUT" 2>/dev/null)
git commit -qm "${COMMIT_MSG:-s12 step 1 results} from worker $NAME" || echo "nothing to commit"
for i in 1 2 3 4 5; do
  git push -q origin "HEAD:refs/heads/${PUSH_PREFIX:-blob/s12-tmp}-$NAME" && { echo PUSH_OK; exit 0; }
  echo "push failed, retry $i"; sleep 20
done
echo PUSH_FAILED; exit 1
