#!/usr/bin/env bash
# Structural closeout (16 Dec 2026): copy finished results into the repo and push them to the
# closeout branch. Safe to run from several jobs at once (flock). Run from anywhere.
#   bash opt/closeout_push.sh WORKER LABEL
set -uo pipefail
WORKER=$1; LABEL=$2
REPO=/workspace/dentiflow; BR=blob/structural-closeout-2026-12-16
exec 9>/tmp/closeout_push.lock; flock 9
cd "$REPO" || exit 5
RM=cfd/results/4_structural/ring_mesh_check; FT=cfd/results/4_structural/fatigue_tolerance
mkdir -p "$RM" "$FT" "cfd/opt/results/round3/logs/$WORKER"
for f in /workspace/ring_runs/*/ring/ring.json; do [ -f "$f" ] && cp "$f" "$RM/ring_$(basename "$(dirname "$(dirname "$f")")").json"; done
for f in /workspace/ring_runs/*/unit/unit.json; do [ -f "$f" ] && cp "$f" "$RM/unit_$(basename "$(dirname "$(dirname "$f")")").json"; done
if ls /workspace/fat/*/*/fatigue.json >/dev/null 2>&1; then   # safety factors need nodes.npz, so summarize here
  (cd cfd && "$REPO/.venv/bin/python" strength/summarize_fatigue.py --runs /workspace/fat --se 207 --su 1449 --out "../$FT" > /tmp/sumfat.log 2>&1) || tail -3 /tmp/sumfat.log
fi
cp /workspace/joblogs/status.txt "cfd/opt/results/round3/logs/$WORKER/" 2>/dev/null
for f in /workspace/joblogs/*.log /workspace/optlogs/*.log; do [ -f "$f" ] && tail -c 4000 "$f" > "cfd/opt/results/round3/logs/$WORKER/$(basename "$f")"; done
for d in "$RM" "$FT" "cfd/opt/results/round3/logs/$WORKER" cfd/opt/results/round3/screen cfd/opt/results/round3/crimp cfd/opt/results/round3/full \
         cfd/results/3_lad_waveform/fixed_model_medium/O3t_s38; do
  [ -e "$d" ] && git add -f "$d"
done
git -c user.name=Blobbert -c user.email=blobbert@users.noreply.github.com commit -q -m "Closeout results from $WORKER: $LABEL" || { echo "nothing to commit"; exit 0; }
for i in 1 2 3 4 5 6; do
  git fetch -q origin "$BR" && git rebase -q --autostash "origin/$BR" && git push -q origin "HEAD:$BR" && { echo "PUSHED $LABEL"; exit 0; }
  git rebase --abort 2>/dev/null; sleep $((10 * i))
done
echo "PUSH_FAILED $LABEL"; exit 1
