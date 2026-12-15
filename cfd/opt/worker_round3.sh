#!/usr/bin/env bash
# Round 3 cloud worker: run a job list in parallel, save the small results to a temporary branch.
#   bash opt/worker_round3.sh WORKER_NAME JOBS_BASE64 [PARALLEL]
# Run after cloud_setup.sh, from anywhere. JOBS_BASE64 is a base64 list of shell commands, one per
# line, run from cfd/ with the venv active. Exits nonzero if any job failed.
set -uo pipefail
NAME=$1; JOBS=$2; P=${3:-8}
REPO=/workspace/dentiflow
cd "$REPO/cfd" || exit 5
source "$REPO/.venv/bin/activate"
mkdir -p /workspace/optlogs /workspace/joblogs
echo "$JOBS" | base64 -d > /workspace/jobs.txt
python3 opt/run_jobs.py /workspace/jobs.txt "$P"
STATUS=$?
cd "$REPO"
git checkout -q -B "blob/s12-tmp-$NAME"
for d in cfd/opt/results/round3 cfd/results/3_lad_waveform/fixed_model_medium; do   # one path per add: a missing one fails the whole add
  [ -e "$d" ] && git add -f "$d"
done
git status --short | head -50
mkdir -p "cfd/opt/results/round3/logs/$NAME"
cp /workspace/joblogs/status.txt "cfd/opt/results/round3/logs/$NAME/" 2>/dev/null
for f in /workspace/joblogs/*.log; do tail -c 4000 "$f" > "cfd/opt/results/round3/logs/$NAME/$(basename "$f")"; done
git add -f "cfd/opt/results/round3/logs/$NAME"
git -c user.name=Blobbert -c user.email=blobbert@users.noreply.github.com commit -q -m "Round 3 results from worker $NAME" || true
for i in 1 2 3; do git push -q origin "blob/s12-tmp-$NAME" && { echo PUSHED; break; }; sleep 10; done
tar czf /workspace/results_$NAME.tgz cfd/opt/results/round3 cfd/results/3_lad_waveform/fixed_model_medium 2>/dev/null
echo "WORKER_DONE status=$STATUS"
exit $STATUS
