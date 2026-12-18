#!/usr/bin/env bash
# Structural closeout cloud worker (16 Dec 2026): set up, run a job list P at a time, push each
# job's results as it finishes, exit when all are done.
#   bash worker_closeout.sh WORKER JOBFILE P      (JOBFILE relative to cfd/, e.g. opt/jobs_closeout_ring.txt)
set -uo pipefail
WORKER=$1; JOBFILE=$2; P=${3:-4}
BR=blob/structural-closeout-2026-12-16; REPO=/workspace/dentiflow
mkdir -p /workspace/optlogs /workspace/joblogs
if [ ! -f /workspace/setup_ok ]; then
  curl -fsSL "https://raw.githubusercontent.com/adityatummala5/sanhita-s-science-fair-project/$BR/cfd/tools/cloud_setup.sh" -o /tmp/cloud_setup.sh || exit 2
  bash /tmp/cloud_setup.sh "$BR" "$REPO" 2>&1 | tail -5
  grep -q . "$REPO/.venv/bin/python" 2>/dev/null && touch /workspace/setup_ok || { echo SETUP_FAILED; exit 3; }
fi
cd "$REPO" && git fetch -q origin "$BR" && git checkout -qf -B "$BR" FETCH_HEAD
cd "$REPO/cfd" && source "$REPO/.venv/bin/activate"
python3 -c "import manifold3d, gmsh; print('manifold3d', manifold3d.__version__ if hasattr(manifold3d,'__version__') else '?')"
pip list 2>/dev/null | grep -i manifold
# wrap each job so its results are pushed the moment it ends, keeping the job's exit code
awk -v W="$WORKER" 'NF && $0 !~ /^#/ {n++; printf "%s; rc=$?; bash opt/closeout_push.sh %s job%02d_rc$rc; exit $rc\n", $0, W, n}' "$JOBFILE" > /workspace/jobs.txt
cat /workspace/jobs.txt
python3 opt/run_jobs.py /workspace/jobs.txt "$P"
STATUS=$?
bash opt/closeout_push.sh "$WORKER" final
echo "WORKER_DONE status=$STATUS"
exit $STATUS
