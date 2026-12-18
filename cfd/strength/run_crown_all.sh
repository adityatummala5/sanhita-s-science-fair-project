#!/usr/bin/env bash
# Rerun the crown strength test (4 December 2026 setup) for the seven strut designs on the standard mesh
# (h = 0.015 mm, 3 layers) and the bare mesh check (0.020 mm / 2 layers and 0.010 mm / 4 layers), then
# rebuild results/4_structural/strength/ with summarize.py.
#   bash strength/run_crown_all.sh [JOBS] [THREADS]      (run from cfd/, needs gmsh and ccx 2.21)
# Defaults: 4 runs at once, 4 CalculiX threads each. Per-run files go to strength/runs/<design>_h<h>_nz<nz>/;
# the large CalculiX outputs (*.frd, *.dat, about 100 MB per run) are deleted after post-processing.
set -uo pipefail
JOBS=${1:-4}; THREADS=${2:-4}
cd "$(dirname "$0")/.."
PY=${PY:-python3}
export CCX_TIMEOUT_S=${CCX_TIMEOUT_S:-5400}
runs=(
  "bare 0.015 3" "F1_rounded 0.015 3" "F2_faired 0.015 3" "H1_hybrid 0.015 3" "R2_big_round 0.015 3"
  "H2_round_bigfillet 0.015 3 --release-force 0.519" "T2_long_taper 0.015 3"
  "bare 0.02 2" "bare 0.01 4"
)
one() {
  set -- $1
  d=$1; h=$2; nz=$3; shift 3
  wd=strength/runs/${d}_h${h}_nz${nz}
  mkdir -p "$wd"
  t0=$(date +%s)
  $PY strength/crown_fea.py --design "$d" --h "$h" --nz "$nz" --threads "$THREADS" "$@" > "$wd/run.log" 2>&1 \
    && $PY strength/postprocess.py "$wd" >> "$wd/run.log" 2>&1
  rc=$?
  echo "$d h$h nz$nz rc=$rc $(( ($(date +%s) - t0) / 60 )) min" | tee -a strength/runs/timing.txt
  find "$wd" -type f ! -name "*.json" ! -name "*.png" ! -name "run.log" -delete
  return $rc
}
export -f one; export PY THREADS
mkdir -p strength/runs
printf '%s\n' "${runs[@]}" | xargs -P "$JOBS" -I{} bash -c 'one "{}"'
$PY strength/summarize.py strength/runs
