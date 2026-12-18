#!/usr/bin/env bash
# Rerun the crimp-and-expand test (strength/crimp_expand.py: crimp 3.2 to 1.1 mm, expand to 3.4 mm,
# release; standard crown mesh h = 0.015 mm, 3 layers) for the 14 designs of
# results/4_structural/crimp_expand/ plus O3b_02, copy each crimp_expand.json there as <design>.json
# and rebuild summary.csv with tools/build_tables.py crimp_expand.
#   bash strength/run_crimp_all.sh [JOBS] [THREADS]      (run from cfd/, needs gmsh and ccx 2.21)
set -uo pipefail
JOBS=${1:-4}; THREADS=${2:-4}
cd "$(dirname "$0")/.."
PY=${PY:-python3}
export CCX_TIMEOUT_S=${CCX_TIMEOUT_S:-5400}
OUT=strength/crimp_runs
DEST=results/4_structural/crimp_expand
designs="bare F1_rounded F2_faired H1_hybrid R2_big_round H2_round_bigfillet T2_long_taper O3b_02 O1_01 O1_03 O1_05 O1_14 O1_15 O1_17 O1_25"
one() {
  d=$1; t0=$(date +%s); mkdir -p "$OUT/$d"
  $PY strength/crimp_expand.py --design "$d" --threads "$THREADS" --out "$OUT" > "$OUT/$d/run.log" 2>&1
  rc=$?
  [ -f "$OUT/$d/crimp_expand.json" ] && cp "$OUT/$d/crimp_expand.json" "$DEST/$d.json"
  echo "$d rc=$rc $(( ($(date +%s) - t0) / 60 )) min" | tee -a "$OUT/timing.txt"
  find "$OUT/$d" -type f ! -name '*.json' ! -name 'run.log' ! -name '*.png' -delete
  return 0
}
export -f one; export PY THREADS OUT DEST
mkdir -p "$OUT"
printf '%s\n' $designs | xargs -P "$JOBS" -I{} bash -c 'one {}'
$PY tools/build_tables.py crimp_expand
