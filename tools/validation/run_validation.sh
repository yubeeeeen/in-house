#!/usr/bin/env bash
# Generate the grids, run every validation case and compare with the references.
# Takes about 15 minutes on one core (the 512x256 NACA runs and the 256^2 cavity dominate);
# the runs are started in parallel.
#
#   tools/validation/run_validation.sh [BUILD_DIR]     (default: build, Release recommended)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
BUILD=$(cd "${1:-$ROOT/build}" && pwd)
G="python3 $ROOT/tools/grids/make_grids.py"
cd "$ROOT/cases"

$G wedge wedge/wedge_120x80.p3d
for s in "128 64 0.004" "256 128 0.002" "512 256 0.001"; do
  set -- $s; $G naca0012 naca0012_euler/naca_${1}x${2}.p3d --ni $1 --nj $2 --wall $3
done
$G plate flat_plate/plate_120x80.p3d
for n in 64 128 256; do $G cavity cavity/cavity_$n.p3d --n $n; done

pids=()
run() {  # run DIR NAME CASE.cfg [key=value ...]  ->  DIR/NAME.log, DIR/NAME_*.csv
  local dir=$1 name=$2; shift 2
  (cd "$dir" && "$BUILD/cfd2d" "$@" output="$name" > "$name.log" 2>&1) & pids+=($!)
}
run wedge wedge case.cfg
for g in 128x64 256x128 512x256; do
  it=8000; [ $g = 512x256 ] && it=16000
  for c in subsonic transonic; do run naca0012_euler ${c}_$g $c.cfg "grid=plot3d naca_$g.p3d" max_iter=$it; done
done
run flat_plate plate case.cfg
run cavity cavity_64 case.cfg "grid=plot3d cavity_64.p3d"
run cavity cavity_128 case.cfg "grid=plot3d cavity_128.p3d"
run cavity cavity_256 case.cfg "grid=plot3d cavity_256.p3d" max_iter=40000
for p in "${pids[@]}"; do wait "$p"; done

V="python3 $ROOT/tools/validation"
cd "$ROOT"
$V/compare_wedge.py cases/wedge/wedge_cells.csv
$V/panel_naca0012.py
$V/naca0012_report.py --plot cases/naca0012_euler/cp.png
$V/compare_plate.py cases/flat_plate/plate --re 1e5 --mach 0.2 --plot cases/flat_plate/plate.png
for n in 64 128 256; do $V/compare_cavity.py cases/cavity/cavity_${n}_cells.csv --lid 0.1 --plot cases/cavity/cavity_$n.png || true; done
