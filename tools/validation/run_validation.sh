#!/usr/bin/env bash
# Generate the grids, run every validation case and compare with the references.
# Takes about 20 minutes on one core (the 512x256 NACA runs and the 256^2 cavity dominate);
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
for s in "68 48 12 1e-3 4e-6" "136 96 24 5e-4 2e-6" "272 192 48 2.5e-4 1e-6"; do set -- $s
  $G plate turbulent_plate/plate_$1x$2.p3d --ni $1 --nj $2 --nup $3 --le $4 --wall $5 --x0 -0.33333 --length 2.0; done
for n in 64 128 256; do $G cavity cavity/cavity_$n.p3d --n $n; done
for s in "64 16" "128 32" "256 64"; do set -- $s; $G annulus taylor_couette/annulus_$1x$2.p3d --ni $1 --nj $2; done
for s in "60 40" "120 80" "240 160"; do set -- $s; $G wedge expansion/corner_$1x$2.p3d --ni $1 --nj $2 --angle -10; done
for s in "32 0.02" "64 0.01" "128 0.005"; do set -- $s
  $G annulus cylinder/half_$1x$1.p3d --ni $1 --nj $1 --r1 0.5 --r2 25 --wall $2 --half; done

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
run turbulent_plate tplate_68 coarse.cfg
run turbulent_plate tplate_136 case.cfg
run turbulent_plate tplate_272 fine.cfg
run cavity cavity_64 case.cfg "grid=plot3d cavity_64.p3d"
run cavity cavity_128 case.cfg "grid=plot3d cavity_128.p3d"
run cavity cavity_256 case.cfg "grid=plot3d cavity_256.p3d" max_iter=40000
for n in 8 16 32 64; do
  for c in isothermal adiabatic; do run couette ${c}_$n $c.cfg "grid=cartesian 4 $n 0 0.25 0 1"; done
  run poiseuille p_$n case.cfg "grid=cartesian 4 $n 0 0.25 0 1"
done
for g in 64x16 128x32 256x64; do run taylor_couette tc_$g case.cfg "grid=plot3d annulus_$g.p3d"; done
for g in 60x40 120x80 240x160; do run expansion corner_$g case.cfg "grid=plot3d corner_$g.p3d"; done
for g in 32x32 64x64 128x128; do run cylinder half_$g case.cfg "grid=plot3d half_$g.p3d"; done
for m in 0.05 0.1; do
  run cylinder m${m}_64 case.cfg "grid=plot3d half_64x64.p3d" mach=$m
  run cylinder lm${m}_64 case.cfg "grid=plot3d half_64x64.p3d" mach=$m low_mach_fix=true cfl=5
done
run cylinder lm0.2_64 case.cfg "grid=plot3d half_64x64.p3d" low_mach_fix=true cfl=5
for p in "${pids[@]}"; do wait "$p"; done

V="python3 $ROOT/tools/validation"
cd "$ROOT"
C=cases/couette
$V/compare_channel.py couette-iso $C/isothermal_{8,16,32,64}_cells.csv --mu 0.008 --U 0.8 --plot $C/isothermal.png || true
$V/compare_channel.py couette-adia $C/adiabatic_{8,16,32,64}_cells.csv --mu 0.008 --U 0.8 --plot $C/adiabatic.png || true
$V/compare_channel.py poiseuille cases/poiseuille/p_{8,16,32,64}_cells.csv --mu 0.01 --G 0.008 --tol 3e-3 \
  --plot cases/poiseuille/poiseuille.png || true
$V/compare_taylor_couette.py cases/taylor_couette/tc_{64x16,128x32,256x64}_cells.csv --omega 0.5 --mu 0.01 \
  --plot cases/taylor_couette/tc.png || true
$V/compare_expansion.py cases/expansion/corner_{60x40,120x80,240x160}_cells.csv || true
$V/compare_cylinder.py cases/cylinder/half_{32x32,64x64,128x128} --mach 0.2 --plot cases/cylinder/cp.png || true
for m in 0.05 0.1 0.2; do
  [ $m = 0.2 ] || $V/compare_cylinder.py cases/cylinder/m${m}_64 --mach $m --tol-cd 1 | sed -n 3p
  $V/compare_cylinder.py cases/cylinder/lm${m}_64 --mach $m | sed -n 3p
done
$V/compare_wedge.py cases/wedge/wedge_cells.csv
$V/panel_naca0012.py
$V/naca0012_report.py --plot cases/naca0012_euler/cp.png
$V/compare_plate.py cases/flat_plate/plate --re 1e5 --mach 0.2 --plot cases/flat_plate/plate.png
$V/compare_turbulent_plate.py cases/turbulent_plate/tplate_{68,136,272}
for n in 64 128 256; do $V/compare_cavity.py cases/cavity/cavity_${n}_cells.csv --lid 0.1 --plot cases/cavity/cavity_$n.png || true; done
