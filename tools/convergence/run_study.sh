#!/bin/bash
# Steady-state convergence acceleration study on the MMS case (MUSCL, no limiter).
# Runs each step, writes histories to verification/convergence/, then plots them on the same axes.
#
# usage: tools/convergence/run_study.sh [N=128] [build dir=build]
#   Newton-Krylov is included only if the executable was built with -DCFD2D_WITH_PETSC=ON.
set -euo pipefail
cd "$(dirname "$0")/../.."
N=${1:-128}
EXE=${2:-build}/mms_euler
OUT=verification/convergence
mkdir -p "$OUT"
BASE="$EXE $N --scheme muscl --limiter none --init uniform --tol 1e-10 --max-iter 50000"

run() {  # label file args...
    local label=$1 file=$2; shift 2
    echo "running $label" >&2
    if $BASE "$@" --history "$OUT/${file}_N${N}.csv" > /dev/null 2> "$OUT/${file}_N${N}.log"; then
        CASES+=("$label=$OUT/${file}_N${N}.csv")
    else
        echo "  $label FAILED (see $OUT/${file}_N${N}.log)" >&2
    fi
}
CASES=()
run "0 RK4 global dt"    rk4_global   --integrator rk4 --cfl 1.5 --dt global
run "1 RK4 local dt"     rk4_local    --integrator rk4 --cfl 1.5 --dt local
run "2 LU-SGS CFL 1000"  lusgs        --integrator lusgs --cfl 1000
if $BASE --integrator newton --max-iter 1 > /dev/null 2>&1; then
    run "3 Newton-Krylov"  newton     --integrator newton --cfl 10
else
    echo "(Newton-Krylov skipped: build without PETSc)" >&2
fi
{ echo "load average at end: $(cut -d" " -f1-3 /proc/loadavg)"; echo; python3 tools/convergence/plot_convergence.py "$OUT/convergence_N${N}.png" "${CASES[@]}"; } | tee "$OUT/summary_N${N}.md"
