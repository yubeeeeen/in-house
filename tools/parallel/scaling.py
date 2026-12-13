#!/usr/bin/env python3
"""Strong and weak scaling of mms_mpi (RK4, MUSCL unlimited, local dt, fixed iterations).

  strong: fixed grid (--strong-n, default 512^2), np = 1, 2, 4, 8, 16
  weak  : about --weak-n^2 cells per rank (default 128^2): N = round(weak_n * sqrt(np))

Time per iteration is measured inside mms_mpi (MPI_Wtime around the iteration loop, setup
excluded); each point is the minimum of --repeats runs. Results go to stdout as Markdown.

The numbers are only meaningful on an otherwise idle machine: the script records the load
average and warns when it exceeds --max-load.

usage: scaling.py [--build-dir build] [--partition block|metis] [--np 1 2 4 8 16]
                  [--strong-n 512] [--weak-n 128] [--iterations 30] [--repeats 3] [--no-overlap]
"""
import argparse
import math
import os
import re
import subprocess
import sys
from pathlib import Path


def run(build, np, n, a):
    version = subprocess.run([a.mpiexec, "--version"], capture_output=True, text=True).stdout
    extra = ["--oversubscribe"] if "Open MPI" in version else []
    cmd = [a.mpiexec, *extra, "-n", str(np), str(Path(build) / "mms_mpi"), str(n), "--scheme", "muscl",
           "--limiter", "none", "--init", "uniform", "--tol", "0", "--max-iter", str(a.iterations),
           "--partition", a.partition, "--timing"]
    if a.no_overlap:
        cmd.append("--no-overlap")
    best = math.inf
    for _ in range(a.repeats):
        err = subprocess.run(cmd, capture_output=True, text=True, check=True).stderr
        m = re.search(r"per_iteration=([0-9.eE+-]+)", err)
        best = min(best, float(m.group(1)))
    return best


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build-dir", default="build")
    ap.add_argument("--mpiexec", default="mpiexec")
    ap.add_argument("--partition", default="block")
    ap.add_argument("--np", type=int, nargs="+", default=[1, 2, 4, 8, 16])
    ap.add_argument("--strong-n", type=int, default=512)
    ap.add_argument("--weak-n", type=int, default=128)
    ap.add_argument("--iterations", type=int, default=30)
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--max-load", type=float, default=4.0)
    ap.add_argument("--no-overlap", action="store_true")
    a = ap.parse_args()

    load_before = os.getloadavg()[0]
    if load_before > a.max_load:
        print(f"> WARNING: load average {load_before:.1f} > {a.max_load}: other jobs are running, "
              "timings below are not reliable.\n")

    print(f"## Strong scaling, {a.strong_n}^2, partition {a.partition}, overlap {'off' if a.no_overlap else 'on'}\n")
    print("| ranks | time / iteration [ms] | speedup | efficiency |\n|---:|---:|---:|---:|")
    t1 = None
    for np in a.np:
        t = run(a.build_dir, np, a.strong_n, a)
        t1 = t1 or t
        print(f"| {np} | {1e3 * t:.2f} | {t1 / t:.2f} | {100 * t1 / (np * t):.0f}% |", flush=True)

    print(f"\n## Weak scaling, about {a.weak_n}^2 cells per rank, partition {a.partition}\n")
    print("| ranks | grid | time / iteration [ms] | efficiency |\n|---:|---:|---:|---:|")
    t1 = None
    for np in a.np:
        n = round(a.weak_n * math.sqrt(np))
        t = run(a.build_dir, np, n, a)
        t1 = t1 or t
        print(f"| {np} | {n}^2 | {1e3 * t:.2f} | {100 * t1 / t:.0f}% |", flush=True)

    print(f"\nload average before / after: {load_before:.1f} / {os.getloadavg()[0]:.1f} "
          f"(CPU: {os.cpu_count()} logical cores)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
