#!/usr/bin/env python3
"""Check that mms_mpi on P ranks reproduces the serial mms_euler result.

Cases (64^2 MMS):
  rk4_first        first-order Roe, RK4, local dt, 200 iterations      -> identical (max diff 0)
  rk4_muscl_char   MUSCL van Albada (characteristic), global dt, 200 it -> identical (max diff 0)
  lusgs_converged  MUSCL unlimited, LU-SGS to residual 1e-10            -> max diff <= 1e-8
                   (block-Jacobi across ranks; identical on 1 rank)

usage: check_parallel.py --np P --partition block|metis [--build-dir build] [--mpiexec mpiexec]
"""
import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

CASES = {
    "rk4_first": (["--scheme", "first", "--tol", "0", "--max-iter", "200"], 0.0),
    "rk4_muscl_char": (["--scheme", "muscl", "--limiter", "vanalbada", "--vars", "characteristic", "--dt", "global",
                        "--tol", "0", "--max-iter", "200"], 0.0),
    "lusgs_converged": (["--scheme", "muscl", "--limiter", "none", "--init", "uniform", "--integrator", "lusgs",
                         "--cfl", "1000", "--tol", "1e-10", "--max-iter", "5000"], 1e-8),
}
N = "64"


def read_dump(path):
    return [float(v) for line in Path(path).read_text().split("\n") if line for v in line.split()]


def mpi_prefix(mpiexec, np):
    version = subprocess.run([mpiexec, "--version"], capture_output=True, text=True).stdout
    extra = ["--oversubscribe"] if "Open MPI" in version or "OpenRTE" in version else []
    return [mpiexec, *extra, "-n", str(np)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--np", type=int, required=True)
    ap.add_argument("--partition", default="block")
    ap.add_argument("--build-dir", default="build")
    ap.add_argument("--mpiexec", default="mpiexec")
    a = ap.parse_args()
    build = Path(a.build_dir)

    failed = False
    with tempfile.TemporaryDirectory() as tmp:
        for name, (args, tol) in CASES.items():
            serial, parallel = f"{tmp}/{name}_serial.dump", f"{tmp}/{name}_mpi.dump"
            subprocess.run([str(build / "mms_euler"), N, *args, "--dump", serial], check=True, capture_output=True)
            cmd = mpi_prefix(a.mpiexec, a.np) + [str(build / "mms_mpi"), N, *args, "--partition", a.partition,
                                                 "--dump", parallel]
            run = subprocess.run(cmd, capture_output=True, text=True)
            if run.returncode != 0:
                print(f"FAIL {name}: mms_mpi exited with {run.returncode}\n{run.stderr}")
                failed = True
                continue
            s, p = read_dump(serial), read_dump(parallel)
            diff = max(abs(x - y) for x, y in zip(s, p)) if len(s) == len(p) else float("inf")
            limit = 0.0 if a.np == 1 else tol
            ok = diff <= limit
            failed |= not ok
            print(f"{'PASS' if ok else 'FAIL'} {name:16s} np={a.np} {a.partition:5s} max|serial - mpi| = {diff:.3e}"
                  f" (allowed {limit:g})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
