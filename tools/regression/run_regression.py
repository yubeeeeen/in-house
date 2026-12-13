#!/usr/bin/env python3
"""Benchmark regression tests: run each case and compare its metrics with stored reference values.

usage:
  python3 tools/regression/run_regression.py [--build-dir build] [--case NAME ...] [--update] [--list]

  --update   rerun the cases and overwrite tests/regression/reference.json (review the diff!)
Exit code: 0 all compared cases passed, 1 a metric is outside its tolerance,
           77 every requested case is pending (ctest reports it as skipped).

Metrics
  mms : L1, L2, Linf errors of rho, rhou, rhov, rhoE and the iteration count
  sod : L1(rho) against the exact solution and the relative total-variation excess of rho, u, p
  riemann : any Riemann problem (case keys left/right = [rho, u, p], fan = [x0, x1]): L1(rho) and the
            largest jump of rho between neighbouring cells inside the rarefaction fan (an expansion
            shock appears there when the entropy fix is off)
  solver  : cfd2d on a case file (key "case", optional "set" overrides, fixed iteration count):
            final residual, CL, CD, CM, and rho, u, v, p of the cells listed in "probes" ([i, j] pairs).
            "ignore" drops metrics (e.g. a residual at round-off level after full convergence).
Only the Python standard library is used (runs on a bare CI image).
"""
import argparse
import csv
import io
import json
import math
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CASES = ROOT / "tests" / "regression" / "cases.json"
REFERENCE = ROOT / "tests" / "regression" / "reference.json"
SKIP = 77

sys.path.insert(0, str(ROOT / "tools" / "sod"))
import run_sod  # noqa: E402  (exact Riemann solver and TV excess)


def run_case(build, case):
    exe = Path(build) / case["exe"]
    if case["kind"] == "solver":
        with tempfile.TemporaryDirectory() as tmp:
            cmd = [str(exe), str(ROOT / case["case"]), *case.get("set", []), f"output={tmp}/out"]
            subprocess.run(cmd, capture_output=True, text=True, check=True)
            summary = dict(line.split() for line in Path(f"{tmp}/out_summary.txt").read_text().splitlines())
            metrics = {k: float(summary[k]) for k in ("residual", "cl", "cd", "cm")}
            probes = {tuple(p) for p in case.get("probes", [])}
            if probes:
                with open(f"{tmp}/out_cells.csv") as f:
                    for r in csv.DictReader(f):
                        ij = (int(r["i"]), int(r["j"]))
                        if ij in probes:
                            for q in ("rho", "u", "v", "p"):
                                metrics[f"cell{ij[0]}_{ij[1]}.{q}"] = float(r[q])
        for k in case.get("ignore", []):
            metrics.pop(k, None)
        return metrics
    out = subprocess.run([str(exe), *case["args"]], capture_output=True, text=True, check=True).stdout
    if case["kind"] == "mms":
        metrics = {}
        for N, h, iters, res, var, l1, l2, linf in csv.reader(io.StringIO(out)):
            metrics[f"{var}.L1"], metrics[f"{var}.L2"], metrics[f"{var}.Linf"] = float(l1), float(l2), float(linf)
            metrics["iterations"] = int(iters)
        return metrics
    if case["kind"] == "sod":
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(io.StringIO(out))]
        _, u_star = run_sod.star_state()
        tv = run_sod.tv_excess(rows, u_star)
        l1 = sum(abs(r["rho"] - run_sod.exact(r["x"])[0]) for r in rows) / len(rows)
        return {"rho.L1": l1, "tv_excess.rho": tv["rho"], "tv_excess.u": tv["u"], "tv_excess.p": tv["p"]}
    if case["kind"] == "riemann":
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(io.StringIO(out))]
        L, R = tuple(case["left"]), tuple(case["right"])
        t_end = case.get("t_end", 0.2)
        l1 = sum(abs(r["rho"] - run_sod.exact(r["x"], t_end, L, R)[0]) for r in rows) / len(rows)
        fan = [r for r in rows if case["fan"][0] < r["x"] < case["fan"][1]]
        jump = max(abs(b["rho"] - a["rho"]) for a, b in zip(fan, fan[1:]))
        return {"rho.L1": l1, "fan_max_jump": jump}
    raise ValueError(f"unknown kind {case['kind']}")


def compare(name, case, got, ref):
    failures = []
    for key, expected in ref.items():
        value = got.get(key)
        if value is None:
            failures.append(f"{name}: metric {key} missing")
            continue
        tol = case.get("iterations_rtol", 0.0) if key == "iterations" else case["rtol"]
        scale = max(abs(expected), 1e-300)
        if abs(value - expected) > tol * scale and not (value == expected):
            failures.append(f"{name}: {key} = {value!r}, reference {expected!r} (rel. diff "
                            f"{abs(value - expected) / scale:.2e} > {tol:g})")
    return failures


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--build-dir", default=str(ROOT / "build"))
    ap.add_argument("--case", nargs="*", default=None)
    ap.add_argument("--update", action="store_true")
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()

    cases = {k: v for k, v in json.loads(CASES.read_text()).items() if not k.startswith("_")}
    names = a.case or list(cases)
    if a.list:
        for n in names:
            c = cases[n]
            print(f"{n:32s} {'PENDING: ' + c['reason'] if c['kind'] == 'pending' else c['about']}")
        return 0

    reference = json.loads(REFERENCE.read_text()) if REFERENCE.exists() else {"_meta": {}, "cases": {}}
    failures, ran, skipped = [], 0, 0
    for n in names:
        case = cases[n]
        if case["kind"] == "pending":
            print(f"SKIP  {n}: {case['reason']}")
            skipped += 1
            continue
        got = run_case(a.build_dir, case)
        ran += 1
        if a.update:
            reference["cases"][n] = got
            print(f"UPDATE {n}")
            continue
        if n not in reference["cases"]:
            failures.append(f"{n}: no reference stored (run with --update)")
            continue
        f = compare(n, case, got, reference["cases"][n])
        failures += f
        print(f"{'FAIL' if f else 'PASS'}  {n}")

    if a.update:
        reference["_meta"] = {"note": "regenerate with tools/regression/run_regression.py --update",
                              "machine": platform.machine(), "python": platform.python_version()}
        REFERENCE.write_text(json.dumps(reference, indent=2, sort_keys=True) + "\n")
        print(f"wrote {REFERENCE.relative_to(ROOT)}")
        return 0
    for f in failures:
        print("  " + f)
    if ran == 0 and skipped > 0:
        return SKIP
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
