#!/usr/bin/env python3
"""Shedding frequency from a time-accurate history (CASE_unsteady.csv of cfd2d).

usage: strouhal.py CASE_unsteady.csv MACH [--length D] [--periods N]

Uses the last N full periods of CL (upward zero crossings of CL - mean, linearly interpolated).
St = f D / U with f in 1 / (L / a_inf) and U = MACH (nondimensional time column `time`).
Prints St, mean CD, CD amplitude, CL amplitude, and the spread of the periods (non-periodic if large).
"""
import argparse
import csv
import statistics


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("history")
    ap.add_argument("mach", type=float)
    ap.add_argument("--length", type=float, default=1.0)
    ap.add_argument("--periods", type=int, default=5)
    a = ap.parse_args()
    rows = list(csv.DictReader(open(a.history)))
    t = [float(r["time"]) for r in rows]
    cl = [float(r["cl"]) for r in rows]
    cd = [float(r["cd"]) for r in rows]
    half = len(t) // 2
    mean = statistics.fmean(cl[half:])
    up = [t[k] + (t[k + 1] - t[k]) * (mean - cl[k]) / (cl[k + 1] - cl[k])
          for k in range(len(t) - 1) if cl[k] < mean <= cl[k + 1]]
    if len(up) < a.periods + 1:
        raise SystemExit(f"only {len(up)} upward crossings: not enough periods (shedding not developed?)")
    up = up[-(a.periods + 1):]
    periods = [b - c for c, b in zip(up, up[1:])]
    T = statistics.fmean(periods)
    sel = [k for k in range(len(t)) if up[0] <= t[k] <= up[-1]]
    st = a.length / (T * a.mach)
    print(f"St {st:.5f}  (period {T:.4f} L/a_inf, spread of {a.periods} periods {max(periods) - min(periods):.2e})")
    print(f"CD mean {statistics.fmean(cd[k] for k in sel):.5f}  amplitude {(max(cd[k] for k in sel) - min(cd[k] for k in sel)) / 2:.5f}")
    print(f"CL amplitude {(max(cl[k] for k in sel) - min(cl[k] for k in sel)) / 2:.5f}  mean {statistics.fmean(cl[k] for k in sel):+.2e}")


if __name__ == "__main__":
    main()
