#!/usr/bin/env python3
"""Compare the supersonic compression-ramp case with the exact oblique-shock solution.

Exact: theta-beta-M relation (weak solution), Rankine-Hugoniot jumps.
Numerical: plateau pressure and Mach number behind the shock near the ramp, and the shock angle
from a straight-line fit of the points where p crosses (p1 + p2)/2 along each grid row.

usage: compare_wedge.py CELLS.csv [--mach 2 --angle 10 --corner 0.25] [--tol 0.005]
"""
import argparse
import csv
import math
import sys

import numpy as np
from scipy.optimize import brentq

G = 1.4


def oblique(m1, theta):
    f = lambda b: math.tan(theta) - 2 / math.tan(b) * (m1**2 * math.sin(b) ** 2 - 1) / (m1**2 * (G + math.cos(2 * b)) + 2)
    beta = brentq(f, math.asin(1 / m1) + 1e-9, math.radians(64))  # weak branch
    mn1 = m1 * math.sin(beta)
    p21 = 1 + 2 * G / (G + 1) * (mn1**2 - 1)
    r21 = (G + 1) * mn1**2 / ((G - 1) * mn1**2 + 2)
    mn2 = math.sqrt((1 + 0.5 * (G - 1) * mn1**2) / (G * mn1**2 - 0.5 * (G - 1)))
    m2 = mn2 / math.sin(beta - theta)
    return beta, p21, r21, m2


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cells")
    ap.add_argument("--mach", type=float, default=2.0)
    ap.add_argument("--angle", type=float, default=10.0)
    ap.add_argument("--corner", type=float, default=0.25)
    ap.add_argument("--tol", type=float, default=0.005, help="relative tolerance on p2/p1 and M2")
    a = ap.parse_args()
    beta, p21, r21, m2 = oblique(a.mach, math.radians(a.angle))
    rows = list(csv.DictReader(open(a.cells)))
    ni = max(int(r["i"]) for r in rows) + 1
    nj = max(int(r["j"]) for r in rows) + 1
    arr = lambda k: np.array([float(r[k]) for r in rows]).reshape(nj, ni)
    x, y, rho, u, v, p = (arr(k) for k in ("x", "y", "rho", "u", "v", "p"))
    p1 = 1 / G
    pr = p / p1
    mach = np.sqrt((u**2 + v**2) * rho / (G * p))
    # plateau: cells behind the shock, near the outlet, rows 6..15 above the ramp. The first few rows
    # carry the entropy layer created at the ramp corner (a known numerical artefact of the
    # discontinuous wall slope), which lowers M by up to 1 % there but leaves p unchanged.
    jj = np.arange(nj)[:, None]
    sel = (jj >= 6) & (jj < 16) & (x > a.corner + 0.6) & (x < x.max() - 0.05)
    p_num, m_num = pr[sel].mean(), mach[sel].mean()
    # shock angle: row-wise crossing of the mid pressure, fitted for rows 10..nj/2
    pts = []
    pmid = 0.5 * (1 + p21)
    for j in range(10, nj // 2):
        row = pr[j]
        k = np.where((row[:-1] < pmid) & (row[1:] >= pmid))[0]
        if len(k):
            k = k[0]
            w = (pmid - row[k]) / (row[k + 1] - row[k])
            pts.append(((1 - w) * x[j, k] + w * x[j, k + 1], (1 - w) * y[j, k] + w * y[j, k + 1]))
    pts = np.array(pts)
    slope = np.polyfit(pts[:, 0], pts[:, 1], 1)[0]
    beta_num = math.degrees(math.atan(slope))
    print("| quantity | exact | cfd2d | error |\n|---|---:|---:|---:|")
    print(f"| shock angle [deg] | {math.degrees(beta):.3f} | {beta_num:.3f} | {beta_num - math.degrees(beta):+.3f} deg |")
    print(f"| p2/p1 | {p21:.5f} | {p_num:.5f} | {100 * (p_num / p21 - 1):+.3f} % |")
    print(f"| M2 | {m2:.5f} | {m_num:.5f} | {100 * (m_num / m2 - 1):+.3f} % |")
    ok = abs(p_num / p21 - 1) < a.tol and abs(m_num / m2 - 1) < a.tol and abs(beta_num - math.degrees(beta)) < 1.0
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
