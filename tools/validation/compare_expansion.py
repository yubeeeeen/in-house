#!/usr/bin/env python3
"""Compare supersonic flow around a convex corner with the exact Prandtl-Meyer expansion fan.

The flow (Mach M1, along +x) turns by `angle` degrees around the corner at (corner, 0). The exact
solution is self-similar: with phi the angle of the ray from the corner (from +x, counter-clockwise),
  phi >= mu1                          : upstream state
  mu2 - theta <= phi <= mu1           : fan, M from  phi = mu(M) - (nu(M) - nu(M1))
  phi <= mu2 - theta                  : downstream, nu(M2) = nu(M1) + theta
and p, rho isentropic (p0, rho0 of the free stream).

Errors are taken over the cells at distance r_min <= r <= r_max from the corner: L1 and L_inf of
p / p1 in the whole sector, and the mean p2 / p1 and M2 in the downstream region (5 degrees inside).

usage: compare_expansion.py CELLS.csv [CELLS.csv ...] [--mach 2 --angle 10 --corner 0.25] [--rmin 0.4 --rmax 1.0]
Exit code 1 if the downstream p2/p1 or M2 of the last file deviates more than --tol (default 0.5 %).
"""
import argparse
import csv
import math
import sys

import numpy as np
from scipy.optimize import brentq

G = 1.4


def nu(m):
    a = math.sqrt((G + 1) / (G - 1))
    return a * math.atan(math.sqrt((m * m - 1) / (a * a))) - math.atan(math.sqrt(m * m - 1))


def mach_from_nu(v):
    return brentq(lambda m: nu(m) - v, 1.0 + 1e-12, 50.0)


def p_ratio(m, m1):  # p / p1, isentropic
    return ((1 + 0.5 * (G - 1) * m1 * m1) / (1 + 0.5 * (G - 1) * m * m)) ** (G / (G - 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cells", nargs="+")
    ap.add_argument("--mach", type=float, default=2.0)
    ap.add_argument("--angle", type=float, default=10.0)
    ap.add_argument("--corner", type=float, default=0.25)
    ap.add_argument("--rmin", type=float, default=0.4)
    ap.add_argument("--rmax", type=float, default=1.0)
    ap.add_argument("--tol", type=float, default=0.005)
    a = ap.parse_args()
    m1, th = a.mach, math.radians(a.angle)
    mu1 = math.asin(1 / m1)
    m2 = mach_from_nu(nu(m1) + th)
    mu2 = math.asin(1 / m2)
    print(f"Prandtl-Meyer: M1 = {m1}, turn {a.angle} deg -> M2 = {m2:.5f}, p2/p1 = {p_ratio(m2, m1):.5f}, "
          f"fan from {math.degrees(mu1):.2f} to {math.degrees(mu2 - th):.2f} deg\n")

    def exact_mach(phi):
        if phi >= mu1:
            return m1
        if phi <= mu2 - th:
            return m2
        # phi = mu(M) - (nu(M) - nu(M1)) decreases monotonically with M
        return brentq(lambda m: math.asin(1 / m) - (nu(m) - nu(m1)) - phi, m1, m2)

    print("| file | cells | L1 error p/p1 | Linf error p/p1 | downstream p2/p1 (err) | downstream M2 (err) |")
    print("|---|---:|---:|---:|---:|---:|")
    p1 = 1.0 / G
    last = None
    for path in a.cells:
        rows = list(csv.DictReader(open(path)))
        x = np.array([float(r["x"]) for r in rows]) - a.corner
        y = np.array([float(r["y"]) for r in rows])
        rho = np.array([float(r["rho"]) for r in rows]); p = np.array([float(r["p"]) for r in rows])
        u = np.array([float(r["u"]) for r in rows]); v = np.array([float(r["v"]) for r in rows])
        M = np.hypot(u, v) / np.sqrt(G * p / rho)
        r = np.hypot(x, y)
        phi = np.arctan2(y, x)
        sel = (r >= a.rmin) & (r <= a.rmax) & (x > 0)
        mex = np.array([exact_mach(f) for f in phi[sel]])
        err = np.abs(p[sel] / p1 - np.array([p_ratio(m, m1) for m in mex]))
        down = sel & (phi < mu2 - th - math.radians(5)) & (phi > -th + math.radians(2))
        p2 = (p[down] / p1).mean()
        M2 = M[down].mean()
        e_p2 = p2 / p_ratio(m2, m1) - 1
        e_M2 = M2 / m2 - 1
        print(f"| {path.split('/')[-1]} | {sel.sum()} | {err.mean():.2e} | {err.max():.2e} | {p2:.5f} ({100 * e_p2:+.3f} %) "
              f"| {M2:.5f} ({100 * e_M2:+.3f} %) |")
        last = (e_p2, e_M2)
    if max(abs(last[0]), abs(last[1])) > a.tol:
        print("\nFAIL: downstream state outside tolerance")
        sys.exit(1)


if __name__ == "__main__":
    main()
