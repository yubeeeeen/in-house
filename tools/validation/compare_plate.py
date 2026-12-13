#!/usr/bin/env python3
"""Compare the laminar flat-plate case with the Blasius solution.

  skin friction  Cf sqrt(Re_x) = 0.664 (0.05 <= x <= 0.8; the leading-edge singularity and the
                 outflow boundary are excluded), drag CD = 1.328 / sqrt(Re_L)
  velocity       u/U vs eta = y sqrt(U / (nu x)) at the given stations, Blasius f'(eta)

usage: compare_plate.py OUTPUT_PREFIX --re 1e5 --mach 0.2 [--stations 0.25 0.5 0.75] [--plot out.png]
       (reads OUTPUT_PREFIX_surface.csv, _cells.csv, _summary.txt)
Exit code 1 if Cf deviates more than --tol-cf (default 3 %) or u/U more than --tol-u (default 0.02).
"""
import argparse
import csv
import math
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def blasius():
    """f''' + f f'' / 2 = 0, f(0) = f'(0) = 0, f'(inf) = 1. Returns eta, f'."""
    def shoot(s):
        sol = solve_ivp(lambda e, y: [y[1], y[2], -0.5 * y[0] * y[2]], [0, 12], [0, 0, s], rtol=1e-10, atol=1e-12)
        return sol.y[1, -1] - 1.0
    s = brentq(shoot, 0.2, 0.5)
    sol = solve_ivp(lambda e, y: [y[1], y[2], -0.5 * y[0] * y[2]], [0, 12], [0, 0, s], rtol=1e-10, atol=1e-12,
                    dense_output=True)
    eta = np.linspace(0, 10, 401)
    return eta, sol.sol(eta)[1], s


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("prefix")
    ap.add_argument("--re", type=float, required=True)
    ap.add_argument("--mach", type=float, required=True)
    ap.add_argument("--stations", type=float, nargs="+", default=[0.25, 0.5, 0.75])
    ap.add_argument("--plot")
    ap.add_argument("--tol-cf", type=float, default=0.03)
    ap.add_argument("--tol-u", type=float, default=0.02)
    a = ap.parse_args()
    eta_b, fp_b, fpp0 = blasius()
    nu = a.mach / a.re  # rho = 1, U = mach, L = 1

    surf = [r for r in csv.DictReader(open(a.prefix + "_surface.csv")) if float(r["x"]) > 0]
    xs = np.array([float(r["x"]) for r in surf])
    cf = np.array([float(r["Cf"]) for r in surf])
    k = (xs >= 0.05) & (xs <= 0.8)
    ratio = cf[k] * np.sqrt(a.re * xs[k]) / 0.664
    summ = dict(l.split() for l in open(a.prefix + "_summary.txt"))
    cd = float(summ["cd"])
    print(f"Blasius f''(0) = {fpp0:.6f} (Cf sqrt(Re_x) = 2 f''(0) = {2 * fpp0:.4f})")
    print(f"Cf sqrt(Re_x) / 0.664 on 0.05 <= x <= 0.8: min {ratio.min():.4f}, max {ratio.max():.4f}")
    print(f"CD = {cd:.6f}, Blasius 1.328/sqrt(Re) = {1.328 / math.sqrt(a.re):.6f} ({100 * (cd * math.sqrt(a.re) / 1.328 - 1):+.2f} %)")

    rows = list(csv.DictReader(open(a.prefix + "_cells.csv")))
    ni = max(int(r["i"]) for r in rows) + 1
    nj = max(int(r["j"]) for r in rows) + 1
    arr = lambda key: np.array([float(r[key]) for r in rows]).reshape(nj, ni)
    x, y, u = arr("x"), arr("y"), arr("u")
    worst_u = 0.0
    profiles = []
    for xst in a.stations:
        i = int(np.argmin(np.abs(x[0] - xst)))
        eta = y[:, i] * math.sqrt(a.mach / (nu * x[0, i]))
        un = u[:, i] / a.mach
        m = eta < 8
        dev = np.abs(un[m] - np.interp(eta[m], eta_b, fp_b)).max()
        worst_u = max(worst_u, dev)
        profiles.append((x[0, i], eta[m], un[m]))
        print(f"x = {x[0, i]:.3f}: {m.sum()} cells with eta < 8, max |u/U - f'| = {dev:.4f}")
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(10, 4.5))
        ax[0].plot(fp_b, eta_b, "k-", label="Blasius")
        for xst, e, un in profiles:
            ax[0].plot(un, e, "o", ms=3, mfc="none", label=f"cfd2d x = {xst:.2f}")
        ax[0].set_ylim(0, 8); ax[0].set_xlabel("u / U"); ax[0].set_ylabel("eta"); ax[0].legend()
        xx = np.linspace(0.01, 1, 200)
        ax[1].loglog(xx * a.re, 0.664 / np.sqrt(xx * a.re), "k-", label="Blasius 0.664/sqrt(Re_x)")
        ax[1].loglog(xs * a.re, cf, ".", ms=3, label="cfd2d")
        ax[1].set_xlabel("Re_x"); ax[1].set_ylabel("Cf"); ax[1].legend()
        for a_ in ax:
            a_.grid(alpha=0.3, which="both")
        fig.suptitle(f"Laminar flat plate, M = {a.mach}, Re_L = {a.re:g}")
        fig.tight_layout()
        fig.savefig(a.plot, dpi=120)
    bad = abs(ratio - 1).max() > a.tol_cf or worst_u > a.tol_u
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
