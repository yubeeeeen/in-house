#!/usr/bin/env python3
"""Compare Taylor-Couette flow (inner cylinder r1 rotating with omega, outer cylinder r2 at rest,
both walls at T_w) with the exact compressible solution for constant mu and k = mu / (Pr (gamma-1)):

  u_theta = A r + B / r,  A = -omega r1^2 / (r2^2 - r1^2),  B = omega r1^2 r2^2 / (r2^2 - r1^2),  u_r = 0
  tau_r_theta = -2 mu B / r^2
  energy  r (k T' + u_theta tau_r_theta) = C   ->   T = (C/k) ln r + (2 mu B / k)(A ln r - B / (2 r^2)) + D
  radial momentum  dp/dr = rho u_theta^2 / r = gamma p u_theta^2 / (T r)   (shape of p, level from mass)

usage: compare_taylor_couette.py CELLS.csv [CELLS.csv ...] --omega 0.5 --mu 0.01 [--r1 1 --r2 2] [--plot f.png]
Errors over all cells (L_inf): u_theta and u_r relative to omega r1, T relative to max(T - T_w),
p relative to the exact p(r) / p(r_first cell) shape. Observed order between successive files.
Exit code 1 if the finest-grid u_theta error exceeds --tol (default 2e-3).
"""
import argparse
import csv
import math
import sys

import numpy as np
from scipy.integrate import quad


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cells", nargs="+")
    ap.add_argument("--omega", type=float, required=True)
    ap.add_argument("--mu", type=float, required=True)
    ap.add_argument("--r1", type=float, default=1.0)
    ap.add_argument("--r2", type=float, default=2.0)
    ap.add_argument("--Tw", type=float, default=1.0)
    ap.add_argument("--pr", type=float, default=0.72)
    ap.add_argument("--gamma", type=float, default=1.4)
    ap.add_argument("--tol", type=float, default=2e-3)
    ap.add_argument("--plot")
    a = ap.parse_args()
    w, mu, r1, r2, g = a.omega, a.mu, a.r1, a.r2, a.gamma
    k = mu / (a.pr * (g - 1.0))
    A = -w * r1**2 / (r2**2 - r1**2)
    B = w * r1**2 * r2**2 / (r2**2 - r1**2)
    ut = lambda r: A * r + B / r
    f = lambda r: (2.0 * mu * B / k) * (A * math.log(r) - B / (2.0 * r * r))
    Ck = -(f(r2) - f(r1)) / math.log(r2 / r1)
    D = a.Tw - Ck * math.log(r1) - f(r1)
    T = lambda r: Ck * math.log(r) + f(r) + D
    rr = np.linspace(r1, r2, 401)
    dT = max(T(r) - a.Tw for r in rr)
    U = w * r1
    print(f"Taylor-Couette: omega r1 = {U}, T_max - T_w = {dT:.5g}\n")
    print("| grid | u_theta error | order | u_r error | T error | order | p-shape error | order |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    prev = None
    results = []
    for path in a.cells:
        rows = list(csv.DictReader(open(path)))
        x = np.array([float(r["x"]) for r in rows]); y = np.array([float(r["y"]) for r in rows])
        u = np.array([float(r["u"]) for r in rows]); v = np.array([float(r["v"]) for r in rows])
        p = np.array([float(r["p"]) for r in rows]); rho = np.array([float(r["rho"]) for r in rows])
        j = np.array([int(r["j"]) for r in rows]); ni = int(max(int(r["i"]) for r in rows)) + 1
        r = np.hypot(x, y)
        uth = (-u * y + v * x) / r
        ur = (u * x + v * y) / r
        Tn = g * p / rho
        e_ut = np.max(np.abs(uth - np.array([ut(s) for s in r]))) / U
        e_ur = np.max(np.abs(ur)) / U
        e_T = np.max(np.abs(Tn - np.array([T(s) for s in r]))) / dT
        # pressure shape: exact ln p(r) - ln p(r0), r0 = mean radius of the first cell row
        r0 = r[j == 0].mean()
        lnp = lambda s: quad(lambda q: g * ut(q) ** 2 / (T(q) * q), r0, s, epsabs=1e-14, epsrel=1e-12)[0]
        p0 = np.exp(np.log(p[j == 0]).mean())
        radii = sorted(set(np.round(r, 12)))
        cache = {s: lnp(s) for s in radii}
        pex = p0 * np.exp(np.array([cache[s] for s in np.round(r, 12)]))
        e_p = np.max(np.abs(p - pex)) / (pex.max() - pex.min())
        name = f"{ni}x{j.max() + 1}"
        orders = ["", "", ""]
        if prev:
            orders = [f"{math.log(pe / e) / math.log(2):.2f}" for pe, e in zip(prev, (e_ut, e_T, e_p))]
        print(f"| {name} | {e_ut:.2e} | {orders[0]} | {e_ur:.1e} | {e_T:.2e} | {orders[1]} | {e_p:.2e} | {orders[2]} |")
        prev = (e_ut, e_T, e_p)
        results.append((name, r, uth, Tn))
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(9, 4))
        ax[0].plot(rr, [ut(s) for s in rr], "k-", label="exact")
        ax[1].plot(rr, [T(s) for s in rr], "k-", label="exact")
        for name, r, uth, Tn in results:
            ax[0].plot(r[::7], uth[::7], "o", ms=2, label=name)
            ax[1].plot(r[::7], Tn[::7], "o", ms=2, label=name)
        ax[0].set_ylabel("u_theta"); ax[1].set_ylabel("T = a^2")
        for x_ in ax:
            x_.set_xlabel("r"); x_.grid(alpha=0.3); x_.legend(fontsize=8)
        fig.suptitle("Taylor-Couette")
        fig.tight_layout()
        fig.savefig(a.plot, dpi=120)
    if prev[0] > a.tol:
        print(f"\nFAIL: u_theta error {prev[0]:.2e} above {a.tol}")
        sys.exit(1)


if __name__ == "__main__":
    main()
