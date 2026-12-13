#!/usr/bin/env python3
"""Compare fully developed channel flows (periodic in x, walls at y = 0 and y = h = 1) with the
exact compressible solutions for constant mu and k = mu / (Pr (gamma - 1)) (T = a^2 = gamma p / rho,
c_p = 1 / (gamma - 1)):

  couette-iso   upper wall moving with U, both walls at T_w:
                u = U y,  T = T_w + Pr (gamma-1) U^2 / 2 * y (1 - y)
  couette-adia  lower wall adiabatic, upper wall moving with U at T_w:
                u = U y,  T = T_w + Pr (gamma-1) U^2 / 2 * (1 - y^2)
  poiseuille    walls at rest and at T_w, uniform body force G in x (= -dp/dx):
                u = G / (2 mu) y (1 - y),  T = T_w + G^2 (1 - (1 - 2y)^4) / (192 mu k)

The x-momentum and energy equations reduce to (mu u')' = -G and (k T' + u mu u')' = -G u, so the
profiles do not depend on the (unknown) pressure level. Viscous heating makes T non-trivial: it
checks the energy flux (u . tau and the heat flux) of the viscous discretisation.

usage: compare_channel.py KIND CELLS.csv [CELLS.csv ...] --mu MU [--U U] [--G G] [--pr 0.72] [--plot f.png]
Profiles are averaged over i. Errors: max |u - u_exact| / max u_exact and max |T - T_exact| / max (T - T_w).
With several files (grids refined by 2), the observed order is printed.
Exit code 1 if the finest-grid error exceeds --tol (default 1e-3).
"""
import argparse
import csv
import math
import sys
from collections import defaultdict


def exact(kind, y, a):
    g, pr, mu = a.gamma, a.pr, a.mu
    k = mu / (pr * (g - 1.0))
    if kind == "couette-iso":
        return a.U * y, a.Tw + pr * (g - 1.0) * a.U**2 / 2.0 * y * (1.0 - y)
    if kind == "couette-adia":
        return a.U * y, a.Tw + pr * (g - 1.0) * a.U**2 / 2.0 * (1.0 - y * y)
    s = 1.0 - 2.0 * y
    return a.G / (2.0 * mu) * y * (1.0 - y), a.Tw + a.G**2 * (1.0 - s**4) / (192.0 * mu * k)


def profile(path, gamma):
    acc = defaultdict(lambda: [0.0, 0.0, 0.0, 0])
    for r in csv.DictReader(open(path)):
        e = acc[int(r["j"])]
        e[0] += float(r["y"])
        e[1] += float(r["u"])
        e[2] += gamma * float(r["p"]) / float(r["rho"])
        e[3] += 1
    return [(e[0] / e[3], e[1] / e[3], e[2] / e[3]) for _, e in sorted(acc.items())]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("kind", choices=["couette-iso", "couette-adia", "poiseuille"])
    ap.add_argument("cells", nargs="+")
    ap.add_argument("--mu", type=float, required=True)
    ap.add_argument("--U", type=float, default=0.0)
    ap.add_argument("--G", type=float, default=0.0)
    ap.add_argument("--Tw", type=float, default=1.0)
    ap.add_argument("--pr", type=float, default=0.72)
    ap.add_argument("--gamma", type=float, default=1.4)
    ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("--plot")
    a = ap.parse_args()

    ys = [i / 200 for i in range(201)]
    umax = max(exact(a.kind, y, a)[0] for y in ys)
    dT = max(exact(a.kind, y, a)[1] - a.Tw for y in ys)
    print(f"{a.kind}: u_max = {umax:.6g}, T_max - T_w = {dT:.6g}\n")
    print("| cells in y | max error u / u_max | order | max error T / (T_max - T_w) | order |")
    print("|---:|---:|---:|---:|---:|")
    prev = None
    profiles = []
    for f in a.cells:
        prof = profile(f, a.gamma)
        profiles.append(prof)
        eu = max(abs(u - exact(a.kind, y, a)[0]) for y, u, _ in prof) / umax
        eT = max(abs(T - exact(a.kind, y, a)[1]) for y, _, T in prof) / dT
        ou = oT = ""
        if prev:
            r = len(prof) / prev[2]
            # an exact (linear) profile is reproduced to round-off / convergence level: no order
            ou = "exact" if max(eu, prev[0]) < 1e-6 else f"{math.log(prev[0] / eu) / math.log(r):.2f}"
            oT = "exact" if max(eT, prev[1]) < 1e-6 else f"{math.log(prev[1] / eT) / math.log(r):.2f}"
        print(f"| {len(prof)} | {eu:.2e} | {ou} | {eT:.2e} | {oT} |")
        prev = (eu, eT, len(prof))

    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(9, 4))
        ax[0].plot([exact(a.kind, y, a)[0] for y in ys], ys, "k-", label="exact")
        ax[1].plot([exact(a.kind, y, a)[1] for y in ys], ys, "k-", label="exact")
        for f, prof in zip(a.cells, profiles):
            ax[0].plot([p[1] for p in prof], [p[0] for p in prof], "o", ms=3, label=f"{len(prof)} cells")
            ax[1].plot([p[2] for p in prof], [p[0] for p in prof], "o", ms=3, label=f"{len(prof)} cells")
        ax[0].set_xlabel("u"); ax[1].set_xlabel("T = a^2")
        for x in ax:
            x.set_ylabel("y"); x.grid(alpha=0.3); x.legend(fontsize=8)
        fig.suptitle(a.kind)
        fig.tight_layout()
        fig.savefig(a.plot, dpi=120)
    if prev[0] > a.tol or prev[1] > a.tol:
        print(f"\nFAIL: finest-grid error above {a.tol}")
        sys.exit(1)


if __name__ == "__main__":
    main()
