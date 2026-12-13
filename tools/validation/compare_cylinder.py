#!/usr/bin/env python3
"""Inviscid flow around a circular cylinder (upper half, symmetry planes): grid convergence checks.

  CD        d'Alembert: zero drag; the numerical drag is entropy-generated and must vanish with the grid
  entropy   RMS and max of |s / s_inf - 1| over the wall cells, s = p / rho^gamma (the max sits in the
            corner cell at the rear stagnation point, wall and symmetry plane, and does not converge)
  symmetry  front-back: max |Cp(theta) - Cp(pi - theta)| along the wall
  CL_half   vertical force on the upper half / (q D): incompressible potential flow gives 5/3;
            Richardson extrapolation of the grid sequence
  Cp        compared with 1 - 4 sin^2(theta) under the Karman-Tsien correction (an approximation:
            reported, not tested)

usage: compare_cylinder.py PREFIX [PREFIX ...] --mach 0.2 [--plot f.png]
       (reads PREFIX_summary.txt, PREFIX_surface.csv, PREFIX_cells.csv)
Exit code 1 if CD of the last grid exceeds --tol-cd (default 1e-3) or CD does not decrease.
"""
import argparse
import csv
import math
import sys

import numpy as np

G = 1.4


def karman_tsien(cp0, m):
    b = math.sqrt(1 - m * m)
    return cp0 / (b + m * m / (1 + b) * cp0 / 2)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("prefix", nargs="+")
    ap.add_argument("--mach", type=float, required=True)
    ap.add_argument("--tol-cd", type=float, default=1e-3)
    ap.add_argument("--plot")
    a = ap.parse_args()
    q = 0.5 * a.mach**2  # rho_inf = 1
    pinf = 1 / G
    print("| grid | iterations | CD | order | entropy RMS | order | entropy max | symmetry error | CL (half) | Cp_min |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    prev, rows, cls = None, [], []
    for pre in a.prefix:
        s = {k: float(v) for k, v in (l.split() for l in open(pre + "_summary.txt"))}
        surf = list(csv.DictReader(open(pre + "_surface.csv")))
        x = np.array([float(r["x"]) for r in surf]); y = np.array([float(r["y"]) for r in surf])
        cp = np.array([float(r["Cp"]) for r in surf])
        th = np.arctan2(y, x)
        cells = list(csv.DictReader(open(pre + "_cells.csv")))
        wall = [r for r in cells if int(r["j"]) == 0]
        errs = np.array([abs(float(r["p"]) / float(r["rho"]) ** G / pinf - 1) for r in wall])
        ent, entmax = math.sqrt((errs**2).mean()), errs.max()
        order = np.argsort(th)
        cpi = np.interp(math.pi - th, th[order], cp[order])
        sym = np.max(np.abs(cp - cpi))
        ni = len(surf)
        o_cd = o_s = ""
        if prev:
            o_cd = f"{math.log(prev[0] / s['cd']) / math.log(ni / prev[2]):.2f}"
            o_s = f"{math.log(prev[1] / ent) / math.log(ni / prev[2]):.2f}"
        print(f"| {pre.split('/')[-1]} | {int(s['iterations'])} | {s['cd']:.2e} | {o_cd} | {ent:.2e} | {o_s} | {entmax:.1e} | {sym:.1e} | "
              f"{s['cl']:.5f} | {cp.min():.4f} |")
        rows.append((pre, th, cp))
        cls.append(s["cl"])
        cd_dec = prev is None or s["cd"] < prev[0]
        prev = (s["cd"], ent, ni)
    if len(cls) >= 3:
        f1, f2, f3 = cls[-3:]
        if (f2 - f1) * (f3 - f2) > 0:
            p = math.log(abs((f2 - f1) / (f3 - f2))) / math.log(2)
            print(f"\nCL (half) Richardson: order {p:.2f}, extrapolated {f3 + (f3 - f2) / (2**p - 1):.5f}"
                  f" (incompressible potential flow 5/3 = 1.66667)")
    cpmin_kt = karman_tsien(-3.0, a.mach)
    print(f"Cp_min: potential flow -3, Karman-Tsien at M = {a.mach}: {cpmin_kt:.4f}")
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6, 4.5))
        t = np.linspace(0, math.pi, 200)
        cp0 = 1 - 4 * np.sin(t) ** 2
        ax.plot(np.degrees(t), cp0, "k:", label="potential (incompressible)")
        ax.plot(np.degrees(t), [karman_tsien(c, a.mach) for c in cp0], "k-", label="Karman-Tsien")
        for pre, th, cp in rows:
            ax.plot(np.degrees(th), cp, ".", ms=3, label=pre.split("/")[-1])
        ax.set_xlabel("theta [deg] (0 = rear)"); ax.set_ylabel("Cp"); ax.invert_yaxis(); ax.grid(alpha=0.3)
        ax.legend(fontsize=8); ax.set_title(f"Cylinder, inviscid, M = {a.mach}")
        fig.tight_layout(); fig.savefig(a.plot, dpi=120)
    if prev[0] > a.tol_cd or not cd_dec:
        print("\nFAIL: drag not converging to zero")
        sys.exit(1)


if __name__ == "__main__":
    main()
