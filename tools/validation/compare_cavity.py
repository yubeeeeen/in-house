#!/usr/bin/env python3
"""Compare a lid-driven cavity result (cfd2d OUTPUT_cells.csv) with Ghia, Ghia & Shin (1982), Re = 100.

u/U_lid along the vertical centreline x = 0.5 and v/U_lid along the horizontal centreline y = 0.5,
linearly interpolated from the two cell columns/rows next to the centreline.

usage: compare_cavity.py CELLS.csv --lid 0.1 [--plot out.png] [--tol 0.02]
Exit code 1 if the largest deviation exceeds --tol (in units of U_lid).
"""
import argparse
import csv
import sys

import numpy as np

# Ghia et al. (1982) Table I (u on x = 0.5) and Table II (v on y = 0.5), Re = 100
GHIA_U = [(1.0000, 1.00000), (0.9766, 0.84123), (0.9688, 0.78871), (0.9609, 0.73722), (0.9531, 0.68717),
          (0.8516, 0.23151), (0.7344, 0.00332), (0.6172, -0.13641), (0.5000, -0.20581), (0.4531, -0.21090),
          (0.2813, -0.15662), (0.1719, -0.10150), (0.1016, -0.06434), (0.0703, -0.04775), (0.0625, -0.04192),
          (0.0547, -0.03717), (0.0000, 0.00000)]
GHIA_V = [(1.0000, 0.00000), (0.9688, -0.05906), (0.9609, -0.07391), (0.9531, -0.08864), (0.9453, -0.10313),
          (0.9063, -0.16914), (0.8594, -0.22445), (0.8047, -0.24533), (0.5000, 0.05454), (0.2344, 0.17527),
          (0.2266, 0.17507), (0.1563, 0.16077), (0.0938, 0.12317), (0.0781, 0.10890), (0.0703, 0.10091),
          (0.0625, 0.09233), (0.0000, 0.00000)]


def load(path):
    rows = list(csv.DictReader(open(path)))
    ni = max(int(r["i"]) for r in rows) + 1
    nj = max(int(r["j"]) for r in rows) + 1
    get = lambda k: np.array([float(r[k]) for r in rows]).reshape(nj, ni)
    return get("x"), get("y"), get("u"), get("v")


def centreline(x, y, u, v):
    # columns straddling x = 0.5 (uniform in j for this tensor grid), rows straddling y = 0.5
    xc = x[0, :]
    i = np.searchsorted(xc, 0.5) - 1
    w = (0.5 - xc[i]) / (xc[i + 1] - xc[i])
    yu = y[:, i]
    uu = (1 - w) * u[:, i] + w * u[:, i + 1]
    yc = y[:, 0]
    j = np.searchsorted(yc, 0.5) - 1
    w = (0.5 - yc[j]) / (yc[j + 1] - yc[j])
    xv = x[j, :]
    vv = (1 - w) * v[j, :] + w * v[j + 1, :]
    return yu, uu, xv, vv


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cells")
    ap.add_argument("--lid", type=float, required=True)
    ap.add_argument("--plot")
    ap.add_argument("--tol", type=float, default=0.02)
    a = ap.parse_args()
    x, y, u, v = load(a.cells)
    yu, uu, xv, vv = centreline(x, y, u / a.lid, v / a.lid)
    # interior Ghia points only (walls are boundary values)
    du = [(yg, ug, np.interp(yg, yu, uu)) for yg, ug in GHIA_U if 0 < yg < 1]
    dv = [(xg, vg, np.interp(xg, xv, vv)) for xg, vg in GHIA_V if 0 < xg < 1]
    eu = max(abs(c - g) for _, g, c in du)
    ev = max(abs(c - g) for _, g, c in dv)
    print(f"cells: {x.shape[1]} x {x.shape[0]}")
    print(f"max |u - u_Ghia| = {eu:.4f} U_lid   (u_min: cfd2d {uu.min():.4f}, Ghia -0.21090)")
    print(f"max |v - v_Ghia| = {ev:.4f} U_lid   (v_max {vv.max():.4f} / v_min {vv.min():.4f}, Ghia 0.17527 / -0.24533)")
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(10, 4.5))
        ax[0].plot(uu, yu, "-", label="cfd2d")
        ax[0].plot([g for _, g in GHIA_U], [p for p, _ in GHIA_U], "o", mfc="none", label="Ghia et al. 1982")
        ax[0].set_xlabel("u / U_lid"); ax[0].set_ylabel("y"); ax[0].set_title("x = 0.5")
        ax[1].plot(xv, vv, "-", label="cfd2d")
        ax[1].plot([p for p, _ in GHIA_V], [g for _, g in GHIA_V], "o", mfc="none", label="Ghia et al. 1982")
        ax[1].set_xlabel("x"); ax[1].set_ylabel("v / U_lid"); ax[1].set_title("y = 0.5")
        for a_ in ax:
            a_.grid(alpha=0.3); a_.legend()
        fig.suptitle("Lid-driven cavity, Re = 100")
        fig.tight_layout()
        fig.savefig(a.plot, dpi=120)
    return 1 if max(eu, ev) > a.tol else 0


if __name__ == "__main__":
    sys.exit(main())
