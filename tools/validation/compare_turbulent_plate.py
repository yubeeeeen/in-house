#!/usr/bin/env python3
"""Turbulent flat plate (cases/turbulent_plate): Cf, CD and the velocity profile in wall units.

usage: compare_turbulent_plate.py RUN_BASE [RUN_BASE ...] [--x 0.97] [--mach 0.2 --re 5e6 --s 0.3678]

RUN_BASE: output base of a cfd2d run (reads BASE_surface.csv, BASE_cells.csv, BASE_summary.txt).
Prints Cf at x, CD per unit plate length (CD / 2), the u+ deviation from u+ = y+ in the viscous sublayer
(y+ < 5), and a least-squares fit u+ = ln(y+)/kappa + B over the log layer (50 < y+ < 0.1 delta+), which
SA is calibrated to reproduce with kappa = 0.41; and nu~/(kappa u_tau y) there (= 1 in SA's log layer).
"""
import argparse
import csv
import math

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--x", type=float, default=0.97)
    ap.add_argument("--mach", type=float, default=0.2)
    ap.add_argument("--re", type=float, default=5e6)
    ap.add_argument("--s", type=float, default=0.3678, help="Sutherland S / T_inf")
    ap.add_argument("--gamma", type=float, default=1.4)
    a = ap.parse_args()
    mu_ref = a.mach / a.re
    q = 0.5 * a.mach ** 2

    def mu(T):
        return mu_ref * T ** 1.5 * (1 + a.s) / (T + a.s)

    print("| run | Cf(x=%.2f) | CD (per unit length) | max du+ (y+ < 5) | log fit kappa | log fit B | nu~/(kappa u_tau y) | y+ of 1st cell |" % a.x)
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    for base in a.runs:
        surf = [r for r in csv.DictReader(open(base + "_surface.csv")) if float(r["x"]) > 0]
        xs = np.array([float(r["x"]) for r in surf])
        cf = np.array([float(r["Cf"]) for r in surf])
        cf_x = float(np.interp(a.x, xs, cf))
        summ = dict(l.split() for l in open(base + "_summary.txt") if len(l.split()) == 2)
        cd = float(summ["cd"]) / 2.0
        cells = list(csv.DictReader(open(base + "_cells.csv")))
        # the i column closest to x
        icol = min({int(r["i"]): abs(float(r["x"]) - a.x) for r in cells}.items(), key=lambda t: t[1])[0]
        col = sorted((r for r in cells if int(r["i"]) == icol), key=lambda r: int(r["j"]))
        w = col[0]
        rho_w = float(w["rho"])
        T_w = a.gamma * float(w["p"]) / rho_w
        tau = cf_x * q
        ut = math.sqrt(tau / rho_w)
        nu_w = mu(T_w) / rho_w
        u_e = max(float(r["u"]) for r in col)
        delta = next(float(r["y"]) for r in col if float(r["u"]) >= 0.99 * u_e)
        dplus = delta * ut / nu_w
        sub = 0.0
        lx, ly, ratio = [], [], []
        for r in col:
            yp = float(r["y"]) * ut / nu_w
            up = float(r["u"]) / ut
            if yp < 5:
                sub = max(sub, abs(up - yp))
            elif 50 < yp < 0.1 * dplus:
                lx.append(math.log(yp))
                ly.append(up)
                ratio.append(float(r["nut"]) / (0.41 * ut * float(r["y"])))
        slope, B = np.polyfit(lx, ly, 1)
        yp1 = float(col[0]["y"]) * ut / nu_w
        print(f"| {base.split('/')[-1]} | {cf_x:.5e} | {cd:.5e} | {sub:.3f} | {1 / slope:.4f} | {B:.3f} | "
              f"{min(ratio):.3f}-{max(ratio):.3f} | {yp1:.2f} |")


if __name__ == "__main__":
    main()
