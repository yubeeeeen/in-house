#!/usr/bin/env python3
"""Independent lift reference for the subsonic NACA 0012 Euler case.

Incompressible lift from a linear-strength vortex panel method (Kuethe & Chow), converged in the
number of panels, then corrected for compressibility with Prandtl-Glauert (CL = CL0 / beta) and
Karman-Tsien (applied to the surface Cp, then integrated). For M = 0.5 and a thin, shock-free
airfoil both corrections should bracket the Euler result within about 1 %.

usage: panel_naca0012.py [--alpha 1.25] [--mach 0.5]
"""
import argparse
import math

import numpy as np


def naca0012(n):
    # n panels, cosine clustered, clockwise from the trailing edge (lower surface first), sharp TE
    t = np.linspace(0.0, 2.0 * math.pi, n + 1)
    x = 0.5 * (1.0 + np.cos(t))
    yt = 0.6 * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    y = -np.sign(np.sin(t)) * yt
    y[0] = y[-1] = 0.0
    return x, y


def vortex_panel(x, y, alpha):
    """Linear vortex panel method; returns control points, Cp and CL (chord 1)."""
    n = len(x) - 1
    xc, yc = 0.5 * (x[:-1] + x[1:]), 0.5 * (y[:-1] + y[1:])
    s = np.hypot(np.diff(x), np.diff(y))
    th = np.arctan2(np.diff(y), np.diff(x))
    cn1 = np.zeros((n, n)); cn2 = np.zeros((n, n)); ct1 = np.zeros((n, n)); ct2 = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                cn1[i, j], cn2[i, j], ct1[i, j], ct2[i, j] = -1.0, 1.0, 0.5 * math.pi, 0.5 * math.pi
                continue
            A = -(xc[i] - x[j]) * math.cos(th[j]) - (yc[i] - y[j]) * math.sin(th[j])
            B = (xc[i] - x[j]) ** 2 + (yc[i] - y[j]) ** 2
            C = math.sin(th[i] - th[j])
            D = math.cos(th[i] - th[j])
            E = (xc[i] - x[j]) * math.sin(th[j]) - (yc[i] - y[j]) * math.cos(th[j])
            F = math.log(1.0 + s[j] * (s[j] + 2.0 * A) / B)
            G = math.atan2(E * s[j], B + A * s[j])
            P = (xc[i] - x[j]) * math.sin(th[i] - 2.0 * th[j]) + (yc[i] - y[j]) * math.cos(th[i] - 2.0 * th[j])
            Q = (xc[i] - x[j]) * math.cos(th[i] - 2.0 * th[j]) - (yc[i] - y[j]) * math.sin(th[i] - 2.0 * th[j])
            cn2[i, j] = D + 0.5 * Q * F / s[j] - (A * C + D * E) * G / s[j]
            cn1[i, j] = 0.5 * D * F + C * G - cn2[i, j]
            ct2[i, j] = C + 0.5 * P * F / s[j] + (A * D - C * E) * G / s[j]
            ct1[i, j] = 0.5 * C * F - D * G - ct2[i, j]
    An = np.zeros((n + 1, n + 1)); At = np.zeros((n, n + 1))
    An[:n, 0] = cn1[:, 0]; An[:n, n] = cn2[:, n - 1]
    At[:, 0] = ct1[:, 0]; At[:, n] = ct2[:, n - 1]
    for j in range(1, n):
        An[:n, j] = cn1[:, j] + cn2[:, j - 1]
        At[:, j] = ct1[:, j] + ct2[:, j - 1]
    An[n, 0] = An[n, n] = 1.0  # Kutta condition
    rhs = np.concatenate([np.sin(th - alpha), [0.0]])
    g = np.linalg.solve(An, rhs)
    vt = np.cos(th - alpha) + At @ g
    cp = 1.0 - vt**2
    return xc, yc, s, th, cp, integrate_cl(cp, s, th, alpha)


def integrate_cl(cp, s, th, alpha):
    # force = -sum cp n ds, outward normal of a clockwise contour n = (-sin th, cos th)
    fx = np.sum(cp * s * np.sin(th))
    fy = np.sum(-cp * s * np.cos(th))
    return -fx * math.sin(alpha) + fy * math.cos(alpha)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alpha", type=float, default=1.25)
    ap.add_argument("--mach", type=float, default=0.5)
    a = ap.parse_args()
    alpha = math.radians(a.alpha)
    beta = math.sqrt(1.0 - a.mach**2)
    print("| panels | CL (incompressible) | CL Prandtl-Glauert | CL Karman-Tsien |")
    print("|---:|---:|---:|---:|")
    for n in (100, 200, 400, 800):
        x, y = naca0012(n)
        xc, yc, s, th, cp, cl0 = vortex_panel(x, y, alpha)
        cp_kt = cp / (beta + a.mach**2 / (1.0 + beta) * 0.5 * cp)
        print(f"| {n} | {cl0:.5f} | {cl0 / beta:.5f} | {integrate_cl(cp_kt, s, th, alpha):.5f} |")


if __name__ == "__main__":
    main()
