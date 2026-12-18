#!/usr/bin/env python3
"""Grid generators for the validation cases (2D Plot3D, single block, ASCII).

  naca0012 : O-grid around the NACA 0012 airfoil (sharp trailing edge, chord 1)
  wedge    : channel with a compression ramp on the lower wall
  cavity   : unit square, nodes clustered towards all four walls (tanh)
  plate    : flat plate domain, x clustered at the leading edge, y at the wall
  wavy     : smooth, non-orthogonal grid on [0,1]^2 for the MMS metric test
  annulus  : O-grid between circles r1 < r2 (Taylor-Couette; cylinder in a far field with --wall)

usage:
  make_grids.py naca0012 OUT.p3d [--ni 256 --nj 128 --radius 100 --wall 2e-3]
  make_grids.py wedge OUT.p3d [--ni 120 --nj 80 --angle 10]
  make_grids.py cavity OUT.p3d [--n 128 --beta 1.5]
  make_grids.py plate OUT.p3d [--ni 120 --nj 80 --wall 2e-4]
  make_grids.py wavy OUT.p3d [--n 32 --amp 0.05]
  make_grids.py annulus OUT.p3d [--ni 128 --nj 32 --r1 1 --r2 2 --wall 0 --half]
                (wall > 0: first radial spacing; --half: upper half, symmetry planes at imin/imax)
Node counts are cells + 1.
"""
import argparse
import math
import sys

import numpy as np


def write_p3d(path, x, y):
    """x, y: arrays of shape (nj+1, ni+1) (i fastest when flattened)."""
    nj1, ni1 = x.shape
    with open(path, "w") as f:
        f.write(f"1\n{ni1} {nj1}\n")
        np.savetxt(f, x.reshape(-1), fmt="%.16e")
        np.savetxt(f, y.reshape(-1), fmt="%.16e")
    area = cell_areas(x, y)
    print(f"{path}: {ni1 - 1} x {nj1 - 1} cells, min area {area.min():.3e}, max/min {area.max() / area.min():.3e}")
    if area.min() <= 0:
        sys.exit("non-positive cell area: grid is folded or clockwise")


def cell_areas(x, y):
    # shoelace on (i,j),(i+1,j),(i+1,j+1),(i,j+1)
    x1, x2, x3, x4 = x[:-1, :-1], x[:-1, 1:], x[1:, 1:], x[1:, :-1]
    y1, y2, y3, y4 = y[:-1, :-1], y[:-1, 1:], y[1:, 1:], y[1:, :-1]
    return 0.5 * ((x1 * y2 - x2 * y1) + (x2 * y3 - x3 * y2) + (x3 * y4 - x4 * y3) + (x4 * y1 - x1 * y4))


def geometric(n, first, total):
    """n intervals summing to `total` with first interval `first` (growth ratio by bisection)."""
    if abs(first * n - total) < 1e-14 * total:
        return np.linspace(0.0, total, n + 1)
    lo, hi = (1.0 + 1e-12, 10.0) if first * n < total else (1e-6, 1.0 - 1e-12)
    for _ in range(200):
        r = 0.5 * (lo + hi)
        # r**n overflows for large n with r near the upper bracket: the sum is then larger than any total
        s = math.inf if n * math.log(r) > 700.0 else first * (r**n - 1.0) / (r - 1.0)
        if (s > total) == (first * n < total):
            hi = r
        else:
            lo = r
    d = first * r ** np.arange(n)
    return np.concatenate([[0.0], np.cumsum(d) * total / d.sum()])


def tanh_two_sided(n, beta):
    """n intervals on [0,1], clustered at both ends; beta = 0 is uniform."""
    s = np.linspace(0.0, 1.0, n + 1)
    if beta == 0:
        return s
    return 0.5 * (1.0 + np.tanh(beta * (2.0 * s - 1.0)) / math.tanh(beta))


def naca0012_y(x):
    # sharp trailing edge (last coefficient -0.1036, as in the NASA TMR / Vassberg-Jameson definition)
    return 0.6 * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)


def naca0012(a):
    ni = a.ni
    # surface parameter: theta in [0, 2 pi), x = (1 + cos theta)/2 clusters at LE and TE.
    # i = 0 at the trailing edge, running clockwise (lower surface first) so that +i x +j is out of the plane
    # with j pointing away from the body.
    t = np.linspace(0.0, 2.0 * math.pi, ni + 1)
    xs = 0.5 * (1.0 + np.cos(t))
    ys = -np.sign(np.sin(t)) * naca0012_y(xs)
    ys[0] = ys[-1] = 0.0
    # outward normals: perpendicular to the surface tangent
    dx, dy = np.gradient(xs), np.gradient(ys)
    dx[0] = dx[-1] = 0.5 * (dx[1] + dx[-2])
    dy[0] = dy[-1] = 0.5 * (dy[1] + dy[-2])
    nrm = np.hypot(dx, dy)
    nx, ny = -dy / nrm, dx / nrm
    nx[0] = nx[-1] = 1.0  # trailing edge: bisector
    ny[0] = ny[-1] = 0.0
    # outer circle: points at the same angle as the surface parameter, centre at mid chord
    cx, cy = 0.5 + a.radius * np.cos(-t), a.radius * np.sin(-t)
    # radial distribution: first spacing `wall`, total distance varies per i, so use a normalized stretch
    d = geometric(a.nj, a.wall, a.radius) / a.radius  # in [0, 1]
    x = np.empty((a.nj + 1, ni + 1))
    y = np.empty_like(x)
    for j, s in enumerate(d):
        # blend: near the wall march along the normal, far away go straight to the circle
        dist = s * a.radius
        w = math.exp(-dist / a.blend)
        px_n, py_n = xs + dist * nx, ys + dist * ny
        px_r, py_r = (1.0 - s) * xs + s * cx, (1.0 - s) * ys + s * cy
        x[j] = w * px_n + (1.0 - w) * px_r
        y[j] = w * py_n + (1.0 - w) * py_r
    x[:, -1], y[:, -1] = x[:, 0], y[:, 0]
    # Laplace smoothing away from the wall layers removes kinks from the blend
    for _ in range(a.smooth):
        x[2:-1, 1:-1] = 0.25 * (x[1:-2, 1:-1] + x[3:, 1:-1] + x[2:-1, :-2] + x[2:-1, 2:]) * 0.5 + 0.5 * x[2:-1, 1:-1]
        y[2:-1, 1:-1] = 0.25 * (y[1:-2, 1:-1] + y[3:, 1:-1] + y[2:-1, :-2] + y[2:-1, 2:]) * 0.5 + 0.5 * y[2:-1, 1:-1]
    write_p3d(a.out, x, y)


def naca0012c(a):
    """C-grid: i runs from the lower wake outlet to the trailing edge, around the airfoil (lower surface,
    leading edge, upper surface) and back along the upper wake; j from the surface / wake line outwards.
    Node (i, 0) and node (ni - i, 0) coincide on the wake line (bc = jmin cut 0 n_wake, cut ni-n_wake ni)."""
    nw, na, nj = a.nwake, a.nair, a.nj
    # airfoil: cosine clustering at LE and TE, from TE (lower) to TE (upper), clockwise as for the O-grid
    t = np.linspace(0.0, 2.0 * math.pi, na + 1)
    xa = 0.5 * (1.0 + np.cos(t))
    ya = -np.sign(np.sin(t)) * naca0012_y(xa)
    ya[0] = ya[-1] = 0.0
    # wake: from the TE to x = 1 + xfar, first spacing = airfoil spacing at the TE
    ds_te = xa[0] - xa[1]
    xw = 1.0 + geometric(nw, ds_te, a.xfar)
    xs = np.concatenate([xw[::-1], xa[1:-1], xw])
    ys = np.concatenate([np.zeros(nw + 1), ya[1:-1], np.zeros(nw + 1)])
    ni = len(xs) - 1
    # unit normals pointing away from the body (+j); on the lower wake -y, upper wake +y
    dx, dy = np.gradient(xs), np.gradient(ys)
    nrm = np.hypot(dx, dy)
    nx, ny = -dy / nrm, dx / nrm
    nx[: nw + 1], ny[: nw + 1] = 0.0, -1.0
    nx[ni - nw :], ny[ni - nw :] = 0.0, 1.0
    # near the sharp trailing edge the surface normals lean towards +x; clamp them to vertical so that
    # the grid lines run parallel to the wake lines there instead of crossing them
    nx[nw : ni - nw + 1] = np.minimum(nx[nw : ni - nw + 1], 0.0)
    l = np.hypot(nx, ny)
    nx, ny = nx / l, ny / l
    # outer boundary: semicircle of radius R around (1, 0) in front, lines y = -R / +R behind. Airfoil nodes
    # go to the angle halfway between their normal angle and their arc-length fraction (strictly monotonic,
    # no coincident outer nodes where the clamped normals are parallel); wake nodes straight down / up.
    R = a.radius
    sa = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(xs[nw : ni - nw + 1]), np.diff(ys[nw : ni - nw + 1])))])
    th_arc = -0.5 * math.pi - math.pi * sa / sa[-1]
    th_nrm = np.unwrap(np.arctan2(ny[nw : ni - nw + 1], nx[nw : ni - nw + 1]))
    th_nrm += 2 * math.pi * np.round((th_arc[0] - th_nrm[0]) / (2 * math.pi))
    th = 0.5 * (th_arc + th_nrm)
    xo = np.empty_like(xs)
    yo = np.empty_like(xs)
    xo[: nw + 1], yo[: nw + 1] = xs[: nw + 1], -R
    xo[ni - nw :], yo[ni - nw :] = xs[ni - nw :], R
    xo[nw : ni - nw + 1], yo[nw : ni - nw + 1] = 1.0 + R * np.cos(th), R * np.sin(th)
    # lines: along the normal up to distance Dn from the wall (orthogonal boundary layer cells), then
    # straight to the outer node. First spacing: the wall value on the airfoil; on the wake line it grows
    # with the streamwise spacing, ds1 >= dx / max_ar (no 1e7 aspect ratios in the far wake)
    Dn = a.normal_layer
    qx, qy = xs + Dn * nx, ys + Dn * ny
    dxs = np.gradient(xs)
    ds1 = np.full(ni + 1, a.wall)
    wake = np.r_[: nw + 1, ni - nw : ni + 1]
    ds1[wake] = np.maximum(a.wall, np.abs(dxs[wake]) / a.max_ar)
    x = np.empty((nj + 1, ni + 1))
    y = np.empty_like(x)
    for i in range(ni + 1):
        d = geometric(nj, ds1[i], R)
        f = np.clip((d - Dn) / (R - Dn), 0.0, None)
        near = d <= Dn
        x[:, i] = np.where(near, xs[i] + d * nx[i], qx[i] + f * (xo[i] - qx[i]))
        y[:, i] = np.where(near, ys[i] + d * ny[i], qy[i] + f * (yo[i] - qy[i]))
    # the wake cut: both sides share the j = 0 nodes exactly
    x[0, ni - nw :] = x[0, nw::-1]
    y[0, ni - nw :] = y[0, nw::-1]
    write_p3d(a.out, x, y)
    print(f"  {ni} x {nj} cells: wake {nw} cells per side (cut 0 {nw} and {ni - nw} {ni}), airfoil {na} cells")


def wedge(a):
    xs = np.linspace(0.0, a.length, a.ni + 1)
    ramp = np.where(xs > a.corner, (xs - a.corner) * math.tan(math.radians(a.angle)), 0.0)
    s = np.linspace(0.0, 1.0, a.nj + 1)
    x = np.tile(xs, (a.nj + 1, 1))
    y = ramp[None, :] + s[:, None] * (a.height - ramp[None, :])
    write_p3d(a.out, x, y)


def cavity(a):
    s = tanh_two_sided(a.n, a.beta)
    x, y = np.meshgrid(s, s)
    write_p3d(a.out, x, y)


def plate(a):
    # x: [x0, length], the plate starts at x = 0; clustered towards the leading edge from both sides
    n_up = a.nup if a.nup > 0 else a.ni // 5
    up = -geometric(n_up, a.le, -a.x0)[::-1]  # x0 .. 0
    down = geometric(a.ni - n_up, a.le, a.length)  # 0 .. length
    xs = np.concatenate([up[:-1], down])
    ys = geometric(a.nj, a.wall, a.height)
    x, y = np.meshgrid(xs, ys)
    write_p3d(a.out, x, y)
    print(f"  plate starts at i = {n_up} (x = {xs[n_up]:.3g})")


def wavy(a):
    s = np.linspace(0.0, 1.0, a.n + 1)
    X, Y = np.meshgrid(s, s)
    x = X + a.amp * np.sin(2 * math.pi * X) * np.sin(2 * math.pi * Y)
    y = Y + a.amp * np.sin(2 * math.pi * X) * np.sin(2 * math.pi * Y) * 0.8
    write_p3d(a.out, x, y)


def annulus(a):
    # i runs clockwise (theta decreasing) so that +i x +j (j outward) points out of the plane;
    # the last i-line repeats the first (periodic O-grid)
    # --half: upper half (theta from pi down to 0), i-boundaries on the x-axis (symmetry planes)
    th = math.pi - np.linspace(0.0, math.pi, a.ni + 1) if a.half else -np.linspace(0.0, 2.0 * math.pi, a.ni + 1)
    if not a.half:
        # --rotate: turns the grid by this fraction of a cell, so that it is not mirror-symmetric about the
        # x-axis (a symmetric grid keeps a symmetric wake for a long time before vortex shedding starts)
        th = th - a.rotate * 2.0 * math.pi / a.ni
    r = a.r1 + (geometric(a.nj, a.wall, a.r2 - a.r1) if a.wall > 0 else np.linspace(0.0, a.r2 - a.r1, a.nj + 1))
    x = r[:, None] * np.cos(th)[None, :]
    y = r[:, None] * np.sin(th)[None, :]
    if not a.half:
        x[:, -1], y[:, -1] = x[:, 0], y[:, 0]
    else:
        y[:, 0] = y[:, -1] = 0.0
    write_p3d(a.out, x, y)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="kind", required=True)
    p = sub.add_parser("naca0012")
    p.add_argument("out")
    p.add_argument("--ni", type=int, default=256)
    p.add_argument("--nj", type=int, default=128)
    p.add_argument("--radius", type=float, default=100.0)
    p.add_argument("--wall", type=float, default=2e-3)
    p.add_argument("--blend", type=float, default=0.3)
    p.add_argument("--smooth", type=int, default=0)
    p.set_defaults(fn=naca0012)
    p = sub.add_parser("naca0012c")
    p.add_argument("out")
    p.add_argument("--nair", type=int, default=256)
    p.add_argument("--nwake", type=int, default=64)
    p.add_argument("--nj", type=int, default=128)
    p.add_argument("--radius", type=float, default=100.0)
    p.add_argument("--xfar", type=float, default=100.0)
    p.add_argument("--wall", type=float, default=2e-6)
    p.add_argument("--normal-layer", dest="normal_layer", type=float, default=0.05)
    p.add_argument("--max-ar", dest="max_ar", type=float, default=1000.0, help="wake cells: dx / dy at the cut")
    p.set_defaults(fn=naca0012c)
    p = sub.add_parser("wedge")
    p.add_argument("out")
    p.add_argument("--ni", type=int, default=120)
    p.add_argument("--nj", type=int, default=80)
    p.add_argument("--angle", type=float, default=10.0)
    p.add_argument("--corner", type=float, default=0.25)
    p.add_argument("--length", type=float, default=1.5)
    p.add_argument("--height", type=float, default=1.2)
    p.set_defaults(fn=wedge)
    p = sub.add_parser("cavity")
    p.add_argument("out")
    p.add_argument("--n", type=int, default=128)
    p.add_argument("--beta", type=float, default=1.5)
    p.set_defaults(fn=cavity)
    p = sub.add_parser("plate")
    p.add_argument("out")
    p.add_argument("--ni", type=int, default=120)
    p.add_argument("--nj", type=int, default=80)
    p.add_argument("--x0", type=float, default=-0.5)
    p.add_argument("--le", type=float, default=2e-3)
    p.add_argument("--wall", type=float, default=2e-4)
    p.add_argument("--height", type=float, default=1.0)
    p.add_argument("--length", type=float, default=1.0)
    p.add_argument("--nup", type=int, default=0, help="cells upstream of the plate (default ni/5)")
    p.set_defaults(fn=plate)
    p = sub.add_parser("wavy")
    p.add_argument("out")
    p.add_argument("--n", type=int, default=32)
    p.add_argument("--amp", type=float, default=0.05)
    p.set_defaults(fn=wavy)
    p = sub.add_parser("annulus")
    p.add_argument("out")
    p.add_argument("--ni", type=int, default=128)
    p.add_argument("--nj", type=int, default=32)
    p.add_argument("--r1", type=float, default=1.0)
    p.add_argument("--r2", type=float, default=2.0)
    p.add_argument("--wall", type=float, default=0.0)
    p.add_argument("--rotate", type=float, default=0.0, help="turn by this fraction of a cell (full annulus)")
    p.add_argument("--half", action="store_true")
    p.set_defaults(fn=annulus)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
