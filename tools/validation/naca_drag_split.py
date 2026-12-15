#!/usr/bin/env python3
"""Pressure / friction split of the drag of a closed airfoil from a cfd2d surface CSV.

  python3 tools/validation/naca_drag_split.py RUN_surface.csv ALPHA_DEG [RUN_summary.txt]

Face lengths come from the distances between neighbouring face centres (closed loop, ordered); the
pressure force is -sum Cp n ds with n the outward (into the fluid) unit normal of the CSV. The friction
part is CD - CDp when a summary file with the solver's CD is given (no sign convention needed for Cf).
"""
import csv
import math
import sys


def main():
    rows = list(csv.DictReader(open(sys.argv[1])))
    a = math.radians(float(sys.argv[2]))
    x = [float(r["x"]) for r in rows]
    y = [float(r["y"]) for r in rows]
    n = len(rows)
    fx = fy = 0.0
    for k, r in enumerate(rows):
        kp, km = (k + 1) % n, (k - 1) % n
        ds = 0.5 * (math.hypot(x[kp] - x[k], y[kp] - y[k]) + math.hypot(x[k] - x[km], y[k] - y[km]))
        cp = float(r["Cp"])
        fx -= cp * float(r["nx"]) * ds
        fy -= cp * float(r["ny"]) * ds
    cdp = fx * math.cos(a) + fy * math.sin(a)
    clp = -fx * math.sin(a) + fy * math.cos(a)
    out = f"CDp {cdp:.6f}  CLp {clp:.6f}"
    if len(sys.argv) > 3:
        s = dict(l.split()[:2] for l in open(sys.argv[3]) if len(l.split()) >= 2)
        cd = float(s["cd"])
        out += f"  CD {cd:.6f}  CDf {cd - cdp:.6f}"
    print(out)


if __name__ == "__main__":
    main()
