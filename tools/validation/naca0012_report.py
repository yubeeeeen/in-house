#!/usr/bin/env python3
"""Grid-convergence table and Cp plot for the NACA 0012 Euler cases.

Reads cases/naca0012_euler/{subsonic,transonic}_{128x64,256x128,512x256}_summary.txt and _surface.csv,
prints Markdown tables (CL, CD, CM per grid, Richardson extrapolation from the two finest grids with
the observed order) and writes a Cp plot.

usage: naca0012_report.py [--dir cases/naca0012_euler] [--plot cases/naca0012_euler/cp.png]
"""
import argparse
import csv
import math
from pathlib import Path

GRIDS = ["128x64", "256x128", "512x256"]


def summary(path):
    return {k: float(v) for k, v in (line.split() for line in Path(path).read_text().splitlines())}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default="cases/naca0012_euler")
    ap.add_argument("--plot", default=None)
    a = ap.parse_args()
    d = Path(a.dir)
    for case in ("subsonic", "transonic"):
        rows = [(g, summary(d / f"{case}_{g}_summary.txt")) for g in GRIDS if (d / f"{case}_{g}_summary.txt").exists()]
        print(f"\n### {case}\n\n| grid | iterations | final residual | CL | CD [counts] | CM |\n|---|---:|---:|---:|---:|---:|")
        for g, s in rows:
            print(f"| {g} | {int(s['iterations'])} | {s['residual']:.1e} | {s['cl']:.5f} | {1e4 * s['cd']:.2f} | {s['cm']:.5f} |")
        if len(rows) == 3:
            for key in ("cl", "cd"):
                f1, f2, f3 = (s[key] for _, s in rows)
                if (f2 - f1) * (f3 - f2) > 0 and f3 != f2:
                    p = math.log(abs((f2 - f1) / (f3 - f2))) / math.log(2)
                    ext = f3 + (f3 - f2) / (2**p - 1)
                    scale = 1e4 if key == "cd" else 1.0
                    print(f"\nRichardson ({key.upper()}): observed order {p:.2f}, extrapolated {scale * ext:.5f}"
                          + (" counts" if key == "cd" else ""))
                else:
                    print(f"\n{key.upper()}: not monotone over the three grids (no extrapolation)")
    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
        for k, case in enumerate(("subsonic", "transonic")):
            for g in GRIDS:
                f = d / f"{case}_{g}_surface.csv"
                if not f.exists():
                    continue
                r = list(csv.DictReader(open(f)))
                ax[k].plot([float(x["x"]) for x in r], [float(x["Cp"]) for x in r], "-", lw=1, label=g)
            ax[k].invert_yaxis()
            ax[k].set_xlabel("x / c"); ax[k].set_ylabel("Cp"); ax[k].grid(alpha=0.3); ax[k].legend()
            ax[k].set_title({"subsonic": "M = 0.5, alpha = 1.25", "transonic": "M = 0.8, alpha = 1.25"}[case])
        fig.suptitle("NACA 0012, Euler")
        fig.tight_layout()
        fig.savefig(a.plot, dpi=120)


if __name__ == "__main__":
    main()
