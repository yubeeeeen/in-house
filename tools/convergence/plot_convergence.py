#!/usr/bin/env python3
"""Compare residual histories on the same axes.
usage: python3 plot_convergence.py out.png label1=hist1.csv label2=hist2.csv ...
Writes residual vs iteration and vs wall time, and prints iterations/evaluations/time to the last residual.
"""
import csv, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out, specs = sys.argv[1], sys.argv[2:]
fig, ax = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
print("| case | iterations | residual evals | wall [s] |\n|---|---:|---:|---:|")
for spec in specs:
    label, path = spec.split("=", 1)
    rows = list(csv.DictReader(open(path)))
    it = [int(r["iteration"]) for r in rows]
    res = [float(r["residual"]) for r in rows]
    t = [float(r["wall_seconds"]) for r in rows]
    ax[0].semilogy(it, res, label=label)
    ax[1].semilogy(t, res, label=label)
    print(f"| {label} | {it[-1]} | {rows[-1]['residual_evaluations']} | {t[-1]:.2f} |")
ax[0].set_xlabel("iteration"); ax[1].set_xlabel("wall time [s]"); ax[0].set_ylabel("RMS residual")
for a in ax: a.grid(alpha=0.3, which="both")
ax[0].legend(); fig.tight_layout(); fig.savefig(out, dpi=140)
