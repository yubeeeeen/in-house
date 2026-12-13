#!/usr/bin/env python3
"""Sod shock tube: run sod1d for every limiter x reconstruction variable and check for oscillations.

Oscillation measure: total-variation excess TV(numerical) - TV(exact) of rho, u and p, relative
to TV(exact). The exact profiles are monotone (rho, p) or rise-and-fall (u), so any spurious
wiggle adds total variation. A case passes when the excess is <= --tol (default 1%) for all three.

Why not a pointwise monotonicity test: even the monotone first-order scheme shows a small
"start-up error" where the initial discontinuity sat (x = 0.5, about 0.4% of the jump in u).
It comes from the discrete Riemann problem itself, not from reconstruction, so the first-order
result is printed as the baseline.

usage:
  python3 tools/sod/run_sod.py [--exe build/sod1d] [--n 200] [--tol 0.01]
                               [--out verification/sod/results.md] [--plot verification/sod/sod.png]
"""
import argparse
import csv
import io
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GAMMA = 1.4
LEFT = (1.0, 0.0, 1.0)     # rho, u, p
RIGHT = (0.125, 0.0, 0.1)
X0, T_END = 0.5, 0.2

LIMITERS = ["minmod", "vanalbada", "venkat"]
VARIABLES = ["primitive", "characteristic"]


# ---------------------------------------------------------------------------------------------
# exact Riemann solver (Toro, "Riemann Solvers and Numerical Methods for Fluid Dynamics", ch. 4)
# ---------------------------------------------------------------------------------------------
def _f(p, rho_k, p_k, a_k):
    """pressure function f_K(p) and its derivative for one side"""
    if p > p_k:  # shock
        A = 2.0 / ((GAMMA + 1.0) * rho_k)
        B = (GAMMA - 1.0) / (GAMMA + 1.0) * p_k
        s = math.sqrt(A / (p + B))
        return (p - p_k) * s, s * (1.0 - 0.5 * (p - p_k) / (B + p))
    # rarefaction
    r = p / p_k
    f = 2.0 * a_k / (GAMMA - 1.0) * (r ** ((GAMMA - 1.0) / (2.0 * GAMMA)) - 1.0)
    df = 1.0 / (rho_k * a_k) * r ** (-(GAMMA + 1.0) / (2.0 * GAMMA))
    return f, df


def star_state(L=LEFT, R=RIGHT):
    rl, ul, pl = L
    rr, ur, pr = R
    al, ar = math.sqrt(GAMMA * pl / rl), math.sqrt(GAMMA * pr / rr)
    p = 0.5 * (pl + pr)
    for _ in range(100):
        fl, dfl = _f(p, rl, pl, al)
        fr, dfr = _f(p, rr, pr, ar)
        dp = (fl + fr + ur - ul) / (dfl + dfr)
        p = max(p - dp, 1e-12)
        if abs(dp) < 1e-14 * p:
            break
    fl, _ = _f(p, rl, pl, al)
    fr, _ = _f(p, rr, pr, ar)
    return p, 0.5 * (ul + ur) + 0.5 * (fr - fl)


def exact(x, t=T_END, L=LEFT, R=RIGHT):
    """sample (rho, u, p) at position x and time t (left rarefaction, right shock for Sod)"""
    rl, ul, pl = L
    rr, ur, pr = R
    al, ar = math.sqrt(GAMMA * pl / rl), math.sqrt(GAMMA * pr / rr)
    ps, us = star_state(L, R)
    s = (x - X0) / t
    g1, g2 = (GAMMA - 1.0) / (GAMMA + 1.0), 2.0 / (GAMMA + 1.0)
    if s <= us:  # left of contact
        if ps <= pl:  # left rarefaction
            shl, stl = ul - al, us - al * (ps / pl) ** ((GAMMA - 1.0) / (2.0 * GAMMA))
            if s <= shl:
                return rl, ul, pl
            if s >= stl:
                return rl * (ps / pl) ** (1.0 / GAMMA), us, ps
            u = g2 * (al + 0.5 * (GAMMA - 1.0) * ul + s)
            a = g2 * (al + 0.5 * (GAMMA - 1.0) * (ul - s))
            rho = rl * (a / al) ** (2.0 / (GAMMA - 1.0))
            return rho, u, pl * (a / al) ** (2.0 * GAMMA / (GAMMA - 1.0))
        sl = ul - al * math.sqrt((GAMMA + 1.0) / (2.0 * GAMMA) * ps / pl + (GAMMA - 1.0) / (2.0 * GAMMA))
        return (rl, ul, pl) if s <= sl else (rl * (ps / pl + g1) / (g1 * ps / pl + 1.0), us, ps)
    # right of contact
    if ps > pr:  # right shock
        sr = ur + ar * math.sqrt((GAMMA + 1.0) / (2.0 * GAMMA) * ps / pr + (GAMMA - 1.0) / (2.0 * GAMMA))
        return (rr, ur, pr) if s >= sr else (rr * (ps / pr + g1) / (g1 * ps / pr + 1.0), us, ps)
    shr, str_ = ur + ar, us + ar * (ps / pr) ** ((GAMMA - 1.0) / (2.0 * GAMMA))
    if s >= shr:
        return rr, ur, pr
    if s <= str_:
        return rr * (ps / pr) ** (1.0 / GAMMA), us, ps
    u = g2 * (-ar + 0.5 * (GAMMA - 1.0) * ur + s)
    a = g2 * (ar - 0.5 * (GAMMA - 1.0) * (ur - s))
    return rr * (a / ar) ** (2.0 / (GAMMA - 1.0)), u, pr * (a / ar) ** (2.0 * GAMMA / (GAMMA - 1.0))


# ---------------------------------------------------------------------------------------------
# oscillation check: total-variation excess
# ---------------------------------------------------------------------------------------------
def total_variation(values):
    return sum(abs(b - a) for a, b in zip(values, values[1:]))


def tv_excess(rows, u_star):
    """relative TV excess per variable: (TV_num - TV_exact) / TV_exact"""
    exact_tv = {"rho": LEFT[0] - RIGHT[0], "p": LEFT[2] - RIGHT[2], "u": 2.0 * u_star}
    return {k: (total_variation([r[k] for r in rows]) - exact_tv[k]) / exact_tv[k] for k in exact_tv}


def run(exe, n, scheme, limiter, variables, venkat_k=None):
    cmd = [str(exe), str(n), "--scheme", scheme, "--limiter", limiter, "--vars", variables]
    if venkat_k is not None:
        cmd += ["--venkat-k", str(venkat_k)]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(io.StringIO(out))]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--exe", default=str(ROOT / "build" / "sod1d"))
    ap.add_argument("--n", type=int, default=200)
    ap.add_argument("--tol", type=float, default=0.01, help="allowed relative TV excess")
    ap.add_argument("--venkat-k", type=float, default=None, help="pass --venkat-k to sod1d")
    ap.add_argument("--out", default=None)
    ap.add_argument("--plot", default=None)
    a = ap.parse_args()

    _, u_star = star_state()
    cases = [("first", "minmod", "primitive")] + [("muscl", lim, var) for lim in LIMITERS for var in VARIABLES]
    kinfo = "" if a.venkat_k is None else f", Venkatakrishnan K = {a.venkat_k:g}"
    lines = [f"# Sod shock tube, N = {a.n}, t = {T_END}{kinfo}", "",
             f"진동 판정: TV 증가량 / 정해 TV ≤ {100 * a.tol:g}% (ρ, u, p 모두)", "",
             "| 기법 | 리미터 | 재구성 변수 | L1(ρ) | TV 증가 ρ | TV 증가 u | TV 증가 p | 진동 없음 |",
             "|---|---|---|---:|---:|---:|---:|:---:|"]
    results, all_ok = {}, True
    for scheme, lim, var in cases:
        rows = run(a.exe, a.n, scheme, lim, var, a.venkat_k)
        results[(scheme, lim, var)] = rows
        l1 = sum(abs(r["rho"] - exact(r["x"])[0]) for r in rows) / len(rows)
        tv = tv_excess(rows, u_star)
        ok = all(v <= a.tol for v in tv.values())
        all_ok &= ok
        label_lim = "–" if scheme == "first" else lim
        label_var = "–" if scheme == "first" else var
        lines.append(f"| {'1차' if scheme == 'first' else 'MUSCL'} | {label_lim} | {label_var} | {l1:.3e} | "
                     f"{100 * tv['rho']:.2f}% | {100 * tv['u']:.2f}% | {100 * tv['p']:.2f}% | {'O' if ok else 'X'} |")
    report = "\n".join(lines)
    print(report)
    if a.out:
        Path(a.out).write_text(report + "\n")

    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        xs = [i / 2000 for i in range(2001)]
        ex = [exact(x) for x in xs]
        fig, axs = plt.subplots(2, 3, figsize=(15, 8))
        for col, (k, name) in enumerate([(0, "rho"), (1, "u"), (2, "p")]):
            for row, var in enumerate(VARIABLES):
                ax = axs[row, col]
                ax.plot(xs, [e[k] for e in ex], "k-", lw=1, label="exact")
                rows = results[("first", "minmod", "primitive")]
                ax.plot([r["x"] for r in rows], [r[name] for r in rows], ":", color="0.5", label="1st order")
                for lim in LIMITERS:
                    rows = results[("muscl", lim, var)]
                    ax.plot([r["x"] for r in rows], [r[name] for r in rows], ".", ms=2.5, label=f"MUSCL {lim}")
                ax.set_title(f"{name}  ({var} reconstruction)")
                ax.set_xlabel("x")
                ax.grid(alpha=0.3)
        axs[0, 0].legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(a.plot, dpi=130)
        print(f"\n(wrote {a.plot})", file=sys.stderr)
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
