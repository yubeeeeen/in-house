#!/usr/bin/env python3
"""Run the MMS case on a grid sequence and report L1/L2/Linf errors and observed orders.

    p = ln(e_coarse / e_fine) / ln(h_coarse / h_fine)

Every observed order is compared with the theoretical order; a difference larger than
--threshold (default 0.2) is flagged and a list of likely causes is printed.

usage:
  python3 tools/mms/run_order_study.py [--exe build/mms_euler] [--grids 16 32 64 128]
                                       [--order 1] [--threshold 0.2] [--truncation]
                                       [--out verification/mms/results.md]
"""
import argparse
import csv
import io
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
NORMS = ("L1", "L2", "Linf")


def run(exe, n, truncation, extra):
    cmd = [str(exe), str(n)] + (["--truncation"] if truncation else []) + extra
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    if res.stderr.strip():
        print(res.stderr.strip(), file=sys.stderr)
    rows = list(csv.reader(io.StringIO(res.stdout)))
    out = {}
    for N, h, iters, resid, var, l1, l2, linf in rows:
        out[var] = {"N": int(N), "h": float(h), "iters": int(iters), "res": float(resid),
                    "L1": float(l1), "L2": float(l2), "Linf": float(linf)}
    return out


def observed_orders(results, var, norm):
    """orders[k] = order between grid k-1 and grid k (None for the first grid)."""
    orders = [None]
    for a, b in zip(results, results[1:]):
        ea, eb = a[var][norm], b[var][norm]
        if ea > 0 and eb > 0:
            orders.append(math.log(ea / eb) / math.log(a[var]["h"] / b[var]["h"]))
        else:
            orders.append(float("nan"))
    return orders


def diagnose(table, p_th, threshold, truncation, results):
    """Map the pattern of deviations to likely causes."""
    causes = []
    flagged = [(v, nm, k, p) for (v, nm), ps in table.items() for k, p in enumerate(ps)
               if p is not None and abs(p - p_th) > threshold]
    if not flagged:
        return flagged, causes

    finest = {(v, nm): ps[-1] for (v, nm), ps in table.items()}
    all_orders = [p for ps in table.values() for p in ps if p is not None]

    if all(abs(p) < 0.3 for p in all_orders):
        causes.append("차수가 거의 0: 소스항이 코드의 지배방정식과 맞지 않음 (부호, 변수 순서, γ 값, p0=1/γ), "
                      "또는 ghost 셀에 정해 대신 다른 값이 들어감")
    if any(p is not None and p > p_th + threshold for p in all_orders):
        causes.append("이론보다 높은 차수: 균일 직교 격자에서의 오차 상쇄(superconvergence), 해가 너무 매끄러워 "
                      "주 오차항이 작음, 또는 의도치 않은 고차 경로(재구성 켜짐)")
    # Is the iterative error negligible? (only meaningful when the solution is iterated)
    worst_res = max(r[v]["res"] for r in results for v in r)
    finest_err = min(results[-1][v]["L1"] for v in results[-1])
    iterations_ok = truncation or worst_res <= 1e-3 * finest_err

    # error floor: the order keeps falling with refinement and ends well below theory
    floor = [key for key, ps in table.items()
             if len(ps) >= 3 and ps[-1] is not None and ps[-2] is not None
             and ps[-1] < ps[-2] and ps[-1] < p_th - threshold]
    if floor and iterations_ok:
        causes.append("오차가 h→0에서 0이 아닌 값에 머묾(차수가 격자마다 계속 감소): 이산 방정식이 정해를 해로 갖지 않음 — "
                      "소스항과 코드의 지배방정식 불일치(계수·부호·γ·p0=1/γ), 정해/소스 생성 파일과 코드의 버전 불일치, "
                      "ghost 셀 값이 정해와 다름. 반복 잔차는 충분히 작으므로 반복 수렴은 원인이 아님")
    elif floor:
        causes.append(f"차수가 격자마다 감소하지만 반복 잔차 {worst_res:.1e}가 최소 오차 {finest_err:.1e}의 1e-3배보다 큼: "
                      "먼저 반복 수렴 부족을 의심(--tol을 낮추거나 --max-iter를 늘려 재실행)")
    if worst_res > 1e-3 * finest_err and not truncation and not floor:
        causes.append(f"반복 잔차 {worst_res:.1e}가 최소 오차 {finest_err:.1e}에 비해 충분히 작지 않음 "
                      "(--tol을 낮추거나 --max-iter를 늘릴 것)")
    linf_low = [v for v in {k[0] for k in table}
                if finest[(v, "Linf")] is not None and finest[(v, "L2")] is not None
                and finest[(v, "Linf")] < finest[(v, "L2")] - threshold]
    if linf_low:
        causes.append(f"L∞ 차수만 낮음 ({', '.join(linf_low)}): 경계·모서리 셀의 국소 오차 — ghost 셀 처리, "
                      "경계면 플럭스, 모서리 ghost 셀 값")
    first_pair_only = [key for key, ps in table.items()
                       if len(ps) >= 3 and abs(ps[1] - p_th) > threshold and all(abs(p - p_th) <= threshold for p in ps[2:])]
    if first_pair_only:
        causes.append("가장 거친 쌍(16²→32²)에서만 어긋남: 점근 영역 밖 — 무시 가능하거나 더 조밀한 격자 추가")
    vars_bad = {v for v, *_ in flagged}
    if vars_bad == {"rhoE"}:
        causes.append("에너지 방정식만 어긋남: E, H 정의(γ, p/((γ-1)ρ)) 또는 에너지 소스항 불일치")
    finest_orders = [p for p in finest.values() if p is not None]
    if any(0.3 <= p < p_th - threshold for p in finest_orders):  # persists on the finest pair
        causes.append("차수가 0.3~0.8: 엔트로피 보정·리미터 작동(음속점, 극값), 소스항 적분 정확도, "
                      "오차를 셀 평균이 아닌 점값과 비교")
    if truncation:
        causes.append("(--truncation 모드) 절단오차 차수 이상: 잔차 조립(면 부호, 면적 벡터), 플럭스 함수, "
                      "소스 적분 중 하나 — 해 반복과 경계 처리는 원인이 아님")
    else:
        causes.append("진단 다음 단계: --truncation 으로 절단오차 차수를 확인. 절단오차가 정상이면 반복 수렴/경계, "
                      "비정상이면 공간 연산자가 원인")
    return flagged, causes


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--exe", default=str(ROOT / "build" / "mms_euler"))
    ap.add_argument("--grids", type=int, nargs="+", default=[16, 32, 64, 128])
    ap.add_argument("--order", type=float, default=1.0, help="theoretical order (first-order Roe: 1)")
    ap.add_argument("--threshold", type=float, default=0.2)
    ap.add_argument("--truncation", action="store_true", help="truncation-error study (no iteration)")
    ap.add_argument("--out", default=None, help="also write the tables as Markdown to this file")
    ap.add_argument("extra", nargs=argparse.REMAINDER, help="extra args passed to the executable after --")
    a = ap.parse_args()
    extra = [x for x in a.extra if x != "--"]

    results = []
    for n in a.grids:
        print(f"running N = {n} ...", file=sys.stderr, flush=True)
        results.append(run(a.exe, n, a.truncation, extra))

    variables = list(results[0].keys())
    table = {(v, nm): observed_orders(results, v, nm) for v in variables for nm in NORMS}

    kind = "truncation error" if a.truncation else "discretization error"
    lines = [f"# MMS order study ({kind}), theoretical order {a.order:g}", ""]
    for v in variables:
        lines += [f"## {v}", "",
                  "| N | h | iters | L1 | p(L1) | L2 | p(L2) | L∞ | p(L∞) |",
                  "|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
        for k, r in enumerate(results):
            cells = [f"{r[v]['N']}²", f"{r[v]['h']:.5f}", f"{r[v]['iters']}"]
            for nm in NORMS:
                p = table[(v, nm)][k]
                mark = "" if p is None or abs(p - a.order) <= a.threshold else " ⚠"
                cells += [f"{r[v][nm]:.4e}", "–" if p is None else f"{p:.3f}{mark}"]
            lines.append("| " + " | ".join(cells) + " |")
        lines.append("")

    flagged, causes = diagnose(table, a.order, a.threshold, a.truncation, results)
    if flagged:
        lines.append(f"## |p − {a.order:g}| > {a.threshold} 인 항목: {len(flagged)}개 ({', '.join(sorted({f'{v}/{nm}' for v, nm, _, _ in flagged}))})")
        lines.append("")
        lines.append("의심되는 원인:")
        lines += [f"{i}. {c}" for i, c in enumerate(causes, 1)]
    else:
        lines.append(f"모든 관측 차수가 이론 차수 {a.order:g} ± {a.threshold} 안에 있음.")
    report = "\n".join(lines)
    print(report)
    if a.out:
        Path(a.out).write_text(report + "\n")
        print(f"\n(wrote {a.out})", file=sys.stderr)
    return 1 if flagged else 0


if __name__ == "__main__":
    sys.exit(main())
