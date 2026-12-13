# 음의 압력·밀도 발산 진단 절차

발산한 실행에서 아래 순서로 확인한다. 각 단계의 결과가 다음 단계를 고른다.
함수는 `positivity_diagnostics.hpp`, 테스트는 `tests/test_diagnostics.cpp`.

| 단계 | 방법 | 결과 해석 |
|---|---|---|
| D1 | 갱신 직후 첫 번째로 ρ ≤ 0 또는 p ≤ 0이 된 셀에서 `describeFailure` 출력 | `expansion`이면 D3·D8, `compression`이면 D5·D6과 리미터 의심 |
| D2 | 같은 케이스를 1차(재구성 없음)로 재실행 | 1차는 살아남음 → 리미터·재구성 원인. 1차도 발산 → 플럭스·CFL·경계 |
| D3 | 실패 셀의 면마다 `roeIntermediatePositivity(L, R, n)` | `positive == false`인 면이 있으면 Roe 선형화 해 자체가 음수 → 어떤 Δt로도 양성 보장 안 됨 |
| D4 | `flux::roeFlux` 대신 `rusanovFlux`로 재실행 | Rusanov로 살아남음 → Roe 양성 문제 확정. Rusanov도 발산 → CFL·경계·리미터 |
| D5 | CFL을 절반으로 재실행 | 발산 반복 수가 늘거나 사라짐 → 시간 간격 원인 |
| D6 | 충격파를 따라(접선 방향) 세 셀씩 `oddEvenIndicator` | 0.1 이상이 톱니 모양으로 반복 → carbuncle(홀짝 분리) |
| D7 | 벽 면의 질량 플럭스 F_ρ 출력 | 0이 아니면(반올림 수준 이상) 벽 ghost 셀 설정 오류. 계단 모서리 셀(벽 면 2개)을 따로 확인 |
| D8 | 실패 셀 주변 면에서 `transonicExpansion` | 음속점 팽창이 있고 \|λ\| < δ 범위가 좁으면 팽창 충격파 위험 |
