# cfd2d 케이스 파일

```bash
build/cfd2d CASE.cfg [key=value ...]     # 명령행의 key=value가 파일 값을 덮어쓴다
```

`key = value` 한 줄에 하나, `#` 뒤는 주석. 읽히지 않은 키(오타)는 실행할 때 경고로 출력된다.
경로(`grid`, `output`)는 케이스 파일이 있는 폴더 기준이다.

## 무차원화

ρ∞ = 1, a∞ = 1, p∞ = 1/γ, T = a² = γp/ρ (T∞ = 1), 기준 길이 1. 속도는 음속 단위이므로 자유류 속도 = 마하수.
점성계수 μ∞ = U_ref / Re (`ref_velocity`, 기본값 = `mach`).

## 키

| 키 | 기본값 | 설명 |
|---|---|---|
| `grid` | (필수) | `plot3d FILE` (2D Plot3D ASCII, 단일 블록, 반시계 방향 셀) 또는 `cartesian NI NJ X0 X1 Y0 Y1 [RX RY]` (RX, RY: 마지막/첫 간격 비) |
| `mach`, `alpha` | 0, 0 | 자유류 마하수, 받음각 [deg] |
| `ref_velocity` | `mach` | Re, Cp, Cf, 힘 계수의 기준 속도 (cavity는 뚜껑 속도) |
| `reynolds` | 0 | 0이면 Euler, 양수면 층류 Navier–Stokes |
| `prandtl` | 0.72 | |
| `sutherland`, `sutherland_s` | off, 110.4/288.15 | Sutherland 점성 법칙, S/T_ref |
| `gamma` | 1.4 | |
| `bc` | | `SIDE TYPE [BEGIN END] [u=.. v=.. T=..]` — 여러 줄. SIDE: `imin imax jmin jmax`, BEGIN/END: 면 번호 범위 [BEGIN, END) |
| `farfield_vortex` | off | 원방 경계에 점와류 보정(양력 물체). 중심은 `moment_x`, `moment_y` |
| `scheme` | muscl | `muscl` / `first` |
| `limiter` | vanalbada | `none` / `minmod` / `vanalbada` / `venkat` |
| `variables`, `venkat_k` | primitive, 5 | 제한 변수(primitive/characteristic), Venkatakrishnan K |
| `entropy_fix` | 0.1 | Harten 엔트로피 보정 계수 (0이면 끔) |
| `integrator` | lusgs | `lusgs` / `rk4` |
| `cfl`, `cfl_start`, `cfl_ramp` | 50 (rk4: 1.0), min(cfl,1), 100 | CFL을 `cfl_start`에서 `cfl_ramp` 반복 동안 선형으로 올림 |
| `omega` | 1.0 | LU-SGS 분광 반경 이완 계수 |
| `first_order_iter` | 0 | 처음 이 횟수만큼 1차로 계산한 뒤 MUSCL |
| `max_iter`, `tol`, `abs_tol` | 1000, 1e-8, 0 | 밀도 잔차 RMS가 처음 값의 `tol`배 이하이거나 `abs_tol` 이하가 되면 종료 |
| `initial` | freestream | `freestream` / `rest` (정지 유체) |
| `moment_x`, `moment_y` | 0.25, 0 | 모멘트 기준점 |
| `output` | out | 출력 접두어 |
| `monitor_every` | 50 | 화면 출력 간격 |

## 경계조건 종류

| TYPE | 내용 |
|---|---|
| `farfield` | 특성(Riemann 불변량) 원방. 초음속 유입/유출도 처리 |
| `supersonic_inflow` | ghost = 자유류 |
| `extrapolation` | 0-기울기 (초음속 유출) |
| `pressure_outlet` | 아음속 유출: 정압 = p∞, 밀도·속도는 외삽. 경계층이 빠져나가는 출구에 사용 (원방 조건은 경계층을 자유류 쪽으로 끌어당김) |
| `slip_wall` | 비점성 벽: 법선 속도 반사, 압력은 선형 외삽 (곡면 벽에서 2차 정확도) |
| `symmetry` | 대칭면: 거울상 |
| `noslip_wall` | 점성 벽. `u=`, `v=`: 벽 속도, `T=`: 벽 온도(없으면 단열) |
| `periodic` | i 방향만 (O-격자). 격자의 첫·마지막 i 격자선이 일치해야 함 |

각 경계면은 정확히 한 번씩 지정되어야 한다(검사함). 벽(`slip_wall`, `noslip_wall`)이 힘 적분에 들어간다.

## 출력

| 파일 | 내용 |
|---|---|
| `OUTPUT.vtk` | ParaView용 구조 격자: rho, p, Mach, T, velocity |
| `OUTPUT_cells.csv` | 셀 중심 i, j, x, y, rho, u, v, p, 밀도 잔차 R/V (잔차가 큰 곳 찾기) |
| `OUTPUT_surface.csv` | 벽 면마다 x, y, 법선, Cp, Cf, 경계 번호 |
| `OUTPUT_history.csv` | 10회마다 잔차, CL, CD, 양성 보정 셀 수 |
| `OUTPUT_summary.txt` | 반복 수, 최종 잔차, CL, CD, CM |

## 예제

`cases/` 폴더: `wedge`(초음속 경사 충격파), `naca0012_euler`(아음속·천음속), `flat_plate`(Blasius), `cavity`(Ghia).
격자는 `tools/grids/make_grids.py`로 만들고, 전체 검증은 `tools/validation/run_validation.sh`.
