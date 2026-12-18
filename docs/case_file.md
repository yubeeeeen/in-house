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
| `periodic_i` | off | i 방향 병진 주기 경계 (주기 채널). 첫·마지막 i 격자선이 평행 이동 관계여야 함. O-격자는 자동 인식 |
| `mach`, `alpha` | 0, 0 | 자유류 마하수, 받음각 [deg] |
| `ref_velocity` | `mach` | Re, Cp, Cf, 힘 계수의 기준 속도 (cavity는 뚜껑 속도) |
| `reynolds` | 0 | 0이면 Euler, 양수면 층류 Navier–Stokes |
| `prandtl` | 0.72 | |
| `sutherland`, `sutherland_s` | off, 110.4/288.15 | Sutherland 점성 법칙, S/T_ref |
| `gamma` | 1.4 | |
| `bc` | | `SIDE TYPE [BEGIN END] [u=.. v=.. T=.. omega=.. cx=.. cy=..]` — 여러 줄. SIDE: `imin imax jmin jmax`, BEGIN/END: 면 번호 범위 [BEGIN, END) |
| `farfield_vortex` | off | 원방 경계에 점와류 보정(양력 물체). 중심은 `moment_x`, `moment_y` |
| `scheme` | muscl | `muscl` / `first` |
| `limiter` | vanalbada | `none` / `minmod` / `vanalbada` / `venkat` |
| `variables`, `venkat_k` | primitive, 5 | 제한 변수(primitive/characteristic), Venkatakrishnan K |
| `entropy_fix` | 0.1 | Harten 엔트로피 보정 계수 (0이면 끔) |
| `low_mach_fix` | off | Rieper 저마하 보정 (LMRoe). M ≲ 0.2 정상 유동의 정확도를 마하수와 무관하게 함. LU-SGS는 `cfl = 5` 정도로 (50에서 발산). `integrator = newton`은 기본 CFL로 수렴 |
| `flux` | roe | 비점성 면 플럭스: `roe` / `hllc`(Toro, Batten 파속) / `ausm+up`(Liou 2006). Newton 예조건자는 항상 Roe Jacobian을 씀 |
| `ausm_mach_cutoff` | `ref_velocity`(보통 `mach`) | AUSM+-up 저마하 스케일링의 차단 마하수 M∞. 0 이하이면 스케일링 없음(fa = 1) |
| `body_force` | 0 0 | 단위 부피당 균일 체적력 FX FY (평균 압력 구배 −dp/dx 역할, 에너지에 f·u 일) |
| `integrator` | lusgs | `lusgs` / `line` / `newton` / `rk4`. `line`: LU-SGS의 선 내재적 변형. j선(보통 벽 수직)마다 같은 1차 Jacobian(½(A − ωλI) − λ_v I, A는 해석적 플럭스 Jacobian)의 블록 삼중대각 시스템을 풀고, i 방향은 LU-SGS처럼 행렬 없이 대칭 Gauss–Seidel. 종횡비가 큰 점성 격자용. `newton`: 의사 과도 Newton–Krylov(GMRES, 차분 Jacobian–벡터 곱, 1차 Roe 블록 Jacobian 예조건). 비점성·점성 외부 유동에서 가장 빠름. 미분 불가능한 리미터(minmod)는 `freeze_limiter`와 함께 씀. `multigrid`와 함께 못 씀 |
| `newton_pc` | block | Newton 예조건자: `block`(1차 Roe 블록 Jacobian, 블록 대칭 Gauss–Seidel. `low_mach_fix`가 켜져 있어도 표준 Roe로 만듦) / `block-line`(같은 Jacobian에서 j-선을 정확히 풂, ν̃도 선으로 풂. 벽 격자가 조밀한 난류 계산에 권장) / `lusgs` / `line`(선형화한 LU-SGS / 선 내재적 스윕) |
| `newton_pc_sweeps` | 2 | 예조건자의 대칭 Gauss–Seidel 횟수 |
| `newton_krylov` | 30 | Newton 스텝당 최대 Krylov 벡터 수(재시작 없음). 대부분 30으로 충분함. C-격자 SA는 `newton_pc = block-line`이면 30으로 수렴함. 메모리는 셀 수 × 벡터 수 × 2 × 40 B |
| `newton_lin_fail` | 0.9 | GMRES의 상대 선형 잔차가 이 값보다 크게 끝나면 다음 CFL을 1/4로 줄임(하한 `cfl`). 0이면 끔 |
| `grid_sequence` | 0 | 먼저 풀 거친 격자 단계 수(격자선을 하나씩 건너뜀, 같은 기법). 해를 보간해 다음 격자의 초기값으로 씀. 수렴 판정 기준은 균일류에서 출발할 때와 같음 |
| `grid_sequence_tol` / `grid_sequence_max_iter` | 1e-4 / 500 | 거친 격자 풀이를 멈추는 상대 잔차 / 최대 반복 수 |
| `time_step` / `time_step_s` | 0 | 시간 정확 계산(dual time stepping)의 물리 시간 간격. `time_step`은 무차원(L/a∞), `time_step_s`는 초 단위(`ref_length_m`, `temperature_k`로 환산). 0이면 정상 계산 |
| `time_steps` | 0 | 물리 시간 스텝 수. 시간 정확 계산이면 `max_iter`, `tol` 대신 아래 안쪽 반복 설정을 씀 |
| `time_order` | 2 | 1 = 내재적 Euler, 2 = BDF2(첫 스텝만 BDF1). 안쪽 반복은 `integrator`로 풂(Newton 권장, 다중격자와 함께 못 씀) |
| `inner_iter` / `inner_tol` | 30 / 1e-3 | 스텝마다 안쪽(의사 시간) 반복의 최대 수 / 그 스텝 최대 잔차 대비 상대 감소. Newton이면 `cfl`, `cfl_start`를 1e4 정도로 크게 둠(물리 시간 항이 대각을 키움) |
| `inner_abs_tol` | 0 | 안쪽 반복을 이 잔차(밀도, ν̃) 이하에서도 멈춤. 정상 상태에 가까운 흐름에서 상대 기준을 채우지 못해 상한까지 도는 것을 막음 (0: 끔) |
| `ref_length_m` / `temperature_k` | 1 / 288.15 | 초 단위 시간 환산: t[s] = t* L / a∞, a∞ = √(γ R T∞), R = 287.05 |
| `snapshot_every` | 0 | 이 스텝마다 `OUTPUT_000123.vtk`를 씀(0: 끝에서만) |
| `newton_tol` | 1e-2 | GMRES 상대 허용치 |
| `newton_cfl_max` | 1e6 (난류 1e4) | SER CFL 상한(CFL_n = CFL_(n−1) r_(n−1)/r_n, 스텝당 0.5–2배, 입력 `cfl`이 하한) |
| `newton_max_change` | 0.2 | 한 스텝의 \|Δρ\|/ρ, \|Δp\|/p 상한(넘으면 ΔU 전체를 축소하고 CFL을 낮춤) |
| `freeze_limiter` | 0 | 잔차/최대 잔차가 이 값 이하가 되면 리미터 동결: φ = 제한 기울기/중심 기울기를 저장하고 이후 φ·중심 기울기를 씀. 미분 불가능한 리미터(minmod) + Newton에 `1e-3` 권장. 0이면 끔 |
| `freeze_stall` | 0 | 잔차가 이 반복 수 동안 최저치의 0.9배 아래로 내려가지 않으면(리미터 진동 정체) 동결. 동결 시점 잔차가 클수록 해 오차가 큼(VALIDATION 14절). 0이면 끔 |
| `turbulence` | none | `none` / `sa`(ft2 포함) / `sa-noft2`. Spalart–Allmaras(SA-neg 분기, TMR note 1(c)의 S̃ 제한). `reynolds` 필요, `multigrid`와 함께 못 씀. `integrator = newton`이면 (U, ν̃)를 한 Newton 시스템으로 푼다(강결합), 그 밖에는 평균 유동 갱신 뒤 ν̃를 한 번 내재적으로 갱신(느슨한 결합) |
| `nutilde_farfield` | 3 | 유입 경계와 초기값의 ν̃/ν∞ (TMR 권장 3) |
| `prandtl_turb` | 0.9 | 난류 Prandtl 수 |
| `sa_sweeps` | 2 | ν̃ 내재적 시스템(느슨한 결합)과 ν̃ 예조건자(강결합)의 대칭 Gauss–Seidel 횟수 |
| `sa_cfl_max` | 0 | 느슨한 결합에서 ν̃ 갱신의 CFL 상한(0 = 평균 유동 CFL) |
| `cfl`, `cfl_start`, `cfl_ramp` | 50 (rk4: 1.0), min(cfl,1), 100 | CFL을 `cfl_start`에서 `cfl_ramp` 반복 동안 선형으로 올림 |
| `omega` | 1.0 | LU-SGS 분광 반경 이완 계수 |
| `first_order_iter` | 0 | 처음 이 횟수만큼 1차로 계산한 뒤 MUSCL |
| `fix_total_mass` | on | 닫힌 영역(모든 경계가 벽·대칭면·주기)에서 매 반복 뒤 U 전체에 M0/M을 곱해 총질량을 초기값으로 고정 (u, T 그대로, ρ, p 비례). 정상 방정식은 닫힌 영역의 총질량을 정하지 않고, 국소 Δt의 의사시간 갱신은 질량을 보존하지 않는다. 열린 영역에는 적용되지 않음 |
| `multigrid` | 1 | FAS 다중격자 단계 수 (1 = 단일 격자). 성긴 격자는 격자선을 하나 건너 하나씩(셀 수가 홀수이거나 2인 방향은 그대로: semi-coarsening), 1차 잔차, 같은 평활기. 경계 구간 경계가 나누어떨어지지 않으면 그 단계부터 생략. 반복 1회 = 사이클 1회. 난류(SA)에서는 LU-SGS, `line`과만 쓸 수 있고, ν̃는 가장 조밀한 격자에서만 풂 |
| `mg_cycle` | w | `v` / `w` |
| `mg_damping` | 0.7 | 보간한 성긴 격자 보정에 곱하는 계수. 1이면 부드러운 유동에서 더 빠르지만 충격파 케이스(쐐기, 천음속 NACA)에서 리미터 진동으로 정체 |
| `mg_post_smooth` | 0 | 보정 뒤 평활 횟수 |
| `max_iter`, `tol`, `abs_tol` | 1000, 1e-8, 0 | 밀도 잔차 RMS가 지금까지의 최댓값의 `tol`배 이하이거나 `abs_tol` 이하가 되면 종료 (정지 유체에서 시작하면 첫 잔차가 0 또는 반올림 수준이라 최댓값 기준) |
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
| `pressure_outlet` | 아음속 유출, 특성 조건: 경계면 정압 = p∞, 나가는 음향 불변량(p + ρa u_n)과 엔트로피는 내부에서, 접선 속도는 외삽 (Blazek 8.4). 초음속이면 모두 외삽. 경계층이 빠져나가는 출구에 사용 (원방 조건은 경계층을 자유류 쪽으로 끌어당김) |
| `slip_wall` | 비점성 벽: 법선 속도 반사, 압력은 선형 외삽 (곡면 벽에서 2차 정확도) |
| `symmetry` | 대칭면: 거울상 |
| `noslip_wall` | 점성 벽. `u=`, `v=`: 벽 병진 속도, `omega=`: (`cx`, `cy`) 중심 강체 회전 각속도(반시계 +), `T=`: 벽 온도(없으면 단열). 압력은 선형 외삽 |
| `periodic` | i 방향만: O-격자(첫·마지막 i 격자선 일치) 또는 `periodic_i = true`인 병진 주기 채널 |
| `cut` (`wake_cut`) | C-격자 후류 절단선. j 쪽만 가능. `jmin cut 0 n`과 `jmin cut ni-n ni`처럼 거울 구간 한 쌍으로 지정하고, 절점 (i, j0)와 (ni − i, j0)가 일치해야 함. ghost는 반대편 셀(기하 포함)이고, 예조건자도 양쪽을 결합함. 격자는 `make_grids.py naca0012c` |

각 경계면은 정확히 한 번씩 지정되어야 한다(검사함). 벽(`slip_wall`, `noslip_wall`)이 힘 적분에 들어간다.

벽면 플럭스: 비점성 플럭스는 벽 압력만 (0, p_w S, p_w u_w·S) 쓴다. p_w는 벽 쪽 내부 면 상태의 반사 Riemann 해(압축이면 p + ρa q, 팽창이면 등엔트로피)이고, ghost 셀은 재구성·점성 기울기에만 쓰인다.
단열 벽의 열유속은 0, 점성 유동 속 `slip_wall`은 마찰 없는 벽(법선 응력만)이다. 그래서 닫힌 영역에서도 잔차의 합이 정확히 0이 된다.

## 출력

| 파일 | 내용 |
|---|---|
| `OUTPUT.vtk` | ParaView용 구조 격자: rho, p, Mach, T, velocity |
| `OUTPUT_cells.csv` | 셀 중심 i, j, x, y, rho, u, v, p, 밀도 잔차 R/V (잔차가 큰 곳 찾기) |
| `OUTPUT_surface.csv` | 벽 면마다 x, y, 법선, Cp, Cf, 경계 번호 |
| `OUTPUT_history.csv` | 10회마다 잔차, CL, CD, 양성 보정 셀 수 |
| `OUTPUT_unsteady.csv` | 시간 정확 계산: 물리 스텝마다 시간(초, 무차원), 안쪽 반복 수, 안쪽 잔차 처음/끝, CL, CD, CM. 방출 주파수는 `tools/validation/strouhal.py` |
| `OUTPUT_summary.txt` | 반복 수, 최종 잔차, CL, CD, CM |

## 예제

`cases/` 폴더:

| 폴더 | 내용 | 기준 |
|---|---|---|
| `couette` | 압축성 Couette (점성 가열, 등온/단열 벽), 주기 채널 | 정해 |
| `poiseuille` | 체적력 구동 Poiseuille, 주기 채널 | 정해 |
| `taylor_couette` | 회전 원통 사이 유동, O-격자 | 정해 |
| `expansion` | M = 2, 10° 볼록 모서리 Prandtl–Meyer 팽창 | 정해 |
| `wedge` | M = 2, 10° 압축 경사면 | 경사 충격파 정해 |
| `cylinder` | 비점성 원기둥 (반영역, 대칭면) | d'Alembert, 퍼텐셜 유동 |
| `naca0012_euler` | 아음속·천음속 | 패널법, 격자 수렴 |
| `flat_plate` | 층류 평판 | Blasius |
| `cavity` | Re = 100 | Ghia et al. (1982) |
격자는 `tools/grids/make_grids.py`로 만들고, 전체 검증은 `tools/validation/run_validation.sh`.
