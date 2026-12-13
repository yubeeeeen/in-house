# ⑨ 코드 리뷰 (커밋 9a9f259 기준)

범위: `src/`, `verification/`, `tools/`, `tests/` (약 1,800줄). 우선순위는 "틀린 결과를 조용히 낼 수 있는가 → 다음 단계(⑧, 솔버 모듈)를 막는가 → 유지보수 비용" 순서다.

## P1: 결과를 조용히 틀리게 하거나 다음 단계를 막는 것

| # | 분류 | 위치 | 내용 | 조치 |
|---|---|---|---|---|
| 1 | 테스트 안 된 경로 | `verification/mms/*`, `tools/mms/*` | MMS 하네스, LU-SGS, Sod가 ctest에 없었다 (수동 스크립트만) | **처리함**: 회귀 세트 9개 케이스를 ctest/CI에 등록 |
| 2 | 테스트 공백 | `src/flux/roe.hpp:59` | 엔트로피 보정은 MMS(아음속)에서 한 번도 작동하지 않는다. 계수를 0.1→0.11로 바꿨을 때 MMS 케이스는 하나도 실패하지 않았고 Sod 4개만 실패했다 | **처리함**: 음속 희박파 Riemann 문제(1차·van Albada)와 NACA0012 천음속을 회귀 세트에 추가. 0.1→0.11 변이를 Sod 4 + 음속 희박파 2 + NACA 1 케이스가 잡음 |
| 3 | 숨은 상태 | `verification/mms/mms_euler.cpp:127` | `computeResidual` 안의 `static ResidualWork` — 격자가 다른 두 계산이나 스레드/MPI에서 공유되면 틀린다 | 새 솔버(`src/solver`)는 멤버 workspace를 씀. `mms_euler` 하네스에는 남아 있음 |
| 4 | 검사 누락 | `src/flux/roe.cpp:20,33` | 밀도·음속² 양수 검사가 `assert`뿐이라 Release에서는 NaN이 그대로 퍼진다 | 핫 경로에는 두고, 솔버 루프에서 잔차 NaN 검사(하네스에는 있음)를 모듈 수준으로 올림 |
| 5 | 하드코딩된 경계조건 | `mms_euler.cpp` ghost 채우기, `sod1d.cpp:fillGhosts` | 경계조건이 하네스마다 직접 구현됨(MMS: 정해 Dirichlet, Sod: 0-기울기). 설계 문서의 `bc` 모듈이 없다 | **처리함**: `src/bc` 모듈(ghost 셀, 9종). 하네스(MMS·Sod)는 검증용으로 그대로 둠 |
| 6 | 비대해진 하네스 | `mms_euler.cpp` (659줄) | 격자, 잔차, RK4, LU-SGS, PETSc Newton, CLI, 출력이 한 파일에 있음 | LU-SGS·Newton은 `src/time`으로 (설계 문서 5단계), 잔차는 ⑧ 1단계에서 분리 |

## P2: 유지보수 비용

| # | 분류 | 위치 | 내용 | 조치 |
|---|---|---|---|---|
| 7 | 중복 | `mms_euler.cpp`, `sod1d.cpp` 옵션 파싱 | `--scheme/--limiter/--vars/--venkat-k` 파싱이 두 곳에 복사 | **처리함**: `verification/common/scheme_options.hpp` |
| 8 | 중복 | `sod1d.cpp:126` ↔ `tools/sod/run_sod.py:26-28` | Sod 초기 상태와 γ가 C++와 Python에 각각 하드코딩 | `sod1d`가 초기 상태를 인자로 받고 Python이 같은 값을 넘기도록 |
| 9 | 중복 | `mms_euler.cpp:60`, `sod1d.cpp:29`, Python 스크립트 | `GasModel{1.4}`, `kGhost = 2`가 파일마다 | 공통 설정 헤더 또는 입력 파일(설정 모듈 생기면) |
| 10 | 매직 넘버 | `mms_euler.cpp:198, 212, 345` | 양성 보정 반감 횟수 8, 거부용 플럭스 값 1e30, 균일 초기장 (1, 0.4, 0.3, 1/γ) | 이름 있는 상수 + 근거 주석 |
| 11 | 매직 넘버 | `mms_euler.cpp:414-462` | PETSc 기본값(ILU 레벨 1, 최대 거부 20, rtol 1e-3, restart 60) | 이미 주석은 있음. 값 선택 근거(128²에서 ILU(0) 영피벗)를 테스트로 고정 |
| 12 | 매직 넘버 | `positivity_diagnostics.hpp:53, 79` | 흐름 분류 임계 0.05, 홀짝 지표 해석 0.1 | 진단용이라 허용. 근거를 README에 이미 적음 |
| 13 | 기본값 | `src/reconstruction/muscl.hpp:42-43` | `venkatK = 5`는 Sod에서 진동(TV +3%)을 낸다 | 기본값을 바꾸지 말고 문서화(정확도와 절충). 응용 케이스에서 결정 |

## P3: 작은 결함·정리

| # | 위치 | 내용 |
|---|---|---|
| 14 | `mms_euler.cpp` 반복 루프 | 반복 상한에 도달하면 보고되는 반복 수가 상한 + 1 (`--max-iter 5` → 6) |
| 15 | `tools/mms/run_order_study.py` | 진단 규칙이 단위 테스트되지 않음(주입 실험으로만 확인) |
| 16 | `tools/*/*.py` | 그림 스크립트는 CI에서 실행되지 않음(matplotlib 의존) |
| 17 | `verification/convergence/*.log` | 빈 로그 파일이 커밋됨 — **처리함** (삭제) |

## 회귀 세트 (`tests/regression/`)

| 케이스 | 상태 | 지표 | 허용 오차 |
|---|---|---|---|
| Sod: 1차, minmod, van Albada(특성), Venkatakrishnan K = 0.5 | 실행 | L1(ρ), ρ·u·p TV 증가 | 상대 1e−9 |
| MMS 32²: 1차, MUSCL(리미터 없음), van Albada 특성(반복 상한), LU-SGS, 절단오차 | 실행 | ρ, ρu, ρv, ρE의 L1·L2·L∞, 반복 수 | 상대 1e−9 (LU-SGS·리미터 1e−8), 반복 수 ±2% |
| cavity | **보류** | – | 점성 플럭스, no-slip 벽 필요 (설계 문서 4단계) |
| 평판 | **보류** | – | 점성, 벽, SA 필요 (4·7단계) |
| NACA0012 | **보류** | – | 곡선/비정렬 격자, 벽, SA 필요 (1·4·7단계) |

- 기준값 갱신: `python3 tools/regression/run_regression.py --update` 후 `tests/regression/reference.json`의 diff를 검토해서 커밋.
- 보류 케이스는 ctest에서 "Skipped"로 보인다(종료 코드 77). 구현되면 `cases.json`의 `kind`만 바꾸면 된다.
- 허용 오차를 1e−9로 둔 이유: CI 이미지와 서버의 glibc가 다르면 `sin/cos/pow`가 마지막 비트에서 달라질 수 있다(MMS 소스항). 같은 기계에서는 비트 단위로 같다.

## CI (`.github/workflows/ci.yml`)

- Ubuntu 24.04, 두 작업: Release(LTO) / Debug + AddressSanitizer + UBSan.
- 둘 다 단위 테스트 + 회귀 세트. 로컬에서 두 설정 모두 13/13 통과(보류 3개 Skipped) 확인.
- PETSc Newton–Krylov 경로는 CI에 없다(빌드 15분 이상). 필요하면 PETSc 캐시를 쓰는 별도 주간 작업으로.
