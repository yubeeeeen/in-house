# cfd2d

연구실 2D 압축성 Navier–Stokes 유한체적 솔버. 설계는
[설계 문서](https://claude.ai/artifact/FxvLXqzGfNnA6VLSPwniSP)를 따르며 모듈 단위로 구현한다.

## 현재 구현된 모듈

| 모듈 | 파일 | 내용 |
|---|---|---|
| core (일부) | `src/core/types.hpp` | `Real`, `Vec2` |
| gas (일부) | `src/gas/ideal_gas.hpp` | `Prim`, `Cons`, 음속·총엔탈피·보존변수 변환 |
| **flux** | `src/flux/roe.hpp`, `roe.cpp` | 1차 Roe 플럭스 + Harten 엔트로피 보정 |
| **reconstruction** | `src/reconstruction/muscl.hpp`, `muscl.cpp` | MUSCL 재구성, 리미터 3종, 원시/특성 변수 |
| **mesh** | `src/mesh/structured_mesh.*` | 단일 블록 곡선 정렬 격자, ghost 2층, 면적 벡터·체적·중심, Plot3D 입출력, O-격자(주기) |
| **bc** | `src/bc/boundary.*` | ghost 셀 경계조건: 원방(+점와류), 초음속 유입, 외삽, 정압 출구, 미끄럼 벽, 대칭, 점착 벽(이동·등온), 주기, Dirichlet |
| **viscous** | `src/viscous/viscous.*` | 층류·난류(μ + μ_t) 점성 플럭스, Green–Gauss 셀 기울기 + 면 법선 보정, Sutherland |
| **turbulence** | `src/turbulence/spalart_allmaras.*`, `src/solver/flow_solver_sa.cpp` | Spalart–Allmaras(SA, SA-noft2, SA-neg): 상수·소스 항, ν̃ 수송, 벽 거리, Newton 강결합 |
| **solver** | `src/solver/flow_solver.*`, `case_setup.*` | 잔차(Roe + MUSCL − 점성 − 소스), 국소 Δt, RK4 / LU-SGS / 선 내재적 LU-SGS / Newton–Krylov(GMRES), FAS 다중격자(V/W), 벽 하중 |
| **io** | `src/io/config.*`, `output.*` | 케이스 파일(`key = value`), VTK·CSV 출력 |
| 실행 파일 | `src/app/main.cpp` | `cfd2d CASE.cfg [key=value ...]` — [케이스 파일 설명](docs/case_file.md) |

### flux 모듈 함수

| 함수 | 하는 일 |
|---|---|
| `physicalFlux(W, S, gas)` | 물리 플럭스 F(W)·S |
| `roeAverage(L, R, gas)` | Roe 평균 (√ρ 가중) |
| `hartenEntropyFix(λ, δ)` | \|λ\| < δ 이면 (λ²+δ²)/(2δ) |
| `roeWaves(L, R, n, gas)` | 4개 특성파의 고유값 λ, 세기 α, 고유벡터 r |
| `roeFlux(L, R, S, gas, opt)` | ½[(F_L+F_R)·n − Σ\|λ\|*αr]·\|S\|, 엔트로피 보정은 음향파(q∓a)에만 |

규약: `S`는 면적 벡터(n·ΔS), n은 L → R 방향. 엔트로피 보정 임계값은 δ = ε(\|q̂\|+â), ε 기본값 0.1 (`RoeOptions::entropyFixFactor`, 0이면 끔).

### reconstruction 모듈 (`src/reconstruction/muscl.hpp`, `muscl.cpp`)

격자선 방향 4셀 stencil `LL, L | R, RR`로 면 좌·우 상태를 만드는 MUSCL(κ = 0). 격자 저장 방식과 무관하다.

| 함수 | 하는 일 |
|---|---|
| `minmodSlope`, `vanAlbadaSlope`, `venkatakrishnanSlope`, `unlimitedSlope` | (후방 차분, 전방 차분) → 제한된 기울기 |
| `limitedSlope(dm, dp, h, opt)` | `opt.limiter`에 따라 위 함수 선택 |
| `toCharacteristic`, `fromCharacteristic` | 법선 n 방향 특성 변수 ↔ 원시 변수 차분 (셀 상태에서 고정) |
| `cellSlope(Wm, W, Wp, n, h, gas, opt)` | 셀 하나의 제한된 기울기 (원시 또는 특성 변수에서 제한) |
| `musclFaceStates(LL, L, R, RR, n, h, gas, opt)` | 면 좌·우 상태. 밀도·압력이 음수가 되면 그쪽만 1차로 |

옵션 `MusclOptions`: `limiter` = `None`(정확도 시험용) / `Minmod` / `VanAlbada`(기본) / `Venkatakrishnan`, `variables` = `Primitive`(기본) / `Characteristic`, `venkatK`(ε² = (K h)³).
van Albada는 TVD 형태(극값에서 기울기 0)로 구현했다.

## 빌드와 테스트

필요한 것: g++ (C++17), CMake ≥ 3.16. 테스트 프레임워크 doctest(헤더 하나)는 `third_party/`에 포함되어 있다.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build -j
ctest --test-dir build --output-on-failure     # 또는 ./build/cfd2d_tests
```

### 서버에 CMake가 없을 때

연구실 서버에는 시스템 CMake와 pip가 없다. 관리자 권한 없이 쓰려면 공식 바이너리를 홈에 풀어 둔다.

```bash
mkdir -p ~/opt && cd ~/opt
curl -LO https://github.com/Kitware/CMake/releases/download/v3.30.5/cmake-3.30.5-linux-x86_64.tar.gz
tar xzf cmake-3.30.5-linux-x86_64.tar.gz
echo 'export PATH=$HOME/opt/cmake-3.30.5-linux-x86_64/bin:$PATH' >> ~/.bashrc
```

## 정확도 차수 검증 (MMS)

```bash
python3 tools/mms/derive_mms.py                 # sympy로 소스항 유도 → verification/mms/mms_euler_generated.hpp
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
python3 tools/mms/run_order_study.py --order 1 -- --scheme first                     # 1차 Roe
python3 tools/mms/run_order_study.py --order 2 -- --scheme muscl --limiter vanalbada --vars primitive
python3 tools/sod/run_sod.py --plot verification/sod/sod.png                       # Sod 진동 검사
python3 tools/mms/run_order_study.py --truncation                             # 절단오차 R(Ū)/V (반복 없음)
```

- `--` 뒤의 인자는 `mms_euler`에 그대로 전달된다(`--scheme`, `--limiter`, `--vars`, `--venkat-k`, `--tol`, `--max-iter`). 결과는 `verification/mms/results_*.md`, `verification/sod/results.md`.
- 정해: Roy et al.(2004) 형태의 sin/cos 조합, 아음속(최대 M ≈ 0.67), [0,1]², 무차원(ρ∞ = 1, a∞ = 1, p∞ = 1/γ).
- `verification/mms/mms_euler.cpp`, `verification/sod/sod1d.cpp`는 검증 전용 하네스다(균일 직교 격자 / 1D 선, ghost 2층, 의사시간 4단 RK / SSP-RK3). 설계 문서 1–2단계의 mesh/residual/time 모듈이 생기면 그것으로 교체한다.
- 경계: ghost 셀 2층에 정해 셀 평균(MMS), 0-기울기 외삽(Sod). 소스항과 정해 셀 평균은 3×3 Gauss 적분.
- 오차: 셀 값 − 정해 셀 평균, L1·L2는 셀 평균, L∞는 최대. 관측 차수 p = ln(e_2h/e_h)/ln 2.
- 이론 차수와 0.2 넘게 차이 나면 ⚠ 표시와 함께 의심 원인 목록을 출력하고 종료 코드 1을 돌려준다.

## 정상해 수렴 가속 비교

MMS 케이스(MUSCL, 리미터 없음, 균일 초기장, 잔차 1e−10까지)에서 의사시간 기법을 단계별로 비교한다.

```bash
tools/convergence/run_study.sh 128 build-petsc   # 결과: verification/convergence/summary_N128.md, convergence_N128.png
```

| `mms_euler` 옵션 | 기법 |
|---|---|
| `--integrator rk4 --dt global` | 명시적 4단 RK, 전역 Δt (기준선) |
| `--integrator rk4 --dt local` | 1) 국소 시간 간격 |
| `--integrator lusgs --cfl 1000` | 2) LU-SGS (행렬 없는 Jameson–Yoon 근사 Jacobian, 1차) |
| `--integrator newton --cfl 10` | 3) Newton–Krylov: PETSc TSPSEUDO, 전체 잔차의 채색 유한차분 Jacobian, GMRES + ILU(1) |

Newton–Krylov는 PETSc가 필요하다(기본 빌드에는 포함되지 않음). PETSc 옵션은 `PETSC_OPTIONS` 환경변수로 덮어쓸 수 있다.

```bash
# PETSc (홈 디렉터리 설치, 시스템 변경 없음)
cd ~/opt && curl -LO https://web.cels.anl.gov/projects/petsc/download/release-snapshots/petsc-3.22.2.tar.gz
tar xzf petsc-3.22.2.tar.gz && cd petsc-3.22.2
./configure PETSC_ARCH=arch-opt --with-cc=mpicc --with-cxx=mpicxx --with-fc=0 --download-f2cblaslapack --with-debugging=0
make PETSC_DIR=$PWD PETSC_ARCH=arch-opt all
# cfd2d
export PKG_CONFIG_PATH=$HOME/opt/petsc-3.22.2/arch-opt/lib/pkgconfig
cmake -S . -B build-petsc -DCMAKE_BUILD_TYPE=Release -DCFD2D_WITH_PETSC=ON && cmake --build build-petsc -j
```

## MPI 병렬 (`verification/parallel/`)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCFD2D_METIS_DIR=$HOME/opt/petsc-3.22.2/arch-opt   # METIS 없으면 블록 분할만
cmake --build build -j
mpiexec -n 4 build/mms_mpi 128 --scheme muscl --limiter vanalbada --partition metis   # mms_euler와 같은 옵션 + --partition, --timing, --no-overlap
ctest --test-dir build -R parallel                                                   # 1·2·4·8 랭크에서 직렬과 일치 확인
python3 tools/parallel/scaling.py --partition block                                  # strong/weak scaling (조용한 시간에)
```

설계 `docs/mpi_design.md`, 결과 `verification/parallel/RESULTS.md`. METIS는 PETSc를 `--download-metis --with-cmake-exec=...`로 다시 configure해서 얻었다.

## 테스트 목록 (`tests/test_roe.cpp`)

| 대상 | 확인 내용 |
|---|---|
| `physicalFlux` | 손계산 값, S에 대한 선형성, 법선속도 0이면 압력항만 |
| `roeAverage` | 같은 두 상태의 평균 = 그 상태, √ρ 가중치 |
| `hartenEntropyFix` | δ 밖에서 \|λ\| 그대로, λ=0에서 δ/2, δ에서 연속, 항상 ≥ \|λ\|, δ≤0이면 꺼짐 |
| `roeWaves` | Σαr = ΔU, Σλαr = ΔF·n (Roe 성질), 점프 없으면 파동 없음 |
| `roeFlux` | **균일 유동에서 = 물리 플럭스**, **좌우 교환 시 F(L,R,S) = −F(R,L,−S)**, \|S\|에 비례, 초음속에서 완전 풍상, 엔트로피 보정은 음속점 근처에서만 작동 |

상태 5개 × 면 벡터 5개의 모든 조합으로 돌리며, 허용 오차는 상대 1e−11 ~ 1e−13.

## 솔버 실행과 검증 케이스 (`cases/`, `verification/VALIDATION.md`)

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
tools/validation/run_validation.sh           # 격자 생성 → 모든 케이스 실행 → 기준값과 비교 (약 20분)
build/cfd2d cases/wedge/case.cfg             # 케이스 하나 (격자는 tools/grids/make_grids.py로 먼저 생성)
python3 tools/mms/run_order_study.py --exe build/ns_mms --order 2 -- --mu 0.01 --grid wavy   # 점성 MMS, 곡선 격자
```

| 케이스 | 기준 | 결과 요약 |
|---|---|---|
| Navier–Stokes / Euler MMS (직교, 비직교 격자) | 이론 차수 2 | 가장 조밀한 쌍에서 1.85–2.08 |
| 압축성 Couette·Poiseuille (점성 가열, 주기 채널) | 정해 | u, T 2.00차 |
| Taylor–Couette (회전 원통, O-격자) | 정해 | u_θ, T 1.93–1.99차 |
| Prandtl–Meyer 팽창 M = 2, 10° | 정해 | p2/p1 +0.003 %, M2 −0.005 % (240 × 160) |
| 비점성 원기둥 M = 0.05–0.2 | d'Alembert (CD → 0) | CD 약 3차로 감소, `low_mach_fix`로 M 무관 |
| 초음속 압축 경사면 M = 2, 10° | 경사 충격파 정해 | 충격파 각 +0.017°, p2/p1 +0.006 % |
| NACA 0012 Euler M = 0.5, α = 1.25° | 패널법 + 압축성 보정, 가짜 항력 → 0 | VALIDATION.md |
| NACA 0012 Euler M = 0.8, α = 1.25° | 격자 수렴 | VALIDATION.md |
| 층류 평판 Re = 1e5 | Blasius | Cf 1.4 % 이내, CD +1.2 % |
| 난류 평판 SA, Re = 5e6 | TMR ZPG 평판, 로그 법칙 | Cf(0.97) 외삽 2.721e−3 (2.1차), 로그층 κ 0.403 (SA 0.41) |
| NACA 0012 SA, M = 0.15, α = 10°, Re = 6e6 | TMR NACA 0012 (C-격자, wake cut) | 512 C-격자 CL 1.0857 / CD 0.01242 (v0 449 × 129: 1.0909 / 0.01292) |
| 원기둥 Re = 40 (정상) | 문헌 범위 | L/D 2.29, CD 1.558 (격자 외삽) |
| 원기둥 Re = 100 (와류 방출, dual time BDF2) | Williamson St = 0.1644 | St 0.1643 (시간 외삽), BDF2 시간 차수 1.97 |
| Lid-driven cavity Re = 100 (등온 벽) | Ghia et al. (1982) | u 0.5 %, v 0.9 % (U_lid 기준) |
| 음속 희박파 (1D) | 정확한 Riemann 해 | 엔트로피 보정 없으면 팽창 충격 → 보정으로 제거 |
