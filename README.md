# cfd2d

연구실 2D 압축성 Navier–Stokes 유한체적 솔버. 설계는
[설계 문서](https://claude.ai/artifact/FxvLXqzGfNnA6VLSPwniSP)를 따르며 모듈 단위로 구현한다.

## 현재 구현된 모듈

| 모듈 | 파일 | 내용 |
|---|---|---|
| core (일부) | `src/core/types.hpp` | `Real`, `Vec2` |
| gas (일부) | `src/gas/ideal_gas.hpp` | `Prim`, `Cons`, 음속·총엔탈피·보존변수 변환 |
| **flux** | `src/flux/roe.hpp`, `roe.cpp` | 1차 Roe 플럭스 + Harten 엔트로피 보정 |

### flux 모듈 함수

| 함수 | 하는 일 |
|---|---|
| `physicalFlux(W, S, gas)` | 물리 플럭스 F(W)·S |
| `roeAverage(L, R, gas)` | Roe 평균 (√ρ 가중) |
| `hartenEntropyFix(λ, δ)` | \|λ\| < δ 이면 (λ²+δ²)/(2δ) |
| `roeWaves(L, R, n, gas)` | 4개 특성파의 고유값 λ, 세기 α, 고유벡터 r |
| `roeFlux(L, R, S, gas, opt)` | ½[(F_L+F_R)·n − Σ\|λ\|*αr]·\|S\|, 엔트로피 보정은 음향파(q∓a)에만 |

규약: `S`는 면적 벡터(n·ΔS), n은 L → R 방향. 엔트로피 보정 임계값은 δ = ε(\|q̂\|+â), ε 기본값 0.1 (`RoeOptions::entropyFixFactor`, 0이면 끔).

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
python3 tools/mms/run_order_study.py --out verification/mms/results.md        # 이산화 오차 (정상해까지 반복)
python3 tools/mms/run_order_study.py --truncation                             # 절단오차 R(Ū)/V (반복 없음)
```

- 정해: Roy et al.(2004) 형태의 sin/cos 조합, 아음속(최대 M ≈ 0.67), [0,1]², 무차원(ρ∞ = 1, a∞ = 1, p∞ = 1/γ).
- `verification/mms/mms_euler.cpp`는 검증 전용 하네스다(균일 직교 격자, 1차 FV 잔차, 국소 Δt 명시적 반복). 설계 문서 1–2단계의 mesh/residual/time 모듈이 생기면 그것으로 교체한다.
- 경계: ghost 셀 1층에 정해 셀 평균. 소스항과 정해 셀 평균은 3×3 Gauss 적분.
- 오차: 셀 값 − 정해 셀 평균, L1·L2는 셀 평균, L∞는 최대. 관측 차수 p = ln(e_2h/e_h)/ln 2.
- 이론 차수와 0.2 넘게 차이 나면 ⚠ 표시와 함께 의심 원인 목록을 출력하고 종료 코드 1을 돌려준다.

## 테스트 목록 (`tests/test_roe.cpp`)

| 대상 | 확인 내용 |
|---|---|
| `physicalFlux` | 손계산 값, S에 대한 선형성, 법선속도 0이면 압력항만 |
| `roeAverage` | 같은 두 상태의 평균 = 그 상태, √ρ 가중치 |
| `hartenEntropyFix` | δ 밖에서 \|λ\| 그대로, λ=0에서 δ/2, δ에서 연속, 항상 ≥ \|λ\|, δ≤0이면 꺼짐 |
| `roeWaves` | Σαr = ΔU, Σλαr = ΔF·n (Roe 성질), 점프 없으면 파동 없음 |
| `roeFlux` | **균일 유동에서 = 물리 플럭스**, **좌우 교환 시 F(L,R,S) = −F(R,L,−S)**, \|S\|에 비례, 초음속에서 완전 풍상, 엔트로피 보정은 음속점 근처에서만 작동 |

상태 5개 × 면 벡터 5개의 모든 조합으로 돌리며, 허용 오차는 상대 1e−11 ~ 1e−13.
