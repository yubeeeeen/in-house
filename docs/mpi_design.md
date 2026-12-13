# ⑧ MPI 영역 분할 병렬화 설계 (승인됨, 구현 완료: verification/parallel/RESULTS.md)

목표: METIS 분할 + ghost(halo) 셀 교환 + Isend/Irecv로 계산과 통신을 겹치기.
명시적 기법은 1·2·4·8 프로세스에서 직렬과 **비트 단위로 같은 결과**를 내고, 내재적(LU-SGS)은 수렴 허용치 수준에서 일치한다.

## 0. 전제와 범위

- cfd2d에는 아직 mesh/residual/time 모듈이 없고, 실행 코드는 MMS 하네스(정렬 격자, `(i, j)` 루프)뿐이다.
- METIS 분할은 직사각형이 아닌 임의 모양이므로 `(i, j)` 루프로는 돌 수 없다. 그래서 **첫 단계는 하네스 잔차를 면 목록(face list) 기반으로 바꾸는 것**이다. 이것이 설계 문서 2장의 면 기반 커널이고, 비정렬 확장에도 그대로 쓰인다.
- 범위: RK4(국소·전역 Δt), LU-SGS. Newton–Krylov(PETSc)는 직렬 유지. PETSc DMDA는 METIS 분할과 맞지 않으므로 별도 작업으로 남긴다.

## 1. 데이터 구조

```cpp
struct LocalMesh {                    // 한 랭크가 가진 부분 격자
    Index nOwned;                     // [0, nOwned)              소유 셀 (RCM 순서)
    Index nHalo;                      // [nOwned, nOwned+nHalo)   다른 랭크 셀, 이웃 랭크별로 연속 배치
    Index nBoundary;                  // 그 뒤                    물리 경계 ghost (정해 값, MMS)
    std::vector<GlobalIndex> globalId;          // 로컬 → 전역 셀 번호
    std::vector<Face> faces;                    // 소유 셀에 닿는 모든 면: L, R, LL, RR, S
    std::vector<Index> cellFaceOffset, cellFace;// CSR: 셀 → 면 (정해진 순서 W, E, S, N)
    std::vector<int8_t> cellFaceSign;
    std::vector<Index> interiorFaces, interfaceFaces;  // stencil이 halo를 안 쓰는 면 / 쓰는 면
};
struct HaloPlan {
    std::vector<int> neighbourRank;
    std::vector<Index> sendOffset, sendCells;   // CSR: 이웃별로 보낼 로컬 소유 셀
    std::vector<Index> recvOffset;              // 이웃별 halo 블록 시작 (recv는 바로 U[nOwned + ...]로)
};
```

- halo 폭 2: MUSCL stencil `LL, L | R, RR`이 두 칸까지 닿으므로, 소유 면의 stencil이 참조하는 모든 비소유 셀이 halo가 된다.
- halo 셀을 이웃 랭크별로 연속 배치해서 받는 쪽은 unpack 없이 바로 받는다. 보내는 쪽만 pack한다.
- 필드는 설계 문서대로 변수 우선 SoA로 보내며, 버퍼는 이웃마다 `4 × nSend` double 한 개.

## 2. 분할 (METIS)

1. 랭크 0이 전체 셀 인접 그래프(면 공유, CSR)를 만들고 `METIS_PartGraphKway`로 분할한다. 2D 수백만 셀까지는 직렬 분할로 충분하다.
2. 각 랭크는 자기 셀 + halo 2층 + 경계 ghost로 `LocalMesh`를 만들고, 이웃과 `HaloPlan`을 맞춘다(보낼 목록 = 상대의 받을 목록, 전역 번호로 검증).
3. 소유 셀은 RCM으로 재정렬한다(LU-SGS 순서, 캐시).
- METIS는 PETSc를 `--download-metis`로 다시 configure해서 얻거나 `~/opt`에 단독 빌드한다.
- 대안: 정렬 격자는 직사각형 블록 분할이 더 간단하고 통신량도 작다. 요청대로 METIS를 쓰되, 블록 분할도 `Partitioner` 구현 하나로 넣어 비교한다.

## 3. 비트 단위 재현성

- 면 플럭스를 셀에 더하는 순서가 직렬과 다르면 반올림이 달라진다. 그래서 잔차를 **셀 gather 방식**으로 계산한다: 셀마다 자기 면 플럭스를 W, E, S, N **고정 순서**로 더한다. 분할과 무관하게 같은 순서이므로 직렬과 비트 단위로 같다.
- 랭크 경계의 면은 양쪽 랭크가 같은 입력으로 각각 계산한다(중복 계산, 통신 없음). 입력과 코드가 같으므로 결과도 같다.
- 전역 Δt는 `MPI_Allreduce(MIN)`: 최소값은 순서와 무관하게 정확하다.
- 잔차 노름은 `MPI_Allreduce(SUM)` 순서에 따라 마지막 비트가 다를 수 있다. 종료 판정에만 쓰이므로, 비교 테스트는 반복 수를 고정해서 한다.

## 4. 통신과 계산 겹치기 (RK 단계마다)

```
pack send buffers (U of sendCells)
MPI_Irecv  for each neighbour  → halo block
MPI_Isend  for each neighbour
convert W, compute slopes, fluxes for interiorFaces      ← 통신과 겹침
MPI_Waitall
convert W / slopes of halo cells, fluxes for interfaceFaces
gather residual per owned cell (fixed W,E,S,N order)
```

- 겹침 효과는 interior 면 비율에 달려 있다(128²를 8분할하면 약 90%가 interior).
- 하네스의 LU-SGS는 순차 스윕이라 그대로는 병렬이 안 된다. 랭크 경계에서 이웃 ΔU를 0으로 두는 **block-Jacobi LU-SGS**로 바꾼다. 수렴 경로는 직렬과 달라지지만 수렴한 해는 허용치 안에서 같다.

## 5. 테스트 (ctest, `mpiexec -n 1, 2, 4, 8`)

| 테스트 | 기준 |
|---|---|
| 분할 일관성 | 모든 셀이 정확히 한 랭크에 소유, halo 송수신 목록이 전역 번호로 대칭, 면 수 보존 |
| RK4, 국소·전역 Δt, MUSCL + van Albada, 64², 200회 고정 | 직렬 결과와 **최대 차이 0** (비트 단위) |
| 1차 Roe, 같은 조건 | 최대 차이 0 |
| block-Jacobi LU-SGS, 잔차 1e−10까지 | 직렬 수렴해와 최대 차이 ≤ 1e−8, 반복 수 증가 기록 |
| 블록 분할 vs METIS 분할 | 둘 다 직렬과 비트 단위 동일 |

결과 비교는 각 랭크가 전역 번호와 함께 상태를 쓰고, 랭크 0이 모아 직렬 `--dump`와 비교한다.

## 6. 확장성 측정 스크립트

- strong scaling: 512² 고정, np = 1, 2, 4, 8, 16. 반복당 시간(설정 제외), 속도 향상, 효율.
- weak scaling: 랭크당 128² (np = 1, 2, 4, 8, 16 → 128², 181², 256², 362², 512²). 효율 T₁/T_p.
- 각 3회 반복의 최소값, load average와 함께 기록. CPU는 16코어(32스레드)이므로 16랭크까지만 측정한다.
- **주의**: 측정 중 서버 load average가 50~77이었다. 이 상태의 확장성 수치는 의미가 없으므로 스크립트는 load average가 일정 값(기본 4)을 넘으면 경고하고, 조용한 시간에 실행하길 권장한다.

## 7. 구현 순서 (승인 후)

1. 하네스 잔차를 `LocalMesh` 면 목록 + 셀 gather로 변경 (직렬, 현재 결과와 비트 단위 동일 확인)
2. `Partitioner`(METIS, 블록), `LocalMesh`/`HaloPlan` 생성 + 분할 일관성 단위 테스트
3. MPI halo 교환(Isend/Irecv, 겹치기), RK4
4. block-Jacobi LU-SGS
5. np 1·2·4·8 테스트, 확장성 스크립트

## 결정이 필요한 것

- METIS 확보 방법: PETSc 재configure(`--download-metis`, 약 15분) vs 단독 빌드.
- 정렬 격자에서 블록 분할을 함께 넣을지 (권장: 넣음, 비교용).
