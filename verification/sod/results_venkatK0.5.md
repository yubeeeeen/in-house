# Sod shock tube, N = 200, t = 0.2, Venkatakrishnan K = 0.5

진동 판정: TV 증가량 / 정해 TV ≤ 1% (ρ, u, p 모두)

| 기법 | 리미터 | 재구성 변수 | L1(ρ) | TV 증가 ρ | TV 증가 u | TV 증가 p | 진동 없음 |
|---|---|---|---:|---:|---:|---:|:---:|
| 1차 | – | – | 1.305e-02 | 0.06% | 0.36% | 0.30% | O |
| MUSCL | minmod | primitive | 4.113e-03 | 0.18% | 0.17% | 0.14% | O |
| MUSCL | minmod | characteristic | 4.222e-03 | 0.14% | 0.19% | 0.17% | O |
| MUSCL | vanalbada | primitive | 3.151e-03 | 0.36% | 0.16% | 0.14% | O |
| MUSCL | vanalbada | characteristic | 3.244e-03 | 0.15% | 0.18% | 0.15% | O |
| MUSCL | venkat | primitive | 2.801e-03 | 0.91% | 0.36% | 0.37% | O |
| MUSCL | venkat | characteristic | 2.908e-03 | 0.38% | 0.29% | 0.31% | O |
