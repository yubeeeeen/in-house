load average at end: 43.86 47.32 29.69

| case | iterations | residual evals | wall [s] |
|---|---:|---:|---:|
| 0 RK4 global dt | 5677 | 22705 | 91.73 |
| 1 RK4 local dt | 5206 | 20821 | 60.75 |
| 2 LU-SGS CFL 1000 | 1649 | 1649 | 7.73 |
| 3 Newton-Krylov | 14 | 1353 | 5.27 |
