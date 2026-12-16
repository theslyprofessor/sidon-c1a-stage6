# Stage-6 Affine Split Upper Bound for the Sidon Set Autocorrelation Constant (C_1a <= 1.502664613332974903)

Standalone verification bundle for the Sidon set autocorrelation constant `C_1a`:

- **Certified upper bound:** `C_1a <= 50760535562227597612794955707808320823296 / 33780349328675905325007335513737584369001`
- **Exact decimal:** `1.5026646133329749028267097... < 1.502664613332974903`
- **Improvement over `[NW2026-1a]` (`1.502664613333028237*`):** `-5.3334e-14`
- **Improvement over Stage 5 (`1.502664613332992808*`):** `-1.7905e-14`
- **Grid & witness:** Nonnegative integer step function `s6.bin` on `N = 16,777,216` equal cells of `[-1/4, 1/4]`, obtained by applying two consecutive rounded affine splits to Stage 4 of `[NW2026-1a]` (`s4.bin`, SHA-256 `747ea4fe9cc15b5f949c17930d1b74408a2e1fdfb4b90dea41282f321961322d`):
  - Stage 5 (`N = 8,388,608`): `(a, b, D) = (30758060705, 56351958250, 10^17)` -> `s5.bin` (SHA-256 `f0a5279ca17365412c04bac315f98e400febefc6905d50befdc1c2c5f59e2a0c`)
  - Stage 6 (`N = 16,777,216`): `(a, b, D) = (22423886703, 41773144045, 10^17)` -> `s6.bin` (SHA-256 `9f4c91d712bcc20ee9a5165305454f1ca8e104fe729934dd16b842e5f562fe4f`)
- **Exact sum:** `S = 23525672007426823616128`
- **Unique peak:** `M = 24785417754993944146872536966703281652` at zero-based lag `k = 27,618,739` (`ties = 1`, `direct_match = 1`)

## Contents

- `certify_c1a_stage6.py` -- Standalone pure-Python 3 stdlib zero-float verifier (0 AST float violations, Kronecker `P * P` self-tests vs `O(N^2)` direct sum, exact rational reduction, 6/6 planted-error negative controls).
- `verify_ntt3.c` -- Independent C99 3-prime 60-bit NTT/CRT checker (`P1 * P2 * P3 > 3.81e45 >> M`) with direct `O(N)` peak recomputation across all `33,554,431` lags.

## Verification

```bash
python3 -W error certify_c1a_stage6.py
clang -O3 verify_ntt3.c -o verify_ntt3
# After reproducing s6.bin from [NW2026-1a] Stage 4 + Stages 5-6 via refine_affine.c:
./verify_ntt3 s6.bin 16777216
```
