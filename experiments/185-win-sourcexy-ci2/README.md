# Exp185 — Second seedBase replication of x/y parent-seed CI (H=200k, base 20261224)

- Date: 2026-12-26
- Category: `win` (parent-seed replicate CI / independent multi-base robustness; Exp174 second-base precedent)
- Status: complete

## 1. Purpose

Independent second seedBase (`20261224`; Exp184/first base was `20261223`) replication of the Exp184 x=4 / y=4 parent-seed CI, closing the single-base caveat recorded for the source-control FOM claims (Exp182 x=4 pooled gain 0.907, Exp183 y=4 pooled gain 1.296; Exp184 base-A parent CI x=4 0.926 / y=4 1.319). Same Exp183/184 chrono + two-position CI harness; only the global seedBase constant and labels differ. Parent seeds remain `baseSeed + 101*(si+1)`, si=0..4, S=1, H=200000, never `(0,0)` and window `(0.1,4.0)`.

## 2. Build / run

`C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` (warning-free). Run exit 0 with `C:\msys64\ucrt64\bin` on PATH. Raw stdout (pooled y=4 baseline at base B + both CI blocks): `results/exp185_sourcexy_ci2_h200k.txt`.

## 3. Two-base parent-seed CI comparison (5 parents/position/base; vc mean, gain = neverVc/winVc)

| position | base A (20261223, Exp184) gain | base B (20261224, Exp185) gain | A window vc (CV) | B window vc (CV) | A never vc (CV) | B never vc (CV) |
|---|---:|---:|---|---|---|---|
| x=4 (Exp182) | 0.926 | **1.049** | 2.777e-4 (10.84%) | 2.677e-4 (5.71%) | 2.570e-4 (5.99%) | 2.808e-4 (16.87%) |
| y=4 (Exp183) | 1.319 | **1.303** | 1.029e-6 (0.89%) | 1.020e-6 (2.31%) | 1.357e-6 (7.28%) | 1.329e-6 (11.67%) |

Base-B per-parent vc (×1e-4 x; ×1e-6 y):
- x=4 never 2.5/2.4/2.5/3.2/3.4, window 2.6/2.6/2.5/2.9/2.8. Window is slightly lower on the two high-never-variance parents (si=3 3.2→2.9, si=4 3.4→2.8), similar elsewhere.
- y=4 never 1.4/1.3/1.1/1.6/1.3, window 1.0/0.99/1.0/1.1/1.0. Window stays tightly ~1.0e-6 across all parents.

All reruns positive mean (`nonPos=0`); per-position mean CV <0.0022 (x ~0.0003, y <0.0022). Pooled y=4 baseline at base B: gain 1.271, vc 1.3e-6/1.0e-6, maxW/T 147.9/25.8, cost 26.5/30.6 (consistent with Exp183 base A 1.296).

## 4. Reading (C replicate CI; window control B, rho cert A-equivalent)

- **y=4 window benefit is robust across bases.** gain 1.319 (A) / 1.303 (B); window vc tightly ~1.02–1.03e-6 with low parent CV (0.89% / 2.31%) versus never spread (7.28% / 11.67%). RR/split reliably controls the rare deep weights (maxW/T ~124–148 -> ~17–26) in the high-absorption-layer regime. Confirms Exp183 pooled and Exp161 H=10k (1.332).
- **x=4 conclusion refined: neutral / no reproducible benefit, NOT a proven harm.** Base A gave gain 0.926 (window mildly worse, mixed per-seed signs); base B gives 1.049 (window mildly better), with the small FOM-difference sign flipping between independent parent sets. The Exp160 H=10k 0.940 and Exp182 pooled 0.907 negative point estimates sit within seed-set variation; on base B the window is marginally positive when analog hits high-variance parents. The robust statement is that the standard window provides **no meaningful, reproducible FOM benefit at the x=4 periodic-wrap/+x escape topology** (gain hovers ~0.93–1.05, around 1), in clear contrast to the stable ~1.3x benefit at center/y/z. Multi-base parent CI prevents overclaiming a sharp "window harmful" boundary from a single seed block.
- Unbiasedness/non-negativity/mean-preserving hold across both bases and all 40 parent reruns (nonPos=0, meanCV ≪ 1%).

## 5. Caveats / classification

Two bases × 5 parents/position, single field, H=200k, S=5 pooled + S=1 parent reruns. Descriptive replicate CV (C), not a formal hypothesis test or universal threshold; Exp154c formal multi-base CI / W=Tref strict reference / dense-Jacobi field consistency remain open. No RNG seed or result value was tuned; base B uses the independent `20261224` parent-stream set (`baseSeed+101*(si+1)`).

## 6. Files / numbering

- `src/main.cpp` — Exp184 two-position CI harness with baseSeed 20261224 and Exp185 labels.
- `CMakeLists.txt` — target `exp185-win-sourcexy-ci2`.
- `results/exp185_sourcexy_ci2_h200k.txt` — raw stdout (UTF-8/LF).
- 185 is the next global free number after Exp184. The parallel-session half-done `exp155-anisotropic-exponent-opt` (stashed in that environment's `stash@{0}`, not in this repo's stash list) restores to **186+** after src completion/build check.
