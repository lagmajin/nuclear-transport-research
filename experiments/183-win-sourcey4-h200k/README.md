# Exp183 — y-offset source (sy=4) control at H=200k (high-absorption layer, window-effective)

- Date: 2026-12-26
- Category: `win` (source-position control / window-efficiency boundary measurement)
- Status: complete

## 1. Purpose

Modern-harness, converged-H replication of Exp161 (`161-source-y4-periodic`, y=4, H=10k, gain 1.332 window-effective). Completes the coupled x/y source-position pair at H=200k alongside Exp182 (x=4, window-ineffective, gain 0.907). Unlike x (periodic wrap / +x escape topology), y couples directly to the layered absorption: `a(y)=0.20` for `y<=hi` or `y>gy-hi` with `hi=gy/4=4`, so y=4 sits on the high-absorption layer boundary.

## 2. Setup

Identical field/harness to Exp176/Exp182 except source y: `sx=8, sy=4, sz=8` (center was 8,8,8; Exp161 topology, verified in `161-source-y4-periodic/src/main.cpp` L335). 3D 16x16x16, xyz periodic, `b=0.15`, barrier `bx=10`, `S=5`, `H=200000`, baseSeed `20261223`, window `W=f [alpha=0.1, beta=4.0]` (analog `(0,0)`). Certified scan + rho(M2) bound is source-independent: `m_pos=9`, `m_cert=24`, rho in `[0.94168, 0.94987]`, activation criterion = yes. Build: `C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` (warning-free). Run: exit 0 with `C:\msys64\ucrt64\bin` on PATH.

## 3. Results (from `results/exp183_sourcey4_h200k.txt`)

| policy | mean/T_ref | maxW/T_ref | mean cost | var*cost | regret | gain vs never |
|---|---:|---:|---:|---:|---:|---:|
| never (analog) | 1.0000 | 123.9 | 26.5 | 1.3e-06 | 1.296 | 1.000 |
| always (window) | 1.0010 | 21.77 | 30.7 | 1.0e-06 | 1.000 | 1.296 |
| criterion | 1.0010 | 21.77 | 30.7 | 1.0e-06 | 1.000 | 1.296 |

Timing: setup 15.3 ms, MC analog 960.4 ms (0.960 us/root-history), MC window 1131.8 ms (1.132 us/root-history), total incl setup 975.8/1147.2 ms.

Exp161 H=10k reference (same y=4 topology): gain 1.332, vc 1.3e-6/1.0e-6, maxW/T 62.33/16.07, cost 26.5/30.6, mean/T 1.0000/1.0005.

## 4. Reading (C measurement; window control is B, rho cert is A-equivalent)

- **Window remains effective at y=4 after H convergence.** gain 1.296 (~1.3x FOM), vc 1.3e-6 -> 1.0e-6, maxW/T_ref suppressed 123.9 -> 21.77, with a modest mean-step cost overhead 26.5 -> 30.7 (+16%) repaid by variance reduction. This reproduces the Exp161 H=10k direction (1.332) and matches the center/z ~1.33x plateau, in contrast to Exp182 x=4 (gain 0.907, window non-beneficial).
- Regime observation: y=4 high-absorption layer gives much lower typical variance (never var*cost 1.3e-6) than center (2.2e-5) or x=4 (2.5e-4), consistent with stronger absorption truncating most histories into short, light-tailed paths. Rare deep excursions still produce large single weights (maxW/T 123.9) that RR/split controls; the net FOM stays positive. The x=4 periodic-wrap/escape topology instead yields short mixed paths where window actions do not suppress a tail and can perturb a few histories (Exp182 maxW 21.0 -> 41.7). These mechanisms are hypotheses, not proven; the robust fact is the measured source-topology/absorption dependence of window efficiency.
- mean/T_ref ~1.000 for both policies: unbiased, window mean-preserving; rho certification is source-independent as expected.
- **Caveats / classification:** one seedBase (20261223), S=5, H=200k, single field. Parent-seed / multi-base formal CI (Exp173/174/154c) was not run for y=4, so the ~1.3x point estimate is consistent with Exp161/center but formal significance is unestablished. Descriptive C control, not a universal boundary.

## 5. Files

- `src/main.cpp` — Exp176/Exp169 chrono harness with source `sx=8, sy=4, sz=8` (coordinate patch verified applied; cf. the Exp177 label-only mismatch fixed in `e916822`).
- `CMakeLists.txt` — target `exp183-win-sourcey4-h200k`.
- `results/exp183_sourcey4_h200k.txt` — raw stdout (UTF-8/LF).

## 6. Numbering note / next

- 183 is the next global free number after Exp182. The parallel-session half-done `exp155-anisotropic-exponent-opt` (stashed in that environment's `stash@{0}`, not present in this repo's stash list) should restore to **184+** after src completion/build check (roadmap fe85d90 / 2026-12-25/26 unification notes).
- The x/y H=200k source pair (Exp182/183) is complete. Meaningful follow-ups: parent-seed / multi-base CI for x=4 and y=4 to test whether the FOM differences are significant (Exp154c/173/174 style), or the open Exp154c (W=Tref strict reference) / Exp155b (rho>=1 certScan guards) / lognormal tail-model correction (Issue #2). No more one-line H sweeps; the H convergence curve (10k/40k/100k/200k/1M) is settled.
