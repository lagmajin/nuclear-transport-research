# Exp182 — x-offset source (sx=4) control at H=200k (window-ineffective topology)

- Date: 2026-12-26
- Category: `win` (source-position control / window-efficiency boundary measurement)
- Status: complete

## 1. Purpose

Modern-harness, converged-H replication of the Exp160 negative source control. Exp160 (`160-source-x4-periodic`, x=4, H=10k, S=5, baseSeed 20261223) found the standard weight window **ineffective** at the x=4 source position (gain vs analog ≈ 0.940), unlike center/y/z positions where the window gave ~1.3x. This re-runs x=4 at H=200k with the Exp176/177 chrono harness to test whether that negative direction survives H convergence or was small-H noise.

## 2. Setup

Identical field/harness to Exp176 (center H=200k) except source x: `sx=4, sy=8, sz=8` (center was 8,8,8; Exp160/Exp073 x-offset topology). 3D 16x16x16, xyz periodic, `b=0.15`, barrier `bx=10`, `S=5`, `H=200000`, baseSeed `20261223`, window `W=f [alpha=0.1, beta=4.0]` (analog = `(0,0)`). Certified scan + rho(M2) bound is source-independent: `m_pos=9`, `m_cert=24`, rho in `[0.94168, 0.94987]`, activation criterion (`rhoLow>0.90 AND m_cert>=1.25*m_pos`) = yes. Build: `C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` (warning-free). Run: exit 0 with `C:\msys64\ucrt64\bin` on PATH (runtime DLL resolution).

## 3. Results (from `results/exp182_sourcex4_h200k.txt`)

| policy | mean/T_ref | maxW/T_ref | mean cost | var*cost | regret | gain vs never |
|---|---:|---:|---:|---:|---:|---:|
| never (analog) | 1.0000 | 21.01 | 17.1 | 2.5e-04 | 1.000 | 1.000 |
| always (window) | 1.0003 | 41.72 | 17.1 | 2.8e-04 | 1.102 | 0.907 |
| criterion | 1.0003 | 41.72 | 17.1 | 2.8e-04 | 1.102 | 0.907 |

Timing: setup 17.3 ms, MC analog 672.0 ms (0.672 us/root-history), MC window 661.2 ms (0.661 us/root-history), total incl setup 689.3/678.4 ms.

Reference points (same modern harness / field): Exp176 center (8,8,8) H=200k gain 1.332, vc 2.2e-5/1.6e-5, cost 27.4/33.2, maxW 153.2/22.21; Exp177 z=3 H=200k identical to center (z-translation symmetry); Exp161 y=4 H=10k gain 1.332; Exp160 x=4 H=10k gain 0.940.

## 4. Reading (C measurement; window control is B, rho cert is A-equivalent)

- **Negative direction reproduces at converged H.** At x=4 the window gives no FOM benefit: point estimate gain 0.907 (~9% worse than analog), regret 1.102, and window var*cost (2.8e-4) is slightly above analog (2.5e-4), with mean particle-step cost unchanged (17.1 both). This matches the sign of Exp160 H=10k (0.940) and contrasts with the ~1.33x benefit at center/y/z. The window-efficiency gain is therefore **source-topology / regime dependent**, not a field-wide constant.
- Observed regime differences vs center: lower maxW/T_ref (21 vs 153) and lower mean cost (17.1 vs 27.4), but higher var*cost (2.5e-4 vs 2.2e-5; i.e. higher per-history estimator variance `var*cost/cost`). The periodic x topology has a single escape seam (+x exit at x=16 with -x wrap 1->16); x=4 reaches that seam image in few wrap steps, plausibly giving shorter, topologically-mixed paths where standard RR/split actions rarely suppress a heavy tail and occasional actions perturb a few histories (window maxW 21.0 -> 41.7) without repaying overhead. This mechanism is a hypothesis, not proven; the robust fact is the measured non-benefit.
- mean/T_ref ~1.000 for both policies: unbiased, window mean-preserving; rho certification is source-independent as expected.
- **Caveats / classification:** one seedBase (20261223), S=5, H=200k, single field. Parent-seed / multi-base formal CI (Exp173/174/154c) was not run for x=4, so the ~9-10% FOM gap is within plausible seed-set variation; the corroboration with Exp160 (independent H/harness, same negative sign) strengthens the direction but does not establish a universal boundary. This is a descriptive C control, not a proof that windows are always harmful near x=4.

## 5. Files

- `src/main.cpp` — Exp176/Exp169 chrono harness with source `sx=4, sy=8, sz=8` (coordinate patch verified applied; cf. the Exp177 label-only mismatch fixed in `e916822`).
- `CMakeLists.txt` — target `exp182-win-sourcex4-h200k`.
- `results/exp182_sourcex4_h200k.txt` — raw stdout (UTF-8/LF).

## 6. Numbering note / next

- 182 is the next global free number after edge line Exp181. The parallel-session half-done `exp155-anisotropic-exponent-opt` (stashed in that environment's `stash@{0}`, not present in this repo) should restore to **183+** after src completion/build check (roadmap fe85d90 / 2026-12-26 unification note).
- Meaningful follow-ups: x=4 parent-seed / multi-base CI to test whether gain<1 is significant (Exp154c-style), y=4 H=200k to complete the coupled x/y source pair, or the open Exp154c (W=Tref strict reference) / Exp155b (rho>=1 certScan guards) / lognormal tail-model correction (Issue #2). Do not add more one-line H sweeps; the H convergence curve (10k/40k/100k/200k/1M) is settled.
