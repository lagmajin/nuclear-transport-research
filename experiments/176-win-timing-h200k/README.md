# Exp176 — H=200k chrono timing (multi-H convergence point)

- Date: 2026-12-24
- Category: `win` (timing / window efficiency control point; naming follows `docs/04-naming-and-categories.md`)
- Status: complete

## 1. Purpose

Add the missing H=200k point between Exp169 (H=100k) and Exp170 (H=1M) in the chrono timing / window-efficiency convergence series (Issue #4 / Exp154c timing axis). This is a low-risk measurement increment (same harness, one H change) to confirm the gain/vc plateau is smooth rather than an artifact of the 100k→1M jump.

## 2. Setup (identical to Exp169/170 except H)

- 3D 16x16x16, xyz periodic, `b=0.15`, source (8,8,8), `S=5`, `H=200000`.
- Certified scan + rho(M2) bound: `m_pos=9`, `m_cert=24`, tightened rho in `[0.94168, 0.94987]`, activation criterion (`rhoLow>0.90 AND m_cert>=1.25*m_pos`) = yes.
- Window W=f `[alpha,beta]=[0.1,4.0]` (mean-preserving RR/split, unbiased B control). Analog = window disabled `(0,0)`.
- Build: `C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` (warning-free). Run: exit 0 (with `C:\msys64\ucrt64\bin` on PATH for runtime DLL resolution).

## 3. Results (from `results/exp176_timing_h200k.txt`)

| policy | mean/T_ref | maxW/T_ref | mean cost | var*cost | regret | gain vs never |
|---|---:|---:|---:|---:|---:|---:|
| never (analog) | 1.0000 | 153.2 | 27.4 | 2.2e-05 | 1.332 | 1.000 |
| always (window) | 0.9985 | 22.21 | 33.2 | 1.6e-05 | 1.000 | 1.332 |
| criterion | 0.9985 | 22.21 | 33.2 | 1.6e-05 | 1.000 | 1.332 |

| stage timing | setup(field+rho cert) | MC analog | MC window |
|---|---:|---:|---:|
| wall ms | 22.5 | 1205.0 | 1909.3 |
| us/root-history | - | 1.205 | 1.909 |
| total incl setup (ms) | - | 1227.6 | 1931.8 |

## 4. Reading (C measurement; window control is B, rho cert is A-equivalent)

- H=200k fills the 100k→1M gap smoothly: gain 1.332 (200k) sits with the H>=100k plateau (100k 1.327, 1M 1.318) and above the small-H inflated value (40k 1.490, 10k 1.983). Analog vc is 2.2e-5 (same plateau as 100k/1M); window vc stays 1.6e-5.
- Cost overhead remains the same structural +~21% mean-step / +~58% us/root-history (27.4->33.2, 1.205->1.909 us/root); setup 22.5ms is a fixed cost (1.8%/1.2% of total incl setup at H=200k), consistent with the Exp168-170 amortization curve.
- Mean/T_ref stays ~1.0 (0.9985 window, within MC noise; mean-preserving by construction, not a bias signal). maxW/T_ref suppressed 153.2 -> 22.21.
- No new mechanism claim; this is one measured point (one seed base / one field). It supports the existing "plateau by H>=100k" reading but does not replace parent-seed/multi-base CI (Exp173/174/154c).

## 5. Files

- `src/main.cpp` — Exp176 harness (Exp170 with H=200000).
- `CMakeLists.txt`
- `results/exp176_timing_h200k.txt` — raw stdout (UTF-8/LF).

## 6. Next

- Fold into docs/05 index and roadmap timing table (same increment).
- Remaining research value is in Exp154c (W=Tref strict reference / multi-seed CI / dense-Jacobi field consistency) or Exp155b / tail-model correction, not more one-line H sweeps.
