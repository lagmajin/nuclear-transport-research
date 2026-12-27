# Exp187 — aScale absorption certification probe (Exp155b step b, strong-side mapping)

- Date: 2026-12-26
- Category: `win` (window activation certification robustness; Exp155b follow-up)
- Status: complete (observation-only diagnostic harness; strong-absorption side)

## 1. Purpose

First empirical entry point for Exp155b step (b): exercise the Exp186 `CertScan` status diagnostics over a parameter sweep using the existing, **unchanged** `certScan` / `certify` / `buildM2` / `jacobi` functions. Adds an additive `Model.aScale` multiplier on the absorption `a(x,y)` (default `1.0`, so every existing harness is behavior-identical) and calls `certScan` on a fresh `Model` per scale, mapping Collatz rho bounds / status / iterations vs absorption strength. No guard, no early reject-break, no control-flow change — pure observation.

## 2. Scope and safety

Only the **strong-absorption side** `aScale ∈ {1.30, 1.15, 1.00}` is swept. Stronger absorption lowers the spectral radius and stays in the fast accepted-certify regime (the upper Collatz bound drops below `rhoTol=0.95` and `certify` early-decides). The weak-absorption side (`aScale<1`, toward the rho~0.95 knife-edge and possible rho>=1 non-contraction) is deliberately deferred: there the bounds can straddle the threshold, `certify`'s long power-method fallback (`itMax=20000`) may run, and the reject/undecided/non-converge statuses need a dedicated iteration/time-bounded firing harness (Exp155b step b proper, future Exp188+), plus 2D/1D geometries. This experiment does not claim to have fired `rejected_rho_ge` / `undecided_or_cap` / `no_positivity`; on the swept strong-side field every case is `accepted`.

## 3. Setup

Exp186/Exp176 H=200k chrono harness: 3D 16x16x16 xyz periodic, `b=0.15`, barrier `bx=10`, `S=5`, `H=200000`, baseSeed `20261223`, window `W=f [alpha=0.1, beta=4.0]`, certify `rhoTol=0.95` (activation gate in main is `rhoLow>0.90 && mCert>=1.25*mPos`). Build: `C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` (warning-free). Run: exit 0 with `C:\msys64\ucrt64\bin` on PATH. Raw stdout: `results/exp187_ascale_probe_h200k.txt`.

## 4. Results

Baseline `aScale=1.0` reproduces the known Exp176/Exp186 accepted field exactly: rho `[0.94168, 0.94987]`, m_pos=9, m_cert=24, tighten iters 1, scan iters 178, activate yes; never mean 1.0000 / maxW 153.2 / cost 27.4 / vc 2.2e-5; window 0.9985 / 22.21 / 33.2 / 1.6e-5; gain 1.332.

Sweep (fresh Model per scale, `certScan` unchanged):

| aScale | rhoLow | rhoHigh | status | mPos | mCert | iters | tightIters |
|---:|---:|---:|---|---:|---:|---:|---:|
| 1.30 | 8.8792e-01 | 8.9680e-01 | accepted | 9 | 24 | 142 | 158 |
| 1.15 | 9.1196e-01 | 9.2113e-01 | accepted | 9 | 24 | 103 | 138 |
| 1.00 | 9.4168e-01 | 9.4987e-01 | accepted | 9 | 24 | 178 | 1 |

## 5. Reading (C measurement; certification code A-equivalent)

- Monotonic response confirmed: strengthening absorption lowers the Collatz spectral-radius bounds (`aScale` 1.30 -> ~0.89, 1.15 -> ~0.92, 1.00 -> ~0.94-0.95), all accepted with the Exp186 `status` field populated. This verifies the additive `aScale` harness and the Exp186 diagnostic status over a real parameter range, and fixes the empirical direction for the deferred boundary work.
- The known field sits at rhoHigh=0.94987, razor-thin below the 0.95 certify accept threshold; weakening absorption is the correct direction to probe non-certification (the roadmap's "strong-absorption aScale" phrasing was ambiguous — stronger absorption moves away from rho>=1, not toward it). This probe resolves that direction empirically.
- No window/RR/split decision or activation control flow was changed; fail-closed activation (`mCert=-1`/rho=0 -> activate=false -> analog never) is preserved. mean/T ~1.000, unbiased.

## 6. Files / numbering

- `src/main.cpp` — Exp186 chrono+status harness + additive `Model.aScale` and the strong-side sweep block.
- `CMakeLists.txt` — target `exp187-win-ascale-probe`.
- `results/exp187_ascale_probe_h200k.txt` — raw stdout (UTF-8/LF).
- 187 is the next global free number after Exp186. The parallel-session half-done `exp155-anisotropic-exponent-opt` (stashed in that environment's `stash@{0}`, not this repo) restores to 188+; the Exp155b weak/extreme + 2D/1D bounded firing harness is also future Exp188+.
