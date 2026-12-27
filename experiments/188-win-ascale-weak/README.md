# Exp188 — Weak-side aScale near-threshold probe (Exp155b step b continuation)

- Date: 2026-12-26
- Category: `win` (certification robustness / Exp155b absorption-scale follow-up)
- Status: complete (observation-only weak-absorption probe; non-monotonic scoping result)

## 1. Purpose

Exp187 mapped the STRONG-absorption side (`aScale` 1.30/1.15/1.00) and confirmed rho decreases as absorption strengthens, all accepted. Exp188 probes the WEAK side `aScale={0.95, 0.90}` to test the natural hypothesis that reducing absorption raises the Collatz spectral-radius bounds toward / over the 0.95 certify threshold (the hypothesized rho>=1 / reject / undecided regime for Exp155b step b). Same Exp186/187 chrono + Exp186 status-diagnostics harness; additive `Model.aScale`; `certScan`/`certify`/`buildM2`/`jacobi` unchanged; observation only (no guard, no early reject-break, no control-flow change).

## 2. Setup

Exp187/Exp176 H=200k chrono harness: 3D 16x16x16 xyz periodic, `b=0.15`, barrier `bx=10`, `S=5`, `H=200000`, baseSeed `20261223`, window `W=f [alpha=0.1, beta=4.0]`, certify `rhoTol=0.95` (decideAt; main activation gate is `rhoLow>0.90 && mCert>=1.25*mPos`). `aScale` multiplies `a(x,y)`; 1.0 = original. Build: `C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` (warning-free). Run: exit 0 with `C:\msys64\ucrt64\bin` on PATH. Raw stdout: `results/exp188_ascale_weak_h200k.txt`.

## 3. Results

Baseline `aScale=1.0` (center source, fresh run) reproduces Exp176/Exp186/Exp187 deterministic MC stats: rho `[0.94168, 0.94987]`, m_pos=9, m_cert=24, tighten 1 / scan 178, activate yes; never mean 1.0000 / maxW 153.2 / cost 27.4 / vc 2.2e-5; window 0.9985 / 22.21 / 33.2 / 1.6e-5; gain 1.332 (wall timing differs per run; total incl setup 872.2 / 1211.4 ms).

Weak-side sweep (fresh Model per scale, `certScan` unchanged):

| aScale | rhoLow | rhoHigh | status | mPos | mCert | iters | tightIters |
|---:|---:|---:|---|---:|---:|---:|---:|
| 0.95 | 9.0374e-01 | 9.1270e-01 | accepted | 9 | 30 | 188 | 163 |
| 0.90 | 9.1127e-01 | 9.2033e-01 | accepted | 9 | 30 | 174 | 154 |

(For reference, Exp187 strong side: 1.15 -> [0.91196,0.92113], 1.30 -> [0.88792,0.89680], mCert 24; baseline 1.00 -> [0.94168,0.94987], mCert 24.)

## 4. Reading (surprising negative / scoping result; C measurement; cert code A-equivalent)

- **Non-monotonic in global absorption scale.** The calibrated `aScale=1.0` field is the measured peak of the Collatz bounds (~0.94-0.95). Strengthening absorption (Exp187: 1.15 ~0.92, 1.30 ~0.89) AND mild weakening (Exp188: 0.95 ~0.91, 0.90 ~0.92) both LOWER rho. The simple hypothesis "uniformly scale absorption to drive rho>=1 / non-contraction" is NOT supported over the sampled range {0.90-1.30}; the operator stays comfortably subcritical and certifies at every tested scale (all `accepted`, nonPos=0, means stable).
- Therefore the Exp155b step (b) goal of empirically firing `rejected_rho_ge` / `undecided_or_cap` / rho>=1 is NOT reachable by a uniform global `a()` multiplier around this calibrated field. It likely requires a structural/topological perturbation — barrier strength/position (`bx`), geometry (2D/1D), the +x escape topology, or a genuinely multiplying local parameter — plus a dedicated iteration/time-bounded harness for certify's long power-method fallback near the threshold. This redirects, rather than closes, Exp155b.
- The Exp186 `CertScan.status` diagnostics populate correctly on both the strong (Exp187) and weak (Exp188) sweeps. No reject/undecided/no_positivity state actually fired in the tested near-field scales, so those status branches remain compile-verified recording only; their MC verification awaits the structural/bounded harness (future Exp189+).
- mean/T ~1.000 for both policies: unbiased, window mean-preserving; activation fail-closed unchanged.

## 5. Caveats / classification

Observation-only; no guard, early-break, or activation control-flow change. One field, H=200k, S=5, baseSeed 20261223, scales {0.90,0.95,1.00,1.15,1.30}. Descriptive replicate/parameter C measurement, not a proof of global monotonicity (only sampled scales and one geometry). Exp160/161/162 source-position controls and the center/z symmetry (Exp176/177) are separate from this absorption-scale probe.

## 6. Files / numbering

- `src/main.cpp` — Exp187 chrono+status+aScale harness with weak-side scales and Exp188 labels.
- `CMakeLists.txt` — target `exp188-win-ascale-weak`.
- `results/exp188_ascale_weak_h200k.txt` — raw stdout (UTF-8/LF).
- 188 is the next global free number after Exp187. The parallel-session half-done `exp155-anisotropic-exponent-opt` (stashed in that environment's `stash@{0}`, not this repo's stash list) restores to 189+.
