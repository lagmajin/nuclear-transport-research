# Exp197 — Converged first-moment adjoint importance on a rejected field (production fail-closed analog F)

- Date: 2026-12-27
- Category: `win` (Exp155b fail-closed production analog importance; Exp154c adjacent; Issue #4)
- Status: complete (additive observation-only MC; exact Exp194/195/196 regression; constructive hypothesis confirmed)

## 1. Purpose

Exp196 tested fail-closed analog on a rejected field (`aScale=0.1`, `rejected_rho_ge`, `mCert=-1`, rhoLow≈0.9506, rhoHigh≈0.988) with a valid positive first-moment adjoint, but built that adjoint from the positivity-wave minimum `mPos=9` jacobi steps. It was strictly positive yet tiny in the interior/source region and gave extreme importance weights (`mean=0.0234, sd=3.82, maxW≈2622, vc≈287`) — an unconverged-wavefront artifact, not a clean analog estimator. Exp197 tests the constructive fix: **iterate the same first-moment adjoint to a generous fixed convergence count independent of the second-moment M2 window certification**, then re-run analog `never` on the same rejected field. The conceptual point: window/RR-split variance reduction is correctly deactivated when the *second-moment* operator is near/over contraction (rho≥1), but the *first-moment* adjoint for ordinary analog transport remains valid because the mean transport is substochastic via `+x` leakage and positive absorption `s=1-a>0`.

## 2. Method (additive; bounded experiment-side cap, not the certify fallback)

Copy Exp196 (`196-reject-analog-validf`) → `197-reject-adjoint-converged`. Accepted baseline, Exp188 aScale sweep, Exp194 structural cert sweep, Exp195 zero-field fail-closed block and Exp196 minimal-wavefront valid-F block are unchanged and reproduce exactly. Exp197 adds one sibling block:

```
Model rm7; rm7.aScale = 0.1;
CertScan rc7 = certScan(rm7, rhoTol=0.95);          // rejected_rho_ge, mPos=9, mCert=-1
const int N_CONV = 400;                              // fixed generous first-moment Jacobi/power cap
vector<double> vf7(N,0), vR7(N,0);
for (k=0; k<N_CONV; ++k) jacobiStep(rm7, vf7, vR7);  // f_new = P f + b (undamped mean power/Jacobi), no RNG
src7=nodeIndex(...); vfSrc7=vf7[src7]; vfMin7=min(vf7); pos7 = vfSrc7>0 && vfMin7>0;
act7 = (rhoLow>0.90) && (mCert>=1.25*mPos);          // false (mCert=-1)
rNev7 = runMc(rm7, vf7, vf7, S=5, H=200000, seed, 0.0,0.0, sx,sy,sz);   // analog never, alpha=beta=0
print status / adjoint steps+magnitudes / analog mean,sd,cost,vc,maxW,finite; flush.
```

`N_CONV=400` is an experiment-side fixed iteration count on a sparse `N=16³=4096`, ~6-dir operator (cheap matvec), deliberately NOT the certify long power fallback (`itMax=20000`) and with no change to `certify`/`certScan`/`jacobiStep`/`runMc`/activation/`stepResolve`. Window `always` (`alpha=0.1`) is still deliberately not run on the rejected field: with valid positive F it would be numerically finite (no `wRef=0` NaN), but `activate=false` because rho≥1 window variance is uncertified — the real fail-closed policy reason. Build: g++16.2.0 UCRT64 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free; exe exit 0; cmd `>` UTF-8/LF `results/exp197-convf.txt`.

## 3. Results

Regression exact (Exp194/195/196/188/176): baseline accepted gain 1.332; Exp188 aScale 0.95/0.90 accepted; Exp194 structural rows (aScale 0.0/0.1 `rejected_rho_ge` mCert=-1 rhoLow 0.95089/0.95063 rhoHigh 1.000/0.988; dirs=2 iters 40044 accepted; others accepted); Exp195 zero-field fail-closed (`activate=false`, analog f=0 mean 0.1667 finite); Exp196 minimal-wavefront valid-F (mPos=9, mean 0.0234 sd 3.8155 maxW 2622 vc 286.98) all reproduce; Exp197 block appends.

Three-way fail-closed analog comparison on the rejected/zero-importance spectrum (1M analog histories each, H=200k×S=5):

| importance on rejected field | adjoint steps | vfSrc / vfMin | mean | sd | cost | vc | maxW | finite |
|---|---:|---|---:|---:|---:|---:|---:|---|
| Exp195 `F=0` uniform/exit (aScale=0) | 0 | 0 / 0 | 0.1667 | 0.0000 | 193.1 | 0 | 0.1667 | yes (degenerate zero-info) |
| Exp196 positivity-wave adjoint (aScale=0.1) | mPos=9 | ~0 / ~0 (tiny, print 0.0000) | 0.0234 | 3.8155 | 19.7 | 2.87e2 | 2622.3 | yes (extreme weights) |
| **Exp197 converged adjoint (aScale=0.1)** | **400** | **0.1517 / 0.1021** | **0.1518** | **0.0001** | **88.5** | **3.71e-7** | **0.1527** | **yes (stable)** |

Exp197 raw lines:

```
rejected field: status=rejected_rho_ge mPos=9 mCert=-1 rhoLow=9.5063e-01 rhoHigh=9.8798e-01 activate=false
converged adjoint: jacobiSteps=400 (positivity min mPos=9) vfSrc=0.1517 vfMin=0.1021 positive=yes
analog never MC conv-F: histories=1000000 mean=0.1518 sd=0.0001 cost=88.4966 vc=3.7076e-07 maxW=0.1527 finite=yes window always=SKIPPED (fail-closed activate=false)
```

## 4. Conclusions

- **Constructive hypothesis confirmed: the Exp196 high variance was an unconverged-adjoint artifact, not a fundamental failure of first-moment importance on a rejected second-moment field.** Filling in the same adjoint with independent first-moment power/Jacobi iterations (400 vs the positivity minimum 9) raises interior/source magnitude from tiny to O(0.1), the importance ratio `q=imp/sumI` and likelihood correction `(1/6)/q` become moderate, and analog `never` runs finite with stable, non-extreme weights (`maxW≈0.153`, `sd≈1e-4`, `vc≈3.7e-7`, mean 0.1518) — comparable scale to the zero-field uniform score (0.1667) but now a properly importance-shaped, low-variance transport estimate.
- **Production fail-closed principle (MC-supported):** second-moment M2 window certification (`rho>=1` reject → do not activate RR/split variance reduction) is independent of first-moment adjoint validity for analog transport. The fail-closed policy correctly keeps the window/RR-split estimator deactivated on the near/over-contractive field, while the analog `never` policy remains safe and efficient using a first-moment adjoint converged independently of M2 certification. This is the constructive answer to the Exp195/196 "what F does production analog use on reject" open item: an independently-converged mean adjoint is viable; the mPos positivity minimum and the zero/uniform field are inadequate extremes.
- **Honest limits / Exp198+ core:** `N_CONV=400` is a fixed generous iteration count, not a residual-tolerance convergence proof; O(0.1) magnitudes and stable MC strongly suggest adequate first-moment convergence for this 16³ field, but a production policy should iterate to a first-moment residual/change tolerance with a cap, and/or retain/last-good a previously certified adjoint across a transient reject. Single calibrated 3D field, seed 20261223, H=200k×S=5. `aScale=0.1` gave rhoHigh=0.988 (<1.0; `aScale=0` reached exactly 1.0000); true `rhoHigh>1` non-contraction, a competing non-scoring `+x` kill / real exit-topology change with a separate detector rhs (`stepResolve:46`, `buildM2`, `residual`), and a one-config-per-process driver with a hard wall-clock deadline into `certify`/`certScan` remain dedicated Exp198+ core/topology work. Window `always` was not run on the rejected field (fail-closed), and no window FOM/gain is claimed there.

## 5. Classification

B/MC runtime + importance-quality measurement (analog `alpha=0` `runMc`, H=200k×S=5, finite/variance/weight checks) over A-equivalent deterministic first-moment adjoint power iteration and `certScan` reject status (no MC RNG in the operator solves). Single field/seed; reject trigger, convergence count and weights are specific to extreme absorption removal / this topology. The verified claim is fail-closed analog safety + converged-mean-adjoint importance viability; rejected-field window/RR-split estimator accuracy is explicitly NOT claimed (it stays deactivated). rhoTol/decideAt 0.95 and `crit=activate?always:never` unchanged.

## 6. Files / numbering

- `src/main.cpp` — Exp196 win fail-closed/valid-F harness + Exp197 additive `[Exp197 ...]` converged-adjoint analog block before notes; certify/activation/runMc/stepResolve/accepted baseline unchanged.
- `CMakeLists.txt` — target `exp197-reject-adjoint-converged`.
- `results/exp197-convf.txt` — raw stdout (UTF-8/LF).
- 197 is the next global free number after Exp196. The parallel-session stashed `exp155-anisotropic-exponent-opt` (not in this repo's stash list) restores to 199+; Exp198 is the natural number for the dedicated Exp155b deadline/exit-topology/guarded-driver or production last-good-F core harness if pursued.
