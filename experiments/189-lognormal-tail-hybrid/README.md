# Exp189 — Robust hybrid lognormal-tail correction (Exp159 finite-tail bias)

- Date: 2026-12-26
- Category: `tail` (Issue #2 lognormal tail model correction; model-assisted extrapolation)
- Status: complete (implemented + MC-verified against the exact dense second moment; **mixed result**: analog corrected, window not)

## 1. Purpose

Exp159 (H=10M) established that the lognormal tail-MLE extrapolation of E[W²] is systematically low versus the exact dense solve `E_actual/T² = 1.8311`: analog ratio 0.8934 (~11% low), window ratio 0.8286 (~17% low), essentially unchanged from H=1M. μ/σ/Vuong were H-stable and lognormal won Vuong overwhelmingly, so this is not model-selection error or MC noise — it is structural finite-tail / threshold extrapolation bias. Exp159 §4 concluded that more MC (even 100M) is inefficient and that an analytical/model-side tail correction is needed. Exp189 tests one principled, non-fudge correction.

## 2. Bias mechanism identified in Exp159 code (`159-lognormal-h10m/src/main.cpp` L419-440)

The Exp121-159 estimator is internally a consistent hybrid mixture:
- body: `eBelow = (1/n) Σ_{i=k}^{n-1} ws_i²` (weights ≤ threshold u=ws[k], k=n/100),
- tail: `(k/n) * eCond`, where `eCond = E_model[W² | W>u]` from the fitted conditional lognormal (`exp(2μ+2σ²)·surv2/survL`, `survL=P_model(W>u)`).

There is no simple normalization bug (the empirical body fraction `(n-k)/n` and `1/(n-k)` conditional average cancel to `eBelow`; `k/n` is the deliberate empirical tail mixing weight). The correctable structural weakness: the estimator **discards the actual observed top-k weights** `ws[0..k-1]` and replaces the entire `[u,∞)` tail with the fitted conditional mean. For a heavy tail (Hill ξ≈0.4 analog) the MLE conditional mean smooths down the far-tail mass carried by the largest observed weights, so the analytic tail integral under-covers the real exceedance contribution.

## 3. Exp189 correction (robust empirical-exceedance + model-beyond-max)

Keep the empirical information that was discarded; use the parametric model only for the genuinely unobserved region beyond the sample maximum `M = ws[0]`:

```
eEmpTop       = (1/n) Σ_{i=0}^{k-1} ws_i²                         # observed exceedances [u,M], empirical
tailBeyondMax = exp(2μ+2σ²) · 0.5·erfc(aM2/√2),  aM2=(ln M−μ−2σ²)/σ   # E[W² 1_{W>M}], fitted lognormal
eHybrid       = eBelow + eEmpTop + tailBeyondMax
```

Regions are disjoint (`<u` empirical body, `[u,M]` empirical exceedances, `(M,∞)` model extrapolation), so there is no double count. The existing `eImplied` is kept and printed alongside for comparison. `survL` and empirical `k/n` are printed as a tail-probability miscalibration diagnostic. No constant is tuned to the exact answer; the formula is a standard order-statistic/parametric-tail hybrid.

## 4. Build / run

Exp159 single `main.cpp` copied to `189-lognormal-tail-hybrid` (Exp123/159 deterministic f/M2/dense solve unchanged; H=2,000,000 × S=5 = 10M histories/variant; argv `0`=analog, `1`=window). Build: `C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` (warning-free). Run exit 0 with `C:\msys64\ucrt64\bin` on PATH; cmd `>` redirect (UTF-8, unlike the old PowerShell UTF-16 Exp159 artifacts). Raw stdout: `results/exp189-analog.txt`, `results/exp189-window.txt`.

## 5. Results (exact dense reference `E_actual/T² = 1.8311`, rho=0.9465)

| variant | survL | k/n | Wmax | old E_implied/T² (ratio) | hybrid E/T² | **hybrid ratio** |
|---|---:|---:|---:|---|---:|---:|
| analog (argv 0) | 0.0195 | 0.0100 | 0.4725 | 1.6360 (0.8934) | **1.8007** | **0.9834** |
| window (argv 1) | 0.0022 | 0.0100 | 0.0270 | 1.5173 (0.8286) | **1.5028** | **0.8207** |

Lognormal fit params unchanged from Exp159 (analog μ=-7.771 σ=1.080; window μ=-8.272 σ=0.968); Vuong lognormal wins overwhelmingly for both.

## 6. Reading — honest mixed outcome

- **Analog: correction works.** Preserving the observed top exceedances and adding only the beyond-max model tail moves the implied second moment from 1.636 to 1.801, i.e. ratio to the exact dense value 0.893 → **0.983** (~10.7% under → ~1.7% under). This supports the identified mechanism: the Exp121-159 estimator smoothed away real far-tail mass that the empirical largest weights carry; the hybrid restores most of it without fitting a factor to 1.8311.
- **Window: correction does NOT transfer (0.829 → 0.821, essentially unchanged/slightly worse).** The windowed/RR-split distribution has a distinct, unresolved tail structure: (i) severe model-vs-empirical tail-probability miscalibration (`survL=0.0022` vs empirical exceedance fraction `k/n=0.0100`, ~4.5×; analog is 0.0195 vs 0.0100, ~2×), and (ii) strongly compressed weights (`Wmax=0.027` vs analog 0.473) because RR/splitting reshapes the tail. The empirical-exceedance + analog-lognormal-beyond-max hybrid does not recover the window gap.
- **Conceptual caveat (do not over-claim window "underestimation"):** RR/splitting is a variance-reduction mechanism that intentionally changes (typically lowers) the second moment of the modified weight estimator while preserving the first moment. The dense `E_actual=1.8311` is the analog/adjoint second moment and is the correct ground truth for the analog tail method; for the windowed estimator there is no separate dense windowed E[W²] reference here. Exp159 already noted the lower window E_implied is partly expected tail-lightening from RR/split, not purely bias. The window ~0.82 ratio to the common analog exact value therefore mixes (a) expected window second-moment reduction and (b) residual tail-fit miscalibration; Exp189 shows the analog finite-tail hybrid does not fix it. A window-specific tail treatment (or a window-appropriate variance reference) is separate future work, not a universal correction factor.

## 7. Classification / limits

Model-assisted tail extrapolation: the empirical body+exceedance sum is observed (B/MC), the `(W>Wmax)` lognormal integral is model-dependent (C); the dense `E_actual`/rho are A-equivalent deterministic solves. Analog improvement is an empirical finding on one calibrated field (one baseSeed, S=5, H=10M), not a proof of universal correction; window non-improvement is a recorded negative/scoping result. No constant was tuned to the exact answer.

## 8. Files / numbering

- `src/main.cpp` — Exp159 tail/Vuong/dense-solve harness + Exp189 hybrid block (existing eImplied kept; eHybrid + survL/k/n/Wmax diagnostics printed).
- `CMakeLists.txt` — target `exp189-lognormal-tail-hybrid`.
- `results/exp189-analog.txt`, `results/exp189-window.txt` — raw stdout (UTF-8/LF).
- 189 is the next global free number after Exp188. The parallel-session half-done `exp155-anisotropic-exponent-opt` (stashed in that environment's `stash@{0}`, not this repo) restores to 190+.
