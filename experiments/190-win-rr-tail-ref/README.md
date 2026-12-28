# Exp190 — Window RR/split zero-mass & apples-to-apples second-moment reference

- Date: 2026-12-27
- Category: `win` / `tail` (Issue #2 tail reference; RR/split estimator weight/normalization correctness)
- Status: complete (read-only diagnostics + MC verification; one suspected normalization bug **rejected**, one reference/estimand mismatch **confirmed**; refines the Exp189 window conclusion)

## 1. Purpose

Exp189 added a robust empirical-exceedance + model-beyond-max lognormal hybrid. It corrected the **analog** tail extrapolation (ratio to exact dense `E/T²=1.8311`: 0.893 → 0.983) but did **not** improve the **window** variant (0.829 → 0.821). Two candidate explanations were left open:

- **H1 — zero-mass / RR-kill normalization bug.** The MC loop collects only `if (sc > 0.0) ws.push_back(sc)` and then sets `n = ws.size()`, `k = n/100`. If Russian roulette kills whole source histories (`sc = 0`), those zeros are excluded and every empirical/tail average is normalized by the *positive* count `n`, not by total histories `S*H`. The unconditional second moment would then need the killed/zero probability mass.
- **H2 — reference / estimand mismatch.** RR + splitting are variance-reduction transforms that preserve the mean score `E[sc]` but deliberately change (typically reduce, via tail compression) the second moment `E[sc²]`. The dense solve `uDense = 1.8311` is the **analog / importance-sampling** second moment (the M2 kernel `coeff = fac²/q` in `buildM2` has no RR/split terms). Comparing the *window* tail extrapolation to the *analog* dense value may therefore be an apples-to-oranges bias metric. The valid tail-accuracy check for the window is model vs the window's **own empirical** second moment.

Exp190 tests both with direct measurements instead of assuming a fix.

## 2. Code facts (`190-win-rr-tail-ref/src/main.cpp`, copied from Exp189)

`runHistory` (Exp189/190 lineage L106–177):
- Importance transport weight correction `w *= (1/dirs)/q` (L152), then on a scoring boundary `stt==0`: `score += w; break` (L153); `stt==-1` terminates without score (L154).
- Window block only when `alpha>0` (L158–172), with `pred = w*F[next]/wRef`:
  - **split** `pred > beta=4.0` (L160–166): `nsplit=ceil(pred/beta)` (cap 64); pushes `nsplit-1` siblings with weight `w/nsplit` onto the stack and continues the current particle at `w/nsplit`.
  - **Russian roulette** `pred < alpha=0.1` (L167–171): survival probability `ps = pred/alpha`; if `U(rng) >= ps` the particle `break`s (killed, **no** score added, no boost); otherwise it survives with the unbiased RR boost `w /= ps`.
- Split siblings and RR survivors are all aggregated into the single `score` accumulator by the outer `while (!st.empty())` loop; `runHistory` returns one aggregate score per source history, which is `0` only if the whole particle tree is killed before any scoring event.

MC collection (L364–373): one `runHistory` per `(seed si, history h)`, `S=5`, `H=2,000,000`, `N_tot = S*H = 10,000,000` source histories/variant; `if (sc>0) ws.push_back(sc)`. `k/n = 0.01` is forced by `k = n/100`, so the printed `k/n=0.0100` does **not** reveal the positive count or kill fraction — which Exp159/189 never printed.

## 3. Exp190 diagnostics (additive; existing eImplied/eHybrid and all fits unchanged)

Inside the existing per-source tail block, after the Exp189 hybrid print:

```
nTot   = S*H;  fPos = n / nTot;                         // positive source-history fraction
m2Cond = eBelow + eEmpTop;                              // (1/n) sum_all ws^2 = E[sc^2 | sc>0]
m2Uncond        = fPos * m2Cond;                        // zero-mass (hurdle) correction
eHybridUncond   = fPos * eHybrid;
eImpliedUncond  = fPos * eImplied;
```

The identity `E[X²] = P(X>0)·E[X² | X>0]` for a non-negative score that is `0` on the killed complement is exact probability-mass (hurdle) accounting — **not** a constant tuned to the dense answer. `tailBeyondMax` (the fitted lognormal `E[W² 1_{W>Wmax}]` far-tail integral) is also printed separately to check the Exp189 extrapolation mechanism.

## 4. Build / run

Copy of Exp189 single `main.cpp` → `190-win-rr-tail-ref` (Exp123/159/189 deterministic f/M2/dense solve, tail/Vuong, hybrid unchanged; H=2,000,000 × S=5 = 10M histories/variant; argv `0`=analog, `1`=window). Build: `C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` (warning-free). Run exit 0 with `C:\msys64\ucrt64\bin` on PATH; cmd `>` redirect to UTF-8/LF raw stdout: `results/exp190-analog.txt`, `results/exp190-window.txt`.

## 5. Results (exact dense analog reference `E_actual/T² = 1.8311`, rho=0.9465)

| variant | N_tot | n_pos | f_pos | M2_cond/T² | tailBeyondMax/T² | eHybrid/T² | eImplied/T² | dense/T² | ratio_cond (=uncond) vs dense |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| analog (0) | 10,000,000 | 10,000,000 | **1.0000** | 1.8007 | 0.0000 | 1.8007 | 1.6360 | 1.8311 | **0.9834** |
| window (1) | 10,000,000 | 10,000,000 | **1.0000** | 1.5019 | 0.0008 | 1.5028 | 1.5173 | 1.8311 | **0.8202** |

Fit params unchanged (analog μ=-7.771 σ=1.080, GPD ξ=-0.198; window μ=-8.272 σ=0.968, GPD ξ=-0.399); Vuong lognormal wins overwhelmingly for both.

## 6. Conclusions — honest, and a refinement of Exp189

- **H1 (zero-mass / RR-kill normalization bug) is rejected at these settings.** `f_pos = 1.0000` for both analog and window: `n_pos = N_tot = 10,000,000`, i.e. essentially zero source histories return `sc=0`. At `alpha=0.1, beta=4.0`, splitting redundancy plus aggregate descendant scoring means an RR kill of one low-weight particle does not zero the whole source history. The hurdle correction is exactly `×1` and changes no number; the `if(sc>0)` filter and `n=ws.size()` denominator are therefore safe here. The `f_pos`/unconditional diagnostics are kept because more aggressive RR (`alpha`), weaker splitting, or other fields/geometries could produce whole-tree kills where the zero mass is real and the `f_pos` normalization matters.
- **H2 (reference / estimand mismatch) is confirmed and quantified.** The window tail model is accurate against the window's **own** empirical second moment: `eHybrid/T²=1.5028` and `eImplied/T²=1.5173` vs `M2_cond/T²=1.5019` (within ~1%; the old eImplied is slightly *high*, not low). The persistent ~0.82 ratio to the dense `1.8311` is because the **windowed RR/split estimator has a genuinely lower score second moment** — splitting compresses the heavy tail (`Wmax=0.027` vs analog `0.473`; `maxW` 153→22 measured independently in Exp176–188), which is the intended variance reduction. The dense M2 equation (`buildM2`, `coeff=fac²/q`) contains no RR/split terms, so `1.8311` is the analog/IS second moment and is not the window estimator's target. This turns the Exp159/189 "window ~17% underestimation" hedge into a measured statement: it was a cross-estimator reference difference, not tail-model bias. A window-aware (RR/split-inclusive) dense/RR-split second-moment reference remains future work.
- **Refinement of the Exp189 analog "correction works" claim.** `tailBeyondMax` (the parametric `E[W² 1_{W>Wmax}]` far-tail extrapolation) is negligible for both variants (`0.0000` analog, `0.0008` window in `T²` units; for analog `aM2≈4.34`, fitted `P(W>Wmax)≈4e-11`, so the model expects ~0 weights beyond the observed max in 10M draws). The Exp189 hybrid gain `0.893 → 0.983` therefore comes from **preserving the empirical top-k exceedance sum `eEmpTop`** that the old `eImplied` replaced by the MLE conditional mean `eCond` — i.e. removing a self-inflicted loss/smoothing of observed far-tail mass — **not** from successful unseen-tail parametric extrapolation. The residual analog gap `M2_cond=1.801` vs dense `1.831` (~1.7%) is finite-sample/seed variation plus modest tail-shape discrepancy (the negative GPD shapes ξ=-0.198/-0.399 indicate a bounded/short excess endpoint and lognormal σ≈1, so at H=10M there is no large unobserved power-tail reservoir for this fitted model to fill). True unseen-tail extrapolation (and a window-appropriate exact reference) remains an open problem; no factor was tuned to `1.8311`.

## 7. Classification / limits

Empirical `f_pos`/`M2_cond`/moments are B/MC (correct weights, RR boost already inside `runHistory`, exact hurdle mass identity); `uDense`/rho are A-equivalent deterministic solves. The `f_pos` correction is an exact probability identity but a verified **no-op** (`f_pos=1`) in this calibrated setup, not a new estimator or a fitted factor. Single field, one baseSeed, S=5, H=10M; the window reference conclusion is an estimand-semantics finding on this field/settings, not a proof for all RR/split regimes. Negative/rejected hypothesis and the Exp189 interpretation refinement are recorded rather than hidden.

## 8. Files / numbering

- `src/main.cpp` — Exp189 tail/Vuong/dense/hybrid harness + Exp190 `[Exp190 m2ref]` zero-mass & empirical-M2 diagnostics (additive; no control-flow or estimator change).
- `CMakeLists.txt` — target `exp190-win-rr-tail-ref`.
- `results/exp190-analog.txt`, `results/exp190-window.txt` — raw stdout (UTF-8/LF).
- 190 is the next global free number after Exp189. The parallel-session half-done `exp155-anisotropic-exponent-opt` (stashed in that environment's `stash@{0}`, not this repo's stash list) restores to 191+.
