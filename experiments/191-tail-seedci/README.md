# Exp191 — Per-seed second-moment replicate CI and unbiasedness z for the tail estimate

- Date: 2026-12-27
- Category: `tail` / `vr` (replication / parent-seed confidence interval; Issue #2 tail unbiasedness, Exp154c formal multi-base CI)
- Status: complete (additive diagnostics + MC verification; regression-identical to Exp189/190; `|z|≤3` unbiasedness check on analog)

## 1. Purpose

AGENTS.md requires that an unbiasedness claim be MC-verified with `|z| ≤ 3` (and non-negativity / support checks). Exp189/190 reported pooled point ratios against the exact dense second moment (`E/T²=1.8311`) and against the window's own empirical M2, but pooled the `S=5` parent seeds into one `ws` vector and printed no seed-to-seed spread, standard error, or z. Exp191 closes that rigor gap and is also the Exp154c "formal multiple base/parent-seed CI" piece for the tail/M2 estimate (the parent-seed harness pattern was Exp173/184/185).

Questions:
1. **analog**: is the empirical/hybrid second moment statistically consistent with the exact dense value once parent-seed MC noise is accounted for? Exp189 hybrid ratio was 0.9834 (~1.7% low); is that significant?
2. **window**: Exp190 said the ~0.82 ratio to the analog dense value is an RR/split cross-estimand difference, not tail bias. How precise/stable is the window estimator's own M2 across seeds, and how far is the analog-dense z once window seed noise is tiny?

## 2. Method (additive only; RNG stream and estimator unchanged)

Copied Exp190 single `main.cpp`. The MC loop already ran `S=5` parent seeds `si`, each `H=2,000,000` histories with `rng(baseSeed + 101*(si+1))`, pooling positive scores into `ws`. Exp191 adds, per seed:

```
seedSumsq[si] += sc*sc;  ++seedCnt[si];   // sc>0
++seedZero[si];                            // sc==0 (RR/split whole-tree kill)
```

These additions consume **no** RNG draws and do not change the `ws.push_back(sc)` path, so the pooled `ws`, all MLE/Vuong fits, `eImplied`, `eHybrid`, `f_pos`, and `M2_cond` are bit-for-bit (at printed precision) identical to Exp189/190 — a built-in regression check. After the existing Exp190 m2ref print, Exp191 reports per-seed empirical second moments:

```
M2_si   = (1/cntPos_si) * sumsq_si          # positive-count E[sc^2] for seed si
meanM2  = mean_s M2_si ;  sdM2 = sample SD (/(S-1)) ;  seM2 = sdM2/sqrt(S)
CV      = 100 * sdM2/meanM2
zDense  = (meanM2 - uSrc) / seM2            # uSrc = exact dense E[sc^2] source average
```

`zDense` semantics differ by variant and are labeled in the output: for **analog**, dense `1.8311` is the valid exact IS/analog second moment, so `|z|≤3` is the unbiasedness test; for **window**, the same number is explicitly labeled the established Exp190 **cross-estimand RR/split gap, NOT a bias test**, because the window estimator has a different (RR/split-reduced) second-moment estimand.

## 3. Build / run

`C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free; run exit 0 with `C:\msys64\ucrt64\bin` on PATH; `H=2,000,000 × S=5 = 10M` histories/variant, argv `0`=analog / `1`=window; cmd `>` redirect to UTF-8/LF `results/exp191-analog.txt`, `results/exp191-window.txt`.

## 4. Results (dense analog `E_actual/T² = 1.8311`, rho=0.9465; baseSeed 20261223)

| variant | pos / zeros / f_pos | per-seed M2/T² mean | sd | CV | z vs dense 1.8311 | hybrid / eImplied vs own M2 |
|---|---|---:|---:|---:|---:|---|
| analog (0) | 10,000,000 / 0 / 1.0000 | 1.8007 | 0.0888 | **4.93%** | **-0.767** (`|z|≤3`) | eHybrid 1.8007, eImplied 1.6360, M2 1.8007 |
| window (1) | 10,000,000 / 0 / 1.0000 | 1.5019 | 0.0039 | **0.259%** | -189.24 (cross-estimand, not bias) | eHybrid 1.5028, eImplied 1.5173, M2 1.5019 |

Regression: every Exp189/190 figure reproduced exactly (analog hybrid 1.8007 / ratio 0.9834 / f_pos 1.0000; window 1.5028 / 1.5019 / ratio 0.8202 / f_pos 1.0000; fits μ/σ/ξ and Vuong unchanged).

## 5. Conclusions (honest scope)

- **Analog — no significant bias at this precision.** `z = -0.767`, well within `|z|≤3`: the Exp189 residual ~1.7% below the exact dense value is consistent with S=5 parent-seed MC noise, not a demonstrated systematic tail bias. **Precision caveat:** the heavy-tail second moment is dominated by rare very large weights, so the per-seed CV is large (4.93%; Exp173 likewise saw parent maxW range 82–153). With only S=5 seeds the CI is wide; this is "no statistically significant bias detected at H=10M/S=5," **not** a high-accuracy unbiasedness proof — more parent seeds and/or more histories are needed to tighten it. Also, Exp190 showed `tailBeyondMax≈0`, so what agrees with dense here is the **empirical** M2 / top-k-preserving hybrid; the parametric unseen-tail extrapolation itself was not shown to add correct far-tail mass and remains an open problem.
- **Window — precise but on a different estimand.** The window per-seed M2 is very stable (CV 0.259%; splitting/RR strongly reduce second-moment variance, the intended variance reduction) and centered at the RR/split-reduced level `~1.50`. Its z vs the *analog* dense `1.8311` is large negative (-189) only because window seed noise is tiny while the estimand difference is real and systematic: this is the Exp190 cross-estimand reference gap measured with high confidence, **not** tail-model bias and not MC noise. The window tail model still matches the window's own empirical M2 within ~1% (eHybrid 1.503 / eImplied 1.517 vs M2 1.502). `f_pos=1`, `zeros=0` for every seed re-confirms the Exp190 zero-mass no-op at `alpha=0.1, beta=4.0`.
- **Regression safety.** Purely additive accumulation; no new RNG draws, no estimator/control-flow change; Exp189/190 outputs reproduced to all printed digits.

## 6. Classification / limits

B/MC parent-seed replicate statistics (correct independent seeds, sample SD/SE, exact dense A-equivalent reference). The `|z|≤3` unbiasedness claim applies to **analog**, where dense is the valid exact M2; the window z is explicitly a cross-estimand effect. Single calibrated field, one baseSeed, S=5, H=10M; the wide analog CV means non-rejection of bias is weak evidence of exactness. Non-negativity holds (`min` weights positive, `zeros=0`, `nonPos=0` in the parent-seed harness lineage); support `q>0` on positive-payoff nodes is unchanged from the certified Exp176–188 field.

## 7. Files / numbering

- `src/main.cpp` — Exp190 tail/Vuong/dense/hybrid/m2ref harness + Exp191 `[Exp191 seedCI]` per-seed accumulation and CI/z print (additive).
- `CMakeLists.txt` — target `exp191-tail-seedci`.
- `results/exp191-analog.txt`, `results/exp191-window.txt` — raw stdout (UTF-8/LF).
- 191 is the next global free number after Exp190. The parallel-session stashed `exp155-anisotropic-exponent-opt` (not in this repo's stash list) restores to 192+.
