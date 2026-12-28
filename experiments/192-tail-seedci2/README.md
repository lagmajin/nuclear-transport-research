# Exp192 — Independent second-baseSeed replication of the tail seed CI

- Date: 2026-12-27
- Category: `tail` / `vr` (replication / parent-seed CI; Issue #2, Exp154c multi-base CI)
- Status: complete (independent base-B replication of Exp191; conclusions stable, with an honest bias–variance nuance)

## 1. Purpose and provenance

Exp191 ran the per-parent-seed empirical-M2 replicate CI / unbiasedness z on baseSeed **A = 20261223** (parent seeds `baseSeed + 101*(si+1)`). Exp184→185 showed a second independent base (**B = 20261224**) can flip a source/window conclusion (x=4 gain 0.926→1.049), so a single base can be seed-lucky. Exp192 copies Exp191 unchanged except `baseSeed = 20261224ULL` (and target/labels), replicating the tail/M2 CI on base B. H=2,000,000 × S=5 = 10M histories/variant, same field, alpha=0.1 / beta=4.0, argv 0=analog / 1=window.

**Seed-change verification (Exp177 lesson):** the edited source line was mechanically confirmed (`baseSeed = 20261224ULL`) and the Exp192 raw outputs differ from Exp191 base A in fits, Wmax, M2 and z — i.e. the RNG stream actually changed; this is not a label-only no-op.

Method, diagnostics (`[Exp192 hybrid]`, `[Exp192 m2ref]`, `[Exp192 seedCI]`), build flags and exact dense reference (`E/T²=1.8311`, rho=0.9465) are identical to Exp191; see `../191-tail-seedci/README.md` for the full derivation. g++16.2.0 UCRT64 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free; both variants exit 0; cmd `>` UTF-8/LF results.

## 2. Two-base results (base A=20261223 Exp191 vs base B=20261224 Exp192)

| quantity | analog A | analog B | window A | window B |
|---|---:|---:|---:|---:|
| lognormal μ / σ | -7.771 / 1.080 | -7.785 / 1.080 | -8.272 / 0.968 | -8.303 / 0.971 |
| GPD ξ | -0.198 | -0.105 | -0.399 | -0.399 |
| survL / k/n | 0.0195 / 0.0100 | 0.0189 / 0.0100 | 0.0022 / 0.0100 | 0.0021 / 0.0100 |
| Wmax | 0.4725 | 0.7641 | 0.0270 | 0.0241 |
| old eImplied/T² (ratio vs dense) | 1.6360 (0.8934) | 1.6362 (0.8935) | 1.5173 (0.8286) | 1.5169 (0.8284) |
| hybrid = M2_cond /T² (ratio) | 1.8007 (0.9834) | 1.8270 (0.9977) | 1.5028 / 1.5019 (0.8207) | 1.5038 / 1.5026 (0.8212) |
| tailBeyondMax/T² | 0.0000 | 0.0000 | 0.0008 | 0.0011 |
| per-seed M2 mean / sd / CV | 1.8007 / 0.0888 / 4.93% | 1.8270 / 0.1278 / 6.99% | 1.5019 / 0.0039 / 0.259% | 1.5026 / 0.0019 / 0.129% |
| z vs dense 1.8311 | -0.767 | **-0.072** | -189.24 (cross-estimand) | -379.88 (cross-estimand) |
| f_pos / zeros | 1.0000 / 0 | 1.0000 / 0 | 1.0000 / 0 | 1.0000 / 0 |

Raw: `results/exp192-analog.txt`, `results/exp192-window.txt`.

## 3. Conclusions

- **Analog unbiasedness replicates; point ratio is heavy-tail seed variance.** Both bases give `|z|≤3` (-0.77 A, -0.07 B): the empirical/hybrid second moment is statistically consistent with the exact dense value. The pooled point ratio wobbles 0.983 (A) → 0.998 (B), and seed CV is large (4.9% / 7.0%), because the second moment is dominated by rare very large weights (Wmax 0.47 / 0.76; Exp173 parent maxW 82–153). This is replicate noise in a heavy-tail estimator, not a base-dependent bias flip; the `|z|≤3` non-rejection is "no significant bias at S=5/H=10M," still not a high-accuracy proof.
- **Bias–variance tradeoff (honest refinement).** The old MLE-conditional-mean `eImplied` is stably low across bases (ratio 0.8934 / 0.8935): smoothing the top-k observed weights into the fitted conditional mean gives lower seed variance but a persistent ~11% low bias. The Exp189 hybrid / empirical top-k sum removes that self-inflicted bias (ratio ~0.98–1.00) but carries the real rare-weight seed variance (CV up to ~7%). Neither is uniformly "better"; the hybrid is the less biased point estimator, the model-mean tail is the lower-variance but biased smoother. `tailBeyondMax≈0` on both bases means the parametric unseen-tail extrapolation still adds no far-tail mass; true unseen-tail modeling remains open.
- **Window cross-estimand gap is base-stable and precise.** Base B reproduces Exp190/191: window own empirical M2 ~1.50 (1.5026 B vs 1.5019 A), very low seed CV (0.13% / 0.26%), `f_pos=1`, `zeros=0`, tail model within ~1% of its own M2 (eHybrid 1.504 / eImplied 1.517 vs 1.503), and a large negative z vs the *analog* dense 1.8311 (-380 / -189). Per Exp190 this z is the RR/split second-moment (variance-reduction) estimand difference, **not** tail bias and not MC noise; the ~0.82 window/analog ratio is robust across both bases.

## 4. Classification / limits

B/MC two-base parent-seed replicate statistics (10 independent parent seeds total across A/B, each H=2M) + A-equivalent dense solve; the analog `|z|≤3` unbiasedness label applies to analog only, window z is cross-estimand. Single calibrated 3D field, H=10M/variant; non-negativity/support unchanged (`zeros=0`, `f_pos=1`, certified Exp176–188 field). Exp185 showed a source gain can flip across bases; here the tail/window qualitative conclusions did not, while the analog point ratio and CI width remain seed-sensitive — recorded rather than averaged away.

## 5. Files / numbering

- `src/main.cpp` — Exp191 harness with `baseSeed=20261224` (base B); target/labels Exp192.
- `CMakeLists.txt` — target `exp192-tail-seedci2`.
- `results/exp192-analog.txt`, `results/exp192-window.txt` — raw stdout (UTF-8/LF).
- 192 is the next global free number after Exp191. The parallel-session stashed `exp155-anisotropic-exponent-opt` (not in this repo's stash list) restores to 193+.
