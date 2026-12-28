# Exp193 — RR/split particle-activity census (window mechanism: RR dormant, splitting active)

- Date: 2026-12-27
- Category: `win` (Issue #4 window RR/split mechanism; adjacent to Exp155b certification)
- Status: complete (observation-only diagnostic + MC; exact regression; honest negative on RR particle firing)

## 1. Purpose

Exp190/191/192 measured the window estimator at the **source-history** level (`f_pos`, `zeros`, per-seed M2) and found `f_pos=1`, `zeros=0` at `alpha=0.1, beta=4.0`. That cannot see **particle-level** Russian-roulette activity: split siblings and the particle stack can mask individual RR kills, and Exp172's "RR is inactive in this heavy-tail home regime" was indirect (window FOM identical when alpha 0.1→0.2). Exp193 adds non-perturbing counters inside `runHistory` to census RR entry/kill/survive-boost and split prediction/events/extra children, with an analog (`alpha=0`) negative control, and verifies the instrumentation does not change the RNG stream or results.

## 2. Method (additive, observation-only)

File-scope counters `g_rrPred, g_rrKill, g_rrSurvive, g_splitPred, g_splitEvent, g_splitChild` (single-threaded harness). Increments were added only on existing branches in `runHistory` (`193-win-rr-activity/src/main.cpp` L162-176): `++g_splitPred` on `pred>beta`; `++g_splitEvent` and `g_splitChild += nsplit-1` on an actual `nsplit>1` split; `++g_rrPred` on the `pred<alpha` RR branch; `++g_rrKill` before the RR kill `break`; `++g_rrSurvive` before the unbiased boost `w /= ps`. **No new RNG draws** — the `U(rng) >= ps` condition and its single draw are unchanged; the kill `break`, survive `w/=ps`, split child push and `w/=nsplit` control flow are identical. One `[Exp193 activity]` line is printed after the MC collection loop. Exp193 reuses Exp192's base-B seed `20261224` (Exp185 two-baseSeed precedent); H=2,000,000 × S=5 = 10M histories/variant; argv `0`=analog (alpha=beta=0), `1`=window (alpha=0.1, beta=4.0).

## 3. Build / run

`C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free; both variants exit 0 with `C:\msys64\ucrt64\bin` on PATH; cmd `>` redirect to UTF-8/LF `results/exp193-analog.txt`, `results/exp193-window.txt`.

## 4. Results (10M histories each; dense analog `E/T²=1.8311`, rho=0.9465)

| variant | rrEntry | rrKill | rrSurviveBoost | splitPred | splitEvent | splitExtraChild | regression vs Exp192 base B |
|---|---:|---:|---:|---:|---:|---:|---|
| analog (0) | 0 | 0 | 0 | 0 | 0 | 0 | exact (xi=-0.105, μ=-7.785 σ=1.080, Eimp 1.6362/0.8935, hyb=M2 1.8270/0.9977, z=-0.072, f_pos=1) |
| window (1) | **0** | **0** | **0** | 3,077,795 | 3,077,795 | 3,077,795 | exact (xi=-0.399, μ=-8.303 σ=0.971, Eimp 1.5169/0.8284, hyb 1.5038/M2 1.5026/0.8212, CV 0.129%, z=-379.88 cross-estimand, f_pos=1) |

Raw: `results/exp193-analog.txt`, `results/exp193-window.txt`.

## 5. Conclusions (honest negative + scoping)

- **Instrumentation is safe.** The analog control (`alpha=0` skips the whole window block) prints all-zero counters, and both variants reproduce every Exp192 base-B figure to all printed digits. The counters add no RNG draw and no control-flow change.
- **RR is fully dormant at particle level in this certified deep-penetration field at alpha=0.1.** `rrEntry=rrKill=rrSurvive=0`: the RR condition `pred < alpha` is never true. Importance sampling (proposal `q` from the adjoint `F`) keeps the predicted future score `pred` high — particles sit in the split (`pred>beta=4`) or dead band (`alpha≤pred≤beta`), essentially never in the low-prediction light-weight tail that RR targets. This is direct particle-census evidence, stronger than Exp172's indirect FOM/alpha-sweep indication. It also means `f_pos=1, zeros=0` (Exp190/191/192) is because **RR never fires**, not merely because split siblings mask whole-history kills.
- **Splitting is the sole active window variance-reduction mechanism here:** ~3.08M split events over 10M histories, and `splitEvent == splitExtraChild` implies binary splitting (`nsplit=2`, one extra child, `w/=2`; the 64 cap is not hit). This matches the measured max-weight compression 153→22 (Exp176–188) and the RR/split second-moment reduction / window-vs-analog cross-estimand gap (~0.82, Exp190).
- **The Exp190 zero-mass/hurdle and RR-boost correction is not exercised in this field** (`f_pos=1` and `rrKill=rrSurvive=0`); it stays defensive. Particle RR kill/boost correctness is supported by code inspection — `ps=0` (when `pred=0`) takes the `U>=ps` kill branch **before** `w/=ps`, so there is no divide-by-zero, and `w/=ps` is the standard unbiased survival boost — plus numerical safety (exit 0, finite weights, exact regression), but **not** by a firing kill/boost census. Actually firing and verifying kill+boost and the `f_pos<1` hurdle path requires a lighter-weight field, a much wider/higher alpha with splitting weakened or off, or the dedicated 2D/1D/barrier structural bounded harness (Exp155b step b / Exp172 future work). Forcing RR on this already-importance-sampled field would be an artificial, likely uninformative negative rerun; that boundary is recorded rather than swept.

## 6. Classification / limits

B/MC observation census over the existing correct RNG/weights (no estimator change) + A-equivalent dense solve; single calibrated 3D field, base-B seed, H=10M/variant. The RR-dormant negative is specific to this deep-penetration importance-sampled regime and settings; per Exp172 it is **not** a general "RR is unnecessary" claim — lighter fields, other seeds, or wider alpha/W ranges may fire it. Non-negativity/support unchanged (`zeros=0`, `f_pos=1`, certified Exp176–188 field).

## 7. Files / numbering

- `src/main.cpp` — Exp192 tail/Vuong/dense/hybrid/m2ref/seedCI harness + Exp193 file-scope RR/split counters and `[Exp193 activity]` print (additive, non-perturbing).
- `CMakeLists.txt` — target `exp193-win-rr-activity`.
- `results/exp193-analog.txt`, `results/exp193-window.txt` — raw stdout (UTF-8/LF).
- 193 is the next global free number after Exp192. The parallel-session stashed `exp155-anisotropic-exponent-opt` (not in this repo's stash list) restores to 194+.
