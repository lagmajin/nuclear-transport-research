# Exp199 — W=Tref vs baseline window: paired parent-seed CI (Exp154c F/W decoupling)

- Date: 2026-12-27
- Category: `win` (Exp154c window reference / F-W decoupling parent-seed CI; Issue #4)
- Status: complete (additive paired MC; exact Exp194-198 regression; directionally consistent small W=Tref improvement with honest small-n/single-base caveats)

## 1. Purpose

Exp198 probed the Exp154c W=Tref hypothesis once (single seed/base, H=200k×S=5): holding importance `F=f` fixed and replacing only the window RR/split prediction reference `W=f` by a converged first-moment adjoint `W=fConv` gave a small cost/vc/gain improvement (cost -14%, vc ~-2.7%, gain 1.332→1.368) that sat near window parent-seed MC noise (Exp184/185/191/192: window vc CV a few %, seed-dependent gain). Exp199 closes that with the Exp173/184/185 deterministic parent-seed rerun pattern and **paired common random numbers**: for each of 5 parent seeds, run BOTH window policies S=1, H=200k with the SAME seed, and compare within-parent. This is the rigorous, non-rerun-padded measurement Exp198's own caveat asked for; `runMc`/`jacobiStep`/`certScan`/activation are unchanged (additive observation on the safe accepted/activated window path).

## 2. Method (paired parent rerun; seed convention verified against runMc)

Copy Exp198 (`198-wintref-strict`) → `199-wintref-parentci`. Accepted baseline `Model m` (aScale=1.0, rho [0.9417,0.9499], activate yes, f>0) and all inherited Exp188/194/195/196/197/198 blocks are unchanged and reproduce exactly. Exp199 adds one sibling block before notes:

- Build the converged first-moment adjoint once: `fC99` = 400 deterministic `jacobiStep(m, ...)` from zero (same as Exp197/198; reused across all parents/policies; accepted field, positive, no wRef=0).
- Pooled `runMc(m,F,W,S=5,H,baseSeed,...)` uses per parent `si` seed `baseSeed + 101*(si+1)` (runMc body L332-333). An S=1 call with argument `seedBase' = baseSeed + 101*p` internally adds `101*(0+1)=101`, reproducing parent p's pooled seed `baseSeed+101*(p+1)`.
- For p=0..4, same `sb99 = baseSeed + 101*p`:
  - `B99 = runMc(m, f,    f,    1, H, sb99, alpha=0.1, beta=4.0, ...)` baseline window (F=W=f).
  - `T99 = runMc(m, f,    fC99, 1, H, sb99, alpha=0.1, beta=4.0, ...)` W=Tref (importance F=f unchanged, reference W=fC99).
  - record per-parent vc/cost/maxW and paired `dVc = T99.vc - B99.vc`; flush each parent.
- Across 5 parents: mean and sample SD (`/(NP-1)`) of each policy's vc/cost/maxW and of paired dVc; paired SE `sdD/sqrt(5)` and descriptive `z = mean(dVc)/SE` (n=5, single base — NOT a formal multi-base test); gain vs the pooled analog `never.vc` for each policy; finite checks.

Window `always` is the production-intended activated path on this accepted field (f>0, fC99>0, wRef>0, alpha=0.1/beta=4.0; RR dormant / splitting active per Exp193), so unlike the rejected aScale≤0.1 fields (Exp194-197) there is no fail-closed/NaN reason to skip it. No certify/activation/runMc/stepResolve/threshold change; rhoTol/decideAt 0.95 and `crit=activate?always:never` untouched. Build g++16.2.0 UCRT64 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free; exe exit 0; cmd `>` UTF-8/LF `results/exp199-parentci.txt`.

## 3. Results (accepted aScale=1.0; 5 parents × S=1 H=200k = 1M histories/policy; baseSeed 20261223)

Per-parent paired window runs (vc in the runMc var*cost units; scientific in raw file):

| p | seed | vc baseline B | vc W=Tref T | dVc=T-B | cost B→T | maxW B→T |
|---|---|---|---|---|---|---|
| 0 | 20261324 | 1.6307e-5 | 1.6032e-5 | -2.74e-7 | 33.19→28.42 | 0.0147→0.0192 |
| 1 | 20261425 | 1.6391e-5 | 1.5577e-5 | -8.14e-7 | 33.19→28.43 | 0.0221→0.0193 |
| 2 | 20261526 | 1.6617e-5 | 1.6201e-5 | -4.16e-7 | 33.20→28.41 | 0.0165→0.0204 |
| 3 | 20261627 | 1.6351e-5 | 1.6144e-5 | -2.07e-7 | 33.23→28.41 | 0.0142→0.0256 |
| 4 | 20261728 | 1.6091e-5 | 1.5629e-5 | -4.62e-7 | 33.14→28.39 | 0.0203→0.0204 |

Summary (raw stdout L67-68):

```
parent mean (n=5): vcB=1.6351e-05 +-1.8839e-07 ; vcT=1.5917e-05 +-2.9325e-07 ; costB=33.1902 costT=28.4111 ; maxB=0.0176 maxT=0.0210
paired T-B: mean dVc=-4.3474e-07 sdD=2.3569e-07 SE=1.0540e-07 z=-4.1246 ; gainB=1.3318 gainT=1.3682 ; finite=yes
```

Regression: Exp194/195/196/197/198 inherited blocks reproduce (baseline gain 1.3318/vc 1.6351e-5/maxW 0.0221; Exp195 f=0 analog mean 0.1667; Exp196 mPos adjoint mean 0.0234/sd 3.82/maxW 2622; Exp197 converged adjoint mean 0.1518/sd 0.0001/maxW 0.1527; Exp198 single W=Tref vc 1.5917e-5/cost 28.4111). Exp199 appends.

**Internal seed-convention check:** the Exp199 parent-replicate means `vcT=1.5917e-5`, `costT=28.4111` (and `vcB=1.6351e-5`, `costB=33.1902`) match the Exp198 pooled S=5 window values to printed precision. The S=1 `seedBase+101*p` rerun reconstructs the pooled `seedBase+101(p+1)` parent set, validating the Exp173/184/185 deterministic parent-seed rerun convention and runMc usage.

## 4. Interpretation and honest limits

- **Directionally robust within this base/CRN design.** All 5 paired differences `dVc = W=Tref - baseline` are negative; cost drops ~14% (33.19→28.41) in every parent; paired mean vc reduction -4.35e-7 with descriptive `z≈-4.1` (paired SE, n=5). Exp198's single-seed "~2.7% near noise" suggestion is strengthened by the within-parent pairing, which cancels common seed/tail-level variance: the converged first-moment W=Tref reference modestly but consistently improves window RR/split efficiency (mainly lower cost from better-shaped `pred`, slightly lower vc, gain vs never 1.332→1.368), with score mean/sd unchanged (W steers only variance reduction; importance q `F=f` is identical).
- **Do not overclaim.** `z≈-4.1` is a small-n=5, single-base (20261223) descriptive paired statistic, NOT a formal multi-base population test; the repo's `|z|≤3` band was framed for unbiasedness MC checks, and CRN common-stream coupling is partial after the first RR/split path divergence (W=f vs fConv changes split decisions and thus later RNG draws). Exp185/192 showed window/source effects can flip across independent seed bases (x=4 gain 0.926→1.049), so a second independent base and formal multi-base CI remain required for a general W=Tref significance claim. The vc/FOM effect size is small (~2.7%); maxW is mixed/slightly higher on average (0.0176→0.0210) though same controlled order — W=Tref does not materially worsen tail weight, but the cost reduction is the more robust/larger effect.
- **Exp154c core remains:** runMc `F` (importance) vs `W` (window reference) parameter separation/cleanup, a strict residual-tolerance Tref convergence criterion (Exp197 used a fixed 400-step cap), second-base replication, and formal paired/multi-base CI. **Exp155b core remains Exp200+:** production reject-recertification analog F policy (converged adjoint / last-good retention / physical fallback), wall-clock deadline + one-config-per-process driver, competing `+x` kill / real exit topology with separate detector rhs, true `rho>1`. The parallel-session stashed `exp155-anisotropic-exponent-opt` (not this repo's stash list) restores externally.

## 5. Classification

B/MC paired parent-seed runtime comparison (two window `runMc` policies × 5 deterministic S=1 parent reruns, H=200k each, CRN same-seed) over A-equivalent deterministic first-moment adjoint Jacobi (no MC RNG in the operator solve; parent rng is the existing runMc mt19937_64 stream). Single field/base; the consistent sign is verified within base 20261223, cross-base generality and formal significance are explicitly NOT claimed. Verified claims: additive safety, exact Exp194-198 regression, correct parent-seed reconstruction of pooled S=5, finite window operation, and a directionally consistent small W=Tref cost/vc improvement. No activation/runMc/certify/threshold/stepResolve change; rhoTol/decideAt 0.95 and `crit=activate?always:never` untouched.

## 6. Files / numbering

- `src/main.cpp` — Exp198 win W=Tref harness + Exp199 additive `[Exp199 ...]` paired parent-seed CI block before notes; baseline/runMc/activation/certify/stepResolve unchanged.
- `CMakeLists.txt` — target `exp199-wintref-parentci`.
- `results/exp199-parentci.txt` — raw stdout (UTF-8/LF).
- 199 is the next global free number after Exp198. The parallel-session stashed `exp155-anisotropic-exponent-opt` (not in this repo's stash list) restores to 201+; Exp200 is the natural number for the dedicated Exp155b deadline/exit-topology/guarded-driver or production last-good-F core harness if pursued.
