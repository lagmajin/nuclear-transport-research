# Exp198 — W=Tref strict first-moment adjoint window probe (Exp154c empirical)

- Date: 2026-12-27
- Category: `win` (Exp154c W=Tref / window reference importance; Issue #4)
- Status: complete (additive observation-only window MC on the safe accepted/activated path; exact Exp176/188/194-197 regression; modest constructive result with an honest MC-noise caveat)

## 1. Purpose

Exp197 built a well-converged independent first-moment adjoint (400 power/Jacobi steps) and showed it is a valid analog importance even on a rejected second-moment field. Exp198 applies that tool to the named **Exp154c W=Tref** question on the normal accepted window path, safely and additively (no `runMc`/activation/`certify`/`stepResolve` control-flow change).

The WIN `runHistory` signature is `(rng, m, I, W, wRef, alpha, beta, sx,sy,sz)` and the two fields have distinct roles, confirmed by reading `src/main.cpp` L247-314:
- **`I` (= `runMc` `F`)** is the transport importance: interior `imp[d]=I[dst[d]]`, exit `imp=1.0`, sampling `q=imp/sumI`, weight correction `w *= (1/6)/q` (L267-293).
- **`W` (= `runMc` `W`)** is the window RR/split prediction/reference: `pred = w * W[next] / wRef`, `wRef=W[src]` (L300, runMc L331/335).

The baseline window call is `runMc(m, f, f, S,H,seed, alpha=0.1,beta=4.0, ...)` — the certification adjoint `f` is passed as BOTH importance and reference. Exp198 holds the importance `F=f` unchanged and replaces ONLY the prediction/reference with the converged strict first-moment adjoint `W=fConv`: `runMc(m, f, fConv, ...)`. This isolates the W=Tref hypothesis (better-converged mean reference for RR/split prediction) without changing the analog importance q/transport.

This is deliberately run on the **accepted aScale=1.0 field** (`rho [0.9417,0.9499]`, `activate=true`, window is the production-intended activated path, `f>0`, `fConv>0`, `wRef>0`, no NaN/f=0 guard needed). It is NOT the rejected-field window path (Exp194-197 keep that fail-closed / skipped).

## 2. Method (additive; baseline untouched)

Copy Exp197 (`197-reject-adjoint-converged`) → `198-wintref-strict`. The accepted baseline `Model m`/certified `f`/`cs`/`activate`/`never`/`always`/`crit` and all inherited Exp188/194/195/196/197 sweep blocks are unchanged and reproduce exactly. After them, Exp198 adds one sibling block before notes:

```
N_TREF=400; vector fConv(m.size(),0), rConv(...);
for(k=0;k<N_TREF;++k) jacobiStep(m, fConv, rConv);   // independent first-moment adjoint on accepted aScale=1.0
srcT=nodeIndex(m,sx,sy,sz); fSrc=f[srcT]; fConvSrc=fConv[srcT]; fConvMin=min(fConv);
McOut tref = runMc(m, f, fConv, S=5,H=200000,baseSeed, alpha=0.1,beta=4.0, sx,sy,sz);  // F=f importance, W=fConv
print adjoint magnitudes, baseline always (F=W=f), and W=Tref (F=f,W=fConv): mean/sd/cost/vc/maxW/gainVsNever/finite; flush.
```

Build: g++16.2.0 UCRT64 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free; exe exit 0; cmd `>` UTF-8/LF `results/exp198-wintref.txt`.

## 3. Results (accepted aScale=1.0 field, H=200k x S=5=1M histories; dense analog reference)

Baseline regression exact (Exp176/188): mPos=9 mCert=24 rho [0.94168,0.94987] accepted activate yes; never mean/T=1.0000 maxW/T 153.2 cost27.4 vc2.2e-5; **always window mean0.0010 sd0.0007 cost33.19 vc1.6351e-5 maxW0.0221 gainVsNever 1.3318**; MC analog 1353 ms / window 1707 ms. Inherited Exp188 aScale 0.95/0.90, Exp194 structural, Exp195/196/197 fail-closed blocks all reproduce; Exp198 block appends.

| window policy (accepted field) | F importance | W reference | mean | sd | cost | vc | maxW | gain vs never |
|---|---|---|---:|---:|---:|---:|---:|---:|
| baseline always | f | f (mCert=24 adjoint) | 0.0010 | 0.0007 | 33.19 | 1.6351e-5 | 0.0221 | 1.3318 |
| **W=Tref strict** | f (unchanged) | fConv (400-step adjoint) | 0.0010 | 0.0007 | **28.41** | **1.5917e-5** | 0.0256 | **1.3682** |

Adjoint magnitudes: 400 jacobi steps, `fCertSrc=0.0003` (certification checkpoint f at mCert=24), `fConvSrc=0.0010` (converged first-moment adjoint, ~3.3x larger), `fConvMin=0.0001`, positive=yes. Both window runs finite, exit 0.

## 4. Interpretation and honest limits

- **Modest constructive W=Tref effect.** Holding importance q/transport fixed (`F=f`), replacing only the RR/split prediction reference with the better-converged first-moment adjoint leaves the score mean/sd unchanged (0.0010/0.0007) — expected, because `W` only steers RR/splitting variance reduction, not the analog transport or its mean. It lowers mean particle cost 33.19→28.41 (~-14%, better-shaped `pred` → more efficient split/RR decisions), slightly lowers `vc` 1.635e-5→1.592e-5 (~-2.7%), keeps maxW same order (0.0221→0.0256, still well controlled), and raises measured gain vs never 1.332→1.368 (~+2.7%). Direction supports the Exp154c W=Tref hypothesis: a converged mean reference is at least as good and modestly improves window efficiency.
- **Scale invariance / shape, not absolute magnitude.** `pred = w*W[next]/wRef` is a ratio, so a common scale factor in `W` cancels; the ~3.3x absolute difference between the mCert checkpoint and 400-step adjoint is NOT the mechanism. The improvement comes from the converged relative SHAPE `W[next]/W[src]` across nodes (the certification checkpoint at 24 jacobi is mildly early, same direction as the rejected-field wavefront issue but far less severe: 0.0003 vs 0.0010, not near-zero). The window is robust to reference scale.
- **Weak significance / Exp154c core remains.** Single calibrated 3D field, seed 20261223, H=200k×S=5. The ~2.7% vc/gain difference is at/below the window parent-seed MC noise (Exp184/185/191/192 measured window vc CV a few % and seed-dependent gain, e.g. x=4 gain flipping across seed bases). This is a suggestive safe additive data point, NOT a high-significance W=Tref proof. Formal multiple-base/parent-seed CI for the F/W decoupling, the runMc `F` vs `W` parameter separation/cleanup, and a strict residual-tolerance Tref convergence criterion remain Exp154c core work. No activation/runMc/certify/threshold was changed; rhoTol/decideAt 0.95 and `crit=activate?always:never` are untouched.
- **Not Exp155b rejected-field window.** Exp194-197 established that on the near/over-contractive rejected field (`aScale≤0.1`, rho≥1, mCert=-1) the window/RR-split estimator stays fail-closed deactivated and its production analog importance is a separate issue (Exp195 zero-field liveness, Exp196/197 first-moment adjoint quality). Exp198 does not run window always there; it probes the activated accepted path where window is intended. The Exp155b wall-clock deadline / one-config-per-process driver, competing `+x` kill / real exit topology with separate detector rhs, and true `rho>1` remain Exp199+ dedicated core/topology work.

## 5. Classification

B/MC runtime comparison (two window `runMc` policies on the accepted field, H=200k×S=5, finite/vc/gain/weight checks) over A-equivalent deterministic first-moment adjoint Jacobi (no MC RNG in the operator solve). Single field/seed; the modest W=Tref effect and its seed-noise caveat are specific to this calibrated 3D accepted regime. Verified claims: additive safety, exact baseline regression, mean-preservation, finite window operation with the converged reference, and a suggestive small cost/FOM improvement. High-significance W=Tref causality and rejected-field window accuracy are explicitly NOT claimed.

## 6. Files / numbering

- `src/main.cpp` — Exp197 win fail-closed/adjoint harness + Exp198 additive `[Exp198 ...]` W=Tref accepted-field window comparison before notes; baseline runMc/activation/certify/stepResolve unchanged.
- `CMakeLists.txt` — target `exp198-wintref-strict`.
- `results/exp198-wintref.txt` — raw stdout (UTF-8/LF).
- 198 is the next global free number after Exp197. The parallel-session stashed `exp155-anisotropic-exponent-opt` (not in this repo's stash list) restores to 200+; Exp199 is the natural number for the dedicated Exp155b deadline/exit-topology/guarded-driver core harness if pursued.
