# Exp196 — Fail-closed analog on a rejected field with valid first-moment importance (and a measured importance-quality negative)

- Date: 2026-12-27
- Category: `win` (Exp155b fail-closed runtime / production reject-analog importance; Issue #4, Exp154c adjacent)
- Status: complete (additive observation-only MC; exact Exp194/195 regression; safety confirmed, plus an honest negative that the minimal positivity-wave adjoint is an inadequate production importance)

## 1. Purpose

Exp195 verified end-to-end fail-closed analog runtime on a rejected field, but used the worst-case zero importance `F=W=0` (`wRef=0`). Its analog run was finite and NaN/hang-free, yet the scores were the degenerate deterministic uniform-exit artifact (`mean=0.1667, sd=0, vc=0`), explicitly NOT a transport estimate. Exp196 closes that caveat by **decoupling the reject trigger from zero importance**: use the milder, nonzero-absorption reject field `aScale=0.1` (Exp194: `rejected_rho_ge`, `mCert=-1`, rhoLow≈0.9506, rhoHigh≈0.988, `mPos=9`), and supply a VALID positive analog importance — the first-moment adjoint — which is independent of the second-moment M2 window certification that rejected.

The first-moment adjoint is the expected future transport score; its Jacobi positivity wave is exactly what `certScan` already iterates internally (`jacobiStep` from `f=0`, `mPos` = first outer k where all internal `f>0`). Exp196 re-derives that same positive adjoint deterministically on a local field (`mPos` jacobi steps, no RNG, no certify/activation/runMc/stepResolve change) and runs the existing analog `never` policy (`alpha=beta=0`) with `F=W=vf`, `wRef=vf[src]>0`.

## 2. Method (additive; window policy-skipped for the real fail-closed reason)

Copy Exp195 (`195-reject-failclosed-mc`) → `196-reject-analog-validf`. The accepted baseline, Exp188 aScale sweep, Exp194 structural cert sweep, and Exp195 zero-field fail-closed block are unchanged and reproduce exactly. Exp196 adds one sibling block before notes:

```
Model rm6; rm6.aScale = 0.1;
CertScan rc6 = certScan(rm6, rhoTol=0.95);          // rejected_rho_ge, mCert=-1, mPos=9
vector<double> vf(N,0), vR(N,0);
for (k=0; k<rc6.mPos; ++k) jacobiStep(rm6, vf, vR);  // positivity-wave adjoint (= certScan internal f at mPos)
src6 = nodeIndex(rm6, sx,sy,sz); vfSrc=vf[src6]; vfMin=min(vf); vfPositive = mPos>0 && vfSrc>0 && vfMin>0;
rAct6 = (rhoLow>0.90) && (mCert>=1.25*mPos);        // false (mCert=-1)
rNev6 = runMc(rm6, vf, vf, S=5, H=200000, seed, 0.0,0.0, sx,sy,sz);   // analog never, valid importance
finite/non-degenerate checks; print status, adjoint positivity, analog mean/sd/cost/vc/maxW.
```

Window `always` (`alpha=0.1`) is deliberately **not** run. With valid positive `F/W` it would be numerically finite (no `wRef=0` NaN as in Exp195); it is skipped for the actual fail-closed policy reason: `activate=false` because `mCert=-1` / rho≥1 means the window variance is uncertified, so production `crit=activate?always:never` selects analog. No threshold or activation logic changed. Build: g++16.2.0 UCRT64 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free; exe exit 0; cmd `>` UTF-8/LF `results/exp196-validf.txt`.

## 3. Results

Regression exact (Exp195/Exp194/Exp188/Exp176): baseline accepted gain 1.332, Exp188 aScale 0.95/0.90 accepted, Exp194 structural rows (aScale 0.0/0.1 `rejected_rho_ge` mCert=-1 rhoLow 0.95089/0.95063 rhoHigh 1.000/0.988; dirs=2 iters 40044 accepted; etc.), Exp195 zero-field fail-closed (`activate=false`, analog f=0 mean 0.1667 finite) all reproduce; the Exp196 block appends after them.

New Exp196 lines (aScale=0.1 rejected field, H=200k×S=5=1M analog histories):

```
rejected field: status=rejected_rho_ge mPos=9 mCert=-1 rhoLow=9.5063e-01 rhoHigh=9.8798e-01 activate=false
valid adjoint importance: jacobiSteps=mPos=9 vfSrc=0.0000 vfMin=0.0000 positive=yes
analog never MC valid-F: mean=0.0234 sd=3.8155 cost=19.7131 vc=2.8698e+02 maxW=2622.3380 finite=yes nonDegenerate=yes window always=SKIPPED (fail-closed: activate=false, rho>=1 uncertified)
```

**Display-precision reconciliation (not a contradiction/bug):** `positive=yes` is the strict `vfSrc>0 && vfMin>0` result, so both are nonzero doubles; the printed `0.0000` is fixed `setprecision(4)` rounding of very small magnitudes. At `mPos=9` the positivity wave has only just propagated nonzero adjoint to every node (the last/farthest interior and source-region values are still tiny); the source `(8,8,8)` is far from the `x=gx` exit-plane adjoint source, so its magnitude is small at this minimal wave count.

## 4. Conclusions — safety confirmed, importance quality negative measured

- **Fail-closed analog runtime is safe with valid nonzero importance too.** On a reachable reject (`rejected_rho_ge`, `mCert=-1`, rhoLow≥0.95), `activate=false` via the `mCert >= 1.25*mPos` clause; the selected analog `never` policy runs `runMc` to completion with positive `F=W=vf`, finite output, no NaN/Inf, no crash/hang, exit 0, ~20 steps/history. Window `always` is not activated for the real certification reason (rho≥1 / uncertified), distinct from Exp195's zero-`wRef` NaN guard. Together Exp195 (worst-case zero field) and Exp196 (valid positive field) bracket the fail-closed analog liveness envelope.
- **Honest negative: the minimal positivity-wave adjoint is NOT an adequate production reject importance.** `mPos=9` is the first all-positive wavefront, not a converged adjoint. Its tiny interior/source magnitude makes the importance ratio `q=imp/sumI` extreme, so the analog likelihood correction `(1/6)/q` produces rare huge weights: `maxW≈2622`, `sd≈3.82` vs `mean≈0.023` (very large relative spread), `vc≈287`. This is finite and safe but high-variance/unstable — it does not yield a clean physical analog estimate or a usable FOM on the near-critical rejected field. Exp195 `F=0` uniform gave a stable but zero-information degenerate score (1/6, sd 0); Exp196 `mPos` adjoint gives a shaped but unconverged, high-variance importance. These are two inadequate extremes.
- **Production reject-recertification analog F is an open design item (Exp154c / Exp197+ core), now MC-characterized rather than speculative:** options are (a) iterate the first-moment adjoint to a converged tolerance independent of the second-moment M2 window certification (more than the positivity minimum), (b) retain/last-good a previously certified analog/adjoint field across a transient reject, or (c) fall back to robust physical/uniform analog transport. Exp196 does not choose or implement that policy (it would be a control-flow/design change); it measures that the naive `mPos` minimum is insufficient.
- **Still open (Exp197+ core, not an Exp188/194/195/196 additive sweep):** the production reject F policy above; a one-config-per-process driver with a hard wall-clock deadline into `certify`/`certScan` (only iteration caps exist); a competing non-scoring `+x` absorber / real exit-topology change with a separate detector rhs (`stepResolve:46`, `buildM2`, `residual` — removing the `+x` exit also removes the adjoint rhs source and yields trivial `no_positivity`, not meaningful rho≥1); true `rhoHigh>1` non-contraction beyond the leakage critical point (aScale=0 reached exactly 1.0000 high). No threshold or activation logic was changed (rhoTol/decideAt 0.95; `crit=activate?always:never` untouched).

## 5. Classification

B/MC runtime + importance-quality measurement (analog `alpha=0` `runMc`, H=200k×S=5, finite/non-degenerate checks) over an A-equivalent deterministic operator certification (`certScan` reject status/rho/mCert/mPos) and deterministic first-moment adjoint Jacobi (no RNG). Single calibrated 3D field, seed 20261223; reject trigger, tiny-wavefront adjoint and extreme weights are specific to extreme absorption removal / this topology. The fail-closed safety property (never NaN/crash, window not selected, analog terminates) is the verified claim; estimator accuracy/variance for the rejected field is explicitly NOT claimed (negative result).

## 6. Files / numbering

- `src/main.cpp` — Exp195 win fail-closed harness + Exp196 additive `[Exp196 ...]` valid-first-moment-adjoint rejected analog block before notes; certify/activation/runMc/stepResolve/accepted baseline unchanged.
- `CMakeLists.txt` — target `exp196-reject-analog-validf`.
- `results/exp196-validf.txt` — raw stdout (UTF-8/LF).
- 196 is the next global free number after Exp195. The parallel-session stashed `exp155-anisotropic-exponent-opt` (not in this repo's stash list) restores to 198+; Exp197 is the natural number for the dedicated Exp155b deadline/exit-topology/guarded-driver or production-reject-F core harness if pursued.
