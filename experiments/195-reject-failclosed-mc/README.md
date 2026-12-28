# Exp195 — End-to-end fail-closed MC on a rejected field (Exp155b step b runtime close-out)

- Date: 2026-12-27
- Category: `win` (Exp155b certification fail-closed runtime verification; Issue #4)
- Status: complete (additive observation-only MC; exact Exp194 regression; first runtime proof that the explicit-reject state selects safe analog `never` with no window NaN)

## 1. Purpose

Exp194 fired the first measured explicit reject (`rejected_rho_ge`, `mCert=-1`, rhoLow≥0.95, rhoHigh→1) at extreme absorption removal (`aScale=0.0/0.1`), but its structural sweep was **cert-only**: variants were deliberately not passed to `runMc` because a non-accept leaves `f=0` → `wRef=W[src]=0` → window `always` (`alpha=0.1`) evaluates `pred = w*W[next]/wRef = 0/0 = NaN`, and `gz/gy=1` invalidate the fixed source. Exp194 scoped the end-to-end "reject → fail-closed analog runtime" check as the minimal dedicated-harness item. Exp195 implements exactly that safe analog part (no certify/activation/runMc control-flow change, no threshold/fudge, no exit-topology core edit).

## 2. Method (additive; worst-case zero-field fail-closed liveness)

Copy Exp194 (`194-win-structural-fire`) → `195-reject-failclosed-mc`. The accepted baseline (`aScale=1.0`, H=200000, S=5, seed 20261223, never/always/criterion), the inherited Exp188 aScale 0.95/0.90 sweep, and the Exp194 nine-variant structural cert sweep are unchanged and reproduce Exp194 exactly. After them, Exp195 adds one block that:

1. Builds a rejected field `Model rm; rm.aScale=0.0` (Exp194 measured `rejected_rho_ge`, `mCert=-1`, rhoLow≈0.9509, rhoHigh=1.000).
2. `CertScan rc = certScan(rm, rhoTol=0.95)`; `rf`/`rR` zero vectors; `for(k=0;k<rc.mCert;++k) jacobiStep(...)` runs **0** iterations because `mCert=-1`, so `rf` stays zero (mirrors the production `f`/`mCert` fail-closed state).
3. Recomputes the activation boolean `rActivate = (rc.rhoLow>0.90) && (rc.mCert >= 1.25*rc.mPos)` → expected **false** (`-1 >= 11.25` is false even though rhoLow>0.90).
4. Runs **analog only**: `McOut rNever = runMc(rm, rf, rf, S, H, baseSeed, /*alpha=*/0.0, /*beta=*/0.0, sx,sy,sz)` with `F=W=rf=0`, `wRef=W[src]=0`. The window `always` (`alpha=0.1`) is deliberately **not** called on `rf=0` (it would hit the `wRef=0` pred division); production `crit = activate ? always : never` selects `never` precisely because activation is false.
5. Prints status/mPos/mCert/rho/activate and the analog MC `mean/sd/cost/vc/maxW` plus `std::isfinite` checks, then flushes.

Why analog `alpha=0` is f=0/wRef-safe (code inspection of the WIN `runHistory`, `src/main.cpp` L247-319, matching the Exp189/193 family): `wRef` and the `pred = w*W[next]/wRef` division plus the `w /= ps` boost live entirely inside `if (alpha > 0.0)` (L299-314), skipped for analog. With `F=0`, interior directions have `imp=0`, `sumI=0`, so the walk takes the uniform branch (`q=1/6`, weight correction `(1/6)/q = 1`); at the `+x` exit `stepResolve` returns `st==0` with `imp=1.0`, `q=1`, and the history scores `w*(1/6)` and `break`s. There is no divide-by-zero and no unbounded RR/split stack for `alpha=beta=0`; geometry step count to the `+x` exit is the same as the baseline analog (absorption `s=1-a` only attenuates weight, it does not change geometry/termination), so runtime stays ~1-3 s for H=200k×S=5.

Build: `C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free; exe exit 0; cmd `>` UTF-8/LF `results/exp195-failclosed.txt`.

## 3. Results

Regression exact (Exp194/Exp188/Exp176): baseline mPos=9 mCert=24 rho [0.94168,0.94987] accepted activate yes gain 1.332 maxW/T 153.2→22.21 (MC analog 1353 ms / window 1707 ms); aScale 0.95/0.90 accepted; Exp194 structural rows identical (aScale 0.0/0.1 `rejected_rho_ge` mCert=-1 rhoLow 0.95089/0.95063 rhoHigh 1.000/0.988; dirs=2 iters 40044/tight 4000 accepted; all others accepted).

New Exp195 lines:

```
| rejected field | status=rejected_rho_ge mPos=9 mCert=-1 rhoLow=9.5089e-01 rhoHigh=1.0000e+00 activate=false (expect false; mCert=-1 fail-closed -> crit=never/analog) |
| analog never MC on f=0 | histories=1000000 mean=0.1667 sd=0.0000 cost=193.0940 vc=0.0000e+00 maxW=0.1667 finite=yes window always=SKIPPED (wRef=0/pred NaN guard; fail-closed selects never) |
```

## 4. Conclusions and honest limits

- **Reachable reject → fail-closed analog runtime is safe (end-to-end liveness).** The explicit reject state measured by Exp194 (`mCert=-1`, rhoLow≥0.95) makes `activate=false` via the `mCert >= 1.25*mPos` clause; the analog `never` policy that `crit=activate?always:never` selects runs to completion on the worst-case zero field `F=W=wRef=0` with **finite output, no NaN/Inf, no crash/hang, exit 0** (1M histories, ~193 steps/history). The window `always` path that would divide by `wRef=0` is never selected and is additionally guarded by not being called. This upgrades the Exp155b fail-closed claim from code inspection (audit 44439ce, Exp186) + cert-only reject firing (Exp194) to an executed analog-side runtime check.
- **The degenerate numbers are a safety/liveness artifact, not a transport estimate.** With `F=0` importance, every history takes the uniform branch and exits at `+x` with the same weight `1/6`; hence `mean=0.1667`, `sd=0`, `maxW=0.1667`, `vc=0`. This is the deterministic zero-importance exit artifact and must NOT be read as a validated physical score, a zero-variance perfect estimator, or an FOM/gain result for the rejected aScale=0 field. The production meaning is only: even if certification produced no usable field, the fail-closed analog selection does not NaN/crash and the window is not activated. In a real recertification reject, analog would normally retain a valid physical/adjoint field; Exp195 deliberately tests the stronger worst-case zero field.
- **Still open (Exp196+ core, not an Exp188/194/195-style additive sweep):** the actual `F`/importance passed to analog on a production reject-recertification path; a one-config-per-process driver with a hard wall-clock deadline into `certify`/`certScan` (only iteration caps exist today); a competing non-scoring `+x` absorber / real exit-topology change with a separate detector rhs (`stepResolve:46`, `buildM2`, `residual` — removing the `+x` exit also removes the adjoint rhs source and yields trivial `no_positivity`, not meaningful rho≥1); and a true `rhoHigh>1` non-contraction beyond the leakage critical point (aScale=0 reached exactly 1.0000 high). The end-to-end window-MC NaN guard is verified by non-selection + the analog zero-field run, not by deliberately executing the NaN window call.

## 5. Classification

B/MC runtime safety/liveness (analog `alpha=0` zero-field `runMc`, H=200k×S=5, finite/exit checks) + A-equivalent deterministic operator certification (`certScan` reject status/rho/mCert) + the unchanged fail-closed boolean. Single calibrated 3D field, seed 20261223; the reject trigger and degenerate mean are specific to extreme absorption removal / zero importance on this topology. No threshold or activation logic was changed (rhoTol/decideAt 0.95; `crit = activate ? always : never` untouched).

## 6. Files / numbering

- `src/main.cpp` — Exp194 win harness + Exp195 additive `[Exp195 ...]` rejected-field analog fail-closed MC block before notes; certify/activation/runMc/accepted baseline unchanged.
- `CMakeLists.txt` — target `exp195-reject-failclosed-mc`.
- `results/exp195-failclosed.txt` — raw stdout (UTF-8/LF).
- 195 is the next global free number after Exp194. The parallel-session stashed `exp155-anisotropic-exponent-opt` (not in this repo's stash list) restores to 196+; Exp196 is also the natural number for the dedicated Exp155b deadline/exit-topology/guarded-driver core harness if pursued.
