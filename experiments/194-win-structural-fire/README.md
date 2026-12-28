# Exp194 — Structural non-accept firing probe: first measured `rejected_rho_ge` (Exp155b step b)

- Date: 2026-12-27
- Category: `win` (Exp155b certification firing; Issue #4 window activation / fail-closed safety)
- Status: complete (additive cert-only observation sweep + H=200k MC baseline regression; **first real MC/cert verification that the explicit reject path fires and activation stays fail-closed**)

## 1. Purpose

Exp186 added diagnostic `CertScan.status` (accepted / rejected_rho_ge / undecided_or_cap / no_positivity / pending) but on the known certified 3D field only `accepted` ever fired. Exp187/188 uniform absorption-scale probes (strong {1.30,1.15,1.00}, weak {0.95,0.90}) stayed accepted with a non-monotonic rho peak at aScale=1.0; the Exp188 README/roadmap explicitly deferred "extreme weak/zero absorption, rho>=1 non-contraction, and 2D/1D reject/undecided firing" to a bounded structural harness (Exp155b step b proper). Exp193 then showed RR particle activity is dormant and splitting dominates at the default field, so forcing high alpha there is an artificial negative. Exp194 instead probes **already-plumbed structural/absorption/geometry fields** (`aScale`, `b`, `bx`, `dirs`, `gz`, `gy`) in the modern Exp188/186/176 win harness, CERT-ONLY (no `runMc` on variants), to actually fire a non-accepted status with no certify/activation/control-flow change and no fudge of the 0.95 threshold.

## 2. Method (additive, observation-only, bounded)

Copied Exp188 (`188-win-ascale-weak`) → `194-win-structural-fire`. The inherited baseline (`Model m`, aScale=1.0, H=200000, S=5, seed 20261223, alpha=0.1/beta=4.0) runs `certScan` + never/always/criterion `runMc` exactly as Exp188/176 (regression). After the inherited Exp188 aScale 0.95/0.90 sweep, Exp194 adds one block that, for each variant, constructs a fresh `Model pm`, changes **one public field**, and calls the unchanged `certScan(pm, rhoTol=0.95)`, printing Exp186 `status`, `mPos`, `mCert`, `rhoLow/rhoHigh`, cumulative `iters`, `tightIters`, with `cout.flush()` per variant. `certScan/certify/buildM2/jacobiStep`, the accept/reject decisions, and the fail-closed activation expression are byte-identical; no threshold is tuned.

Variants deliberately do **NOT** call `runMc`: on a non-accept, `mCert=-1` leaves `f=0`, so window `runMc(always)` would hit `wRef=W[src]=0` and `pred=0/0=NaN` (the Exp155/156/157 "f=0 MC guard" caveat), and `gz/gy=1` invalidate the fixed source (8,8,8). `certScan` itself is source-free, and periodic self-wrap keeps collapsed-dimension indices in range, so the cert-only sweep is safe. Existing iteration caps (quick 40, long power fallback 20000, tight 4000, outer Jacobi `64*gx+256=1280`) already guarantee termination; a 300 s process-tree timeout was an outer net but was not needed (whole exe exit 0, fast).

Build: `C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free; run exit 0; cmd `>` UTF-8/LF `results/exp194-structural.txt`.

## 3. Results

Baseline Exp188 field (aScale=1.0): mPos=9, mCert=24, tight rho **[0.94168, 0.94987]**, accepted, activate yes, gain vs never **1.332**, maxW/T 153.2→22.21, MC analog 1257 ms / window 1705 ms — exact Exp188/176 regression. Inherited aScale 0.95/0.90 reproduce Exp188 (accepted, mCert 30, rhoLow 0.9037/0.9113).

| variant | mPos | mCert | status | rhoLow | rhoHigh | iters | tightIters |
|---|---:|---:|---|---:|---:|---:|---:|
| 2D dirs=4 xy-planes | 9 | 24 | accepted | 0.8938 | 0.9027 | 172 | 120 |
| 1D dirs=2 x-lines | 9 | 19 | accepted (slow fallback) | 0.7874 | 0.9092 | **40044** | **4000** |
| quasi2D gz=1 self-wrap | 9 | 24 | accepted | 0.94168 | 0.94987 | 178 | 1 |
| quasi2D gy=1 self-wrap | 9 | 30 | accepted | 0.9148 | 0.9240 | 29 | 158 |
| **aScale=0 no-absorption** | 9 | **-1** | **rejected_rho_ge** | **0.95089** | **1.0000** | 281 | 0 |
| **aScale=0.1 weak-absorption** | 9 | **-1** | **rejected_rho_ge** | **0.95063** | **0.98798** | 464 | 0 |
| b=0.70 strong-barrier | 9 | 24 | accepted | 0.9315 | 0.9407 | 118 | 173 |
| bx=16 exit-plane | 9 | 30 | accepted | 0.9041 | 0.9129 | 188 | 120 |
| bx=1 inlet | 9 | 30 | accepted | 0.9059 | 0.9149 | 178 | 121 |

## 4. Conclusions

- **First measured explicit-reject firing (Exp155b step b target).** Removing absorption almost entirely — `aScale=0.0` (`a()=0`, only the hardcoded +x scoring exit removes particles) or near-entirely `aScale=0.1` — drives the Collatz/Jacobi lower bound `rhoLow` to **0.9509 / 0.9506 ≥ rhoTol 0.95** with `rhoHigh` up to **1.000 / 0.988`, so `certify` returns `decided=true, accept=false` and `certScan` sets `status="rejected_rho_ge"`, records the bounds, and deliberately does NOT early-break (Exp186 fall-through preserved). `mCert` stays **-1** and `tightIters=0` (reject path runs no tight certify).
- **Fail-closed activation holds.** The activation expression is `activate = (rhoLow > 0.90) && (mCert >= 1.25*mPos)`. On reject rhoLow is high (0.951) so the first clause is true, but `mCert=-1` makes the second clause false (`-1 >= 11.25` is false); hence `activate=false`, `crit=never` (analog). This is exactly the Exp155b audit fail-closed design, now exercised by a reachable reject state rather than only code inspection.
- **Two-regime / non-monotonic absorption response (refines Exp188).** Mild weakening aScale 1.0→0.95→0.90 (Exp188) and strengthening 1.0→1.15→1.30 (Exp187) keep rhoHigh<0.95 and mostly LOWER rhoLow from the ~0.942 peak (non-monotonic, all accepted). But EXTREME absorption removal (aScale≤0.1) crosses into a leakage-dominated, near-conservative second-moment operator (rhoHigh→1, rhoLow≥0.95) and the explicit reject fires. The reject/accept crossover in aScale lies somewhere in the unswept interval (0.1, 0.90); no precise threshold or monotone U-curve is claimed. Barrier strengthening (b=0.70), barrier/exit position (bx=1/16), and collapsed 2D/quasi2D geometry (dirs=4, gz/gy=1) all stayed accepted with rhoHigh<0.95 (gz=1 is exactly baseline because `a()`/field are z-independent).
- **1D is a slow-convergence near-cap edge, not a reject.** `dirs=2` (independent x-lines) accepted with rhoHigh 0.9092 but invoked the long power fallback: cumulative iters 40044 and tight certify hitting its 4000 cap (gap/itMax), the only variant to work the existing bounds hard. It still decided accept within the caps and fast wall time; recorded as a performance/near-undecided edge for the dedicated harness, not a firing.
- **Honest limits / Exp195+ future work.** Exp194 cert-verified the reject FIRING, bounds, status, and `mCert=-1` fail-closed state, plus an exact H=200k MC baseline regression. It did NOT run window MC on the rejected variants (guarded out: f=0/wRef=0/NaN and degenerate source), so the end-to-end runtime "reject → `runMc` analog `never` selected, no window NaN" path is supported by static fail-closed selection (`crit = activate ? always : never`, `never` alpha=0 is f=0/wRef-safe) and Exp186/audit inspection, not by a firing rejected-MC test. Also not MC-verified: a true `rhoHigh > 1` non-contraction beyond the leakage critical point (aScale=0 reached exactly 1.0000 high), a competing non-scoring +x absorber / real exit-topology change (`stepResolve:46`, `buildM2`, `residual` — removing the +x exit also removes the adjoint rhs source and yields trivial `no_positivity`, not a meaningful rho≥1), and the bounded wall-clock deadline / one-config-per-process driver. Those require the dedicated Exp155b guarded harness (Exp195+ core): analog-only MC on non-accept, source clamp for gz/gy=1, optional deadline passed into certify, and optional exit topology. No threshold was tuned; rhoTol/decideAt stays 0.95.

## 5. Classification

Deterministic M2/Collatz/damped-power/Jacobi operator certification for status/rho/mCert/iters (A-equivalent numerical solve, no MC RNG in certScan), plus B/MC H=200k×S=5 baseline gain/vc regression. Single calibrated 3D field, seed 20261223; the reject firing is specific to extreme absorption removal on this field/topology and is not a claim that all structural perturbations reject (most measured did not). Non-negativity/support unchanged for the accepted baseline (zeros=0, f_pos=1, certified Exp176–188 field).

## 6. Files / numbering

- `src/main.cpp` — Exp188 win harness (Model/certify/certScan/runMc/Exp186 status/Exp187-188 aScale probe) + Exp194 additive `[Exp194 ...]` cert-only structural sweep before notes; certify/activation/runMc-on-baseline unchanged.
- `CMakeLists.txt` — target `exp194-win-structural-fire`.
- `results/exp194-structural.txt` — raw stdout (UTF-8/LF).
- 194 is the next global free number after Exp193. The parallel-session stashed `exp155-anisotropic-exponent-opt` (not in this repo's stash list) restores to 195+; note Exp195 is also the natural number for the dedicated Exp155b guarded firing harness if pursued.
