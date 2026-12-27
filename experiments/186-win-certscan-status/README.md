# Exp186 — CertScan diagnostic status (Exp155b audit step a, behavior-preserving)

- Date: 2026-12-26
- Category: `win` (window activation certification diagnostics; Exp155b robustness follow-up)
- Status: complete (diagnostics struct + outcome recording; accept path MC-verified as no-op)

## 1. Purpose

Implement the safe half (step a) of the Exp155b scope established by the read-only certScan audit (commit `44439ce`, roadmap 2026-12-26 note, Issue #4). The audit found activation already fail-closed, but `CertScan` had no status/reason and collapsed explicit reject / undecided / cap into `mCert=-1, rho=0, iters`. This adds diagnostic outcome recording WITHOUT changing activation control flow and WITHOUT the risky early reject-break (audit step b: a dedicated aScale / rho>=1 / 2D/1D firing harness is still required to MC-verify the non-accepted statuses).

## 2. Change (behavior-preserving)

On the Exp176 H=200k chrono harness (3D 16^3 xyz periodic, `b=0.15`, `bx=10`, `S=5`, `H=200000`, baseSeed 20261223, window `W=f [0.1,4]`):

- `CertScan` gains `const char* status = "pending";`.
- accept branch (`used.decided && used.accept`): sets `out.status="accepted"` alongside `mCert` / tight rho; `break` unchanged.
- new `else if (used.decided && !used.accept)`: records `status="rejected_rho_ge"` and `out.rhoLow/rhoHigh = used.*`, but does **NOT** break — falls through to the existing `nextCheck` checkpoint exactly as before (no decision/control-flow change). Rationale (audit): M2(f_k) evolves with Jacobi steps, so an early-checkpoint rhoLow>=rhoTol is not proven permanent; early-break could wrongly truncate a later valid certification.
- after the scan loop, a still-`pending` status is classified `no_positivity` (mPos<0) or `undecided_or_cap` (mPos>=0, mCert<0).
- activation `cs.rhoLow>0.90 && cs.mCert>=1.25*mPos`, `crit = activate ? always : never`, is unchanged. On reject mCert stays -1, so activate remains false regardless of the recorded rhoLow: fail-closed.

## 3. Verification

Build: `C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` (warning-free). Run: exit 0 with `C:\msys64\ucrt64\bin` on PATH. Raw stdout: `results/exp186_certscan_status_h200k.txt`.

The known certifying 3D field reproduces Exp176 H=200k exactly: rho `[0.94168,0.94987]`, m_pos=9, m_cert=24, tighten iters 1, scan iters 178, activate yes; never mean 1.0000 / maxW 153.2 / cost 27.4 / vc 2.2e-5; window 0.9985 / 22.21 / 33.2 / 1.6e-5; gain 1.332. Only wall timing differs (18.5 / 1001.9 / 1247.6 ms). This confirms the added fields/branches do not alter the accept-path MC output (no-op). `status="accepted"` is assigned on the verified accept path. The `rejected_rho_ge` / `undecided_or_cap` / `no_positivity` assignments are compile-verified recording only; those regimes do not fire on the known certifying field, and their MC validation awaits the aScale/2D/1D harness (Exp155b step b).

## 4. Caveats / classification

Diagnostics/observability instrumentation (C for the no-op MC verification; the status enum is code instrumentation, not a new estimator). No new MC conclusion about rho>=1 / non-contracting fields; no early-break guard; no aScale/2D/1D results. The fail-closed safety property was already present and is preserved, not newly proven for the reject regime. Single known field, H=200k, S=5, baseSeed 20261223.

## 5. Files / numbering

- `src/main.cpp` — Exp176 chrono harness + CertScan status recording.
- `CMakeLists.txt` — target `exp186-win-certscan-status`.
- `results/exp186_certscan_status_h200k.txt` — raw stdout (UTF-8/LF).
- 186 is the next global free number after Exp185. The parallel-session half-done `exp155-anisotropic-exponent-opt` (stashed in that environment's `stash@{0}`, not in this repo's stash list) restores to 187+; Exp155b step (b) aScale/rho>=1/2D/1D firing harness also 187+.
