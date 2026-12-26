# Exp177 — z-offset source (sz=3) control at H=200k (symmetry confirmation)

- Date: 2026-12-24
- Category: `win` (source-position control / timing-harness measurement)
- Status: complete

> **Correction record (2026-12-26, follow-up to `fb37201` / merge `d5cb92c`).**
> The initial Exp177 commit changed only the cout label and this README to claim `sz=3`; the
> actual coordinate-line patch silently did not match the source text, so the compiled code kept
> `const int sx = g/2, sy = g/2, sz = g/2;` (= center 8,8,8). The bit-identical match to Exp176
> was therefore a center re-run, not an applied z offset. A post-merge source audit caught the
> label/code mismatch. This follow-up changes the coordinate to `sz = 3` and re-runs the same
> H=200k / S=5 harness. The corrected run reproduces the same MC statistics (mean, maxW, cost,
> vc, gain, rho/cert) as Exp176 and the earlier Exp177 output, confirming both the fix and the
> z-translation invariance of this z-independent field; only wall-clock timing differs. Exp162
> (z=4, H=10k) had already established the same z-symmetry. No RNG seed or result value was
> tuned; `results/exp177_sourcez3_h200k.txt` is now produced by the corrected `sz=3` binary.

## 1. Purpose

Control for source z position at the H=200k timing point. Exp162 moved source to z=4 at H=10k and matched center-source Exp153 exactly; this checks the same z-translation invariance at H=200k (Exp176 baseline) to confirm the H=200k plateau measurement is not sensitive to the periodic z coordinate.

## 2. Setup

Identical to Exp176 except source z: `sx=8, sy=8, sz=3` (center was sz=8). 3D 16x16x16, xyz periodic, `b=0.15`, `S=5`, `H=200000`, window `W=f [0.1,4]`, rho/m_cert certified activation (`m_pos=9`, `m_cert=24`, rho in `[0.94168,0.94987]`, activate=yes). Build: g++ (MSYS2 ucrt64) `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` (warning-free). Run: exit 0 with `C:\msys64\ucrt64\bin` on PATH.

## 3. Symmetry argument (A, code-level)

The medium is z-periodic and `a(x,y)` depends only on (x,y); escape is +x only; source weight is uniform. Therefore translating the source by Δz leaves the (x,y,dir,weight) Markov process invariant under periodic wrap. With the same RNG seed/stream, trajectories are identical up to z-translation, so MC outputs should match Exp176 bit-for-bit in this implementation.

## 4. Results (from `results/exp177_sourcez3_h200k.txt`)

| policy | mean/T_ref | maxW/T_ref | mean cost | var*cost | regret | gain vs never |
|---|---:|---:|---:|---:|---:|---:|
| never (analog) | 1.0000 | 153.2 | 27.4 | 2.2e-05 | 1.332 | 1.000 |
| always (window) | 0.9985 | 22.21 | 33.2 | 1.6e-05 | 1.000 | 1.332 |
| criterion | 0.9985 | 22.21 | 33.2 | 1.6e-05 | 1.000 | 1.332 |

Timing (corrected z=3 rerun, wall-clock; MC statistics are the reproducible part): setup 19.7 ms, MC analog 977.7 ms (0.978 us/root-history), MC window 1312.7 ms (1.313 us/root-history), total incl setup 997.4/1332.5 ms. The earlier committed timing (16.8 / 929.0 / 1221.5 ms) was from the label-only center run; the difference is machine/load noise and does not affect any statistic.

## 5. Reading

- Outputs match Exp176 exactly (gain/vc/maxW/cost/mean identical), confirming the z-translation invariance at H=200k. Timing differs slightly (wall-clock noise) as expected.
- This is a **control/symmetry confirmation**, not a new effect. It confirms z-offset is not an independent robustness axis in this z-invariant field (consistent with Exp162 at H=10k). x/y offsets remain meaningful because x couples to escape/+x boundary and y couples to absorption `a(y)`.
- Classification: symmetry argument A (code-level invariance); measurement C (confirms identical outputs at H=200k). No bias/efficiency claim beyond confirmation.

## 6. Files

- `src/main.cpp` — Exp176 harness with `sz=3`.
- `CMakeLists.txt`
- `results/exp177_sourcez3_h200k.txt` — raw stdout (UTF-8/LF).

## 7. Next

- Do not spend more sweeps on z-offset (symmetry is settled). Meaningful source controls are x/y offsets (coupled directions) or a different field.
