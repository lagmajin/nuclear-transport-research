# Exp184 — Parent-seed CI for x=4 / y=4 source controls (H=200k, Exp173/174 methodology)

- Date: 2026-12-26
- Category: `win` (window-efficiency parent-seed replicate CI; Exp154c/173/174-style significance follow-up)
- Status: complete

## 1. Purpose

Close the main caveat recorded in Exp182 (x=4, pooled gain 0.907) and Exp183 (y=4, pooled gain 1.296): both were single seedBase / S=5 pooled runs with no parent-seed or multi-base CI. Exp184 applies the proven Exp173/174 deterministic parent-rerun methodology to the two new H=200k source positions, using the Exp183 chrono harness. `runMc` / `McOut` are unmodified; the CI is an added self-contained block before the notes/output tail.

## 2. Setup / method

- Pooled baseline inherited from Exp183: 3D 16x16x16 xyz periodic, `b=0.15`, `bx=10`, S=5, H=200000, baseSeed `20261223`, window `W=f [0.1,4]`, rho cert source-independent `[0.94168,0.94987]`, m_cert=24, activate yes.
- CI block: for each position `x=4,y=8,z=8` (Exp182) and `x=8,y=4,z=8` (Exp183), re-invoke `runMc` with **S=1, H=200000** per parent seed `ps = baseSeed + 101*(si+1)`, `si=0..4`, for both never `(0,0)` and window `(alpha,beta)=(0.1,4.0)`. This is the same independent-stream spacing Exp173/174 used (the pooled S=5 runMc builds per-history RNGs from the same `baseSeed + 101*(k+1)` scheme). Deterministic rerun; no RNG tuning.
- Build: `C:\msys64\ucrt64\bin\g++.exe -std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` (warning-free). Run: exit 0 with `C:\msys64\ucrt64\bin` on PATH. Raw stdout: `results/exp184_sourcexy_ci_h200k.txt`.

## 3. Results (5 parent seeds per position; per-parent rows in the result file)

### x=4 (Exp182 topology)

| policy | vc mean | vc SD | vc CV | mean CV | gain neverVc/winVc | nonPos |
|---|---:|---:|---:|---:|---:|---:|
| never | 2.570e-04 | 1.54e-05 | 5.99% | 0.00057 | 1.000 | 0 |
| window | 2.777e-04 | 3.01e-05 | 10.84% | 0.00056 | **0.926** | 0 |

Per-parent vc (×1e-4): never 2.5/2.6/2.5/2.4/2.8; window 3.2/2.8/2.8/2.5/2.6. Per-seed window-vs-never sign is mixed (window worse on si=0/1/2, slightly better on si=3/4); window vc spread is larger.

### y=4 (Exp183 topology)

| policy | vc mean | vc SD | vc CV | mean CV | gain neverVc/winVc | nonPos |
|---|---:|---:|---:|---:|---:|---:|
| never | 1.357e-06 | 9.88e-08 | 7.28% | 0.00158 | 1.000 | 0 |
| window | 1.029e-06 | 9.14e-09 | 0.89% | 0.00087 | **1.319** | 0 |

Per-parent vc (×1e-6): never 1.3/1.3/1.4/1.3/1.5; window 1.0/1.0/1.0/1.0/1.0. The window is near-constant across all five parents while never varies.

All 20 S=1 parent reruns have positive means (`nonPos=0`); per-position mean CV is <0.2% (x ~0.0006, y <0.002), confirming stable, unbiased, mean-preserving behavior.

## 4. Reading (C replicate-CI measurement; window control B, rho cert A-equivalent)

- **y=4 robust window benefit.** Window vc is lower and extremely reproducible across parents (1.0e-6 every seed, vc CV 0.89%) versus never spread 1.3–1.5e-6 (CV 7.3%); parent-mean FOM ratio gain 1.319 confirms Exp183 pooled 1.296 and Exp161 H=10k 1.332. RR/split reliably suppresses the rare deep weights (maxW/T ~124 -> ~17–22) in the high-absorption-layer regime.
- **x=4 no window benefit, not a sharp harm.** Window vc mean is mildly above never (gain 0.926), with higher parent spread (vc CV 10.8% vs 6.0%) and mixed per-seed signs. This corroborates the Exp182 pooled 0.907 and Exp160 H=10k 0.940 negative direction — the ~1.3x center/y/z benefit does not generalize to the x=4 periodic-wrap/+x escape topology — but the parent spread means the honest statement is "no benefit / neutral-to-mildly-negative," not a proven significant harm or a universal boundary.
- Source-topology / absorption dependence of window efficiency is now supported at both pooled-H and parent-replicate level for the coupled x/y pair.

## 5. Caveats / classification

- 5 parent seeds per position, single baseSeed (20261223), H=200k, one field. This is descriptive replicate CV (C), not a formal hypothesis test or universal threshold; Exp154c multi-base formal CI / W=Tref strict reference remains open. The maxW summary line is in raw weight units while the per-parent table normalizes by that parent's analog mean; compare within a column.
- No RNG seed or result value was tuned; the parent scheme is the deterministic Exp173/174 spacing.

## 6. Files / numbering

- `src/main.cpp` — Exp183 chrono harness + self-contained Exp184 two-position parent-CI block (runMc/McOut unmodified).
- `CMakeLists.txt` — target `exp184-win-sourcexy-ci`.
- `results/exp184_sourcexy_ci_h200k.txt` — raw stdout (UTF-8/LF), pooled baseline + both CI blocks.
- 184 is the next global free number after Exp183. The parallel-session half-done `exp155-anisotropic-exponent-opt` (stashed in that environment's `stash@{0}`, not in this repo's stash list) restores to **185+** after src completion/build check.
