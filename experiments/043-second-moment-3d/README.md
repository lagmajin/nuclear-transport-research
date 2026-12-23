# Exp043 — 3D 16×16×16 零初期化 Jacobi 場の二次モーメント有限性検証（ρ(M2)）

- 日付: 2026-12-23
- 状態: 完了（3D 16×16×16、1 配置 × 9 場、S=5 seeds × H=10,000 = pooled 50,000/場）。
- 分類ラベル: 方向バイアス推定量は **B（不偏推定）**。exact は B かつゼロ分散。**ρ(M2)<1 判定は A 相当の厳密計算**。MC pooled |z|≤3: ALL OK（9 場すべて）。

---

## 1. 目的と手法

Exp038 の 3D 16³ の主要高精度場（m=79 など）が有限分散か確認する。3D 6 方向モデル（barrier x=10, b=0.15）で、const, linear, zero m=49, 60, 79, 100, 140, 205, exact の ρ(M2) と理論分散 vs MC 分散を検証。

- M2 の定義は Exp041 の 3D 版: `M2[i][j] = Σ_{d→j} (s_i/6)² / q_d(i)`, `rhs_i = (s_i/6)² / q_exit(i)`。有限 iff ρ(M2)<1。
- べき乗法 5000 反復。ρ<1 の場のみ `(I−M2)u=rhs` を dense (N=4096) で求解。T_ref=3.62361e-04。
- MC S=5×H=10k=50k/場。

## 2. 結果（生データ `results/exp043-second-moment-3d.txt`）

| field | minQ | ρ(M2) | var_theory | sd_theory | sd_MC | sd_MC/sd_th | relvar_MC | z | check |
|---|---|---|---|---|---|---|---|---|---|
| const(1) | 1.667e-1 | 0.7778 | 1.610e-5 | 4.013e-3 | 4.261e-3 | 1.062 | 142.5 | -0.285 | OK |
| linear | 8.333e-2 | 0.7791 | 7.508e-6 | 2.740e-3 | 2.721e-3 | 0.993 | 61.84 | -1.338 | OK |
| zero(m=49) | 2.538e-2 | 0.8924 | 2.461e-10 | 1.569e-5 | 1.524e-5 | 0.971 | 1.768e-3 | 0.203 | OK |
| zero(m=60) | 2.541e-2 | 0.8760 | 1.783e-11 | 4.223e-6 | 4.090e-6 | 0.969 | 1.274e-4 | -0.138 | OK |
| zero(m=79) | 2.542e-2 | **0.8702** | 1.579e-13 | 3.974e-7 | 3.792e-7 | **0.954** | 1.095e-6 | 0.320 | OK |
| zero(m=100) | 2.542e-2 | 0.8695 | 6.819e-16 | 2.611e-8 | 2.414e-8 | 0.924 | 4.437e-9 | 0.146 | OK |
| zero(m=140) | 2.542e-2 | 0.8695 | 1.654e-20 | 1.286e-10 | 1.083e-10 | 0.842 | 8.934e-14 | -0.029 | OK |
| zero(m=205) | 2.542e-2 | 0.8695 | 1.588e-21 | 3.985e-11 | 1.382e-14 | 3.469e-4 | 1.455e-21 | -0.114 | OK |
| exact | 2.542e-2 | 0.8695 | 1.482e-21 | 3.850e-11 | 0 | 0 | 4.71e-29 | 0.000 | OK(zero-var) |

- **全 9 場が ρ(M2)<1（発散 0）**。3D では 6 方向（1/6）のため重み分散が 2D 4 方向より小さく、m=49 でも ρ=0.892 で有限。**Exp038 の最適場 m=79 は ρ=0.870 で有限分散が保証され、理論 sd と MC sd は比 0.954**。
- 有限場の比較（m49–m100）: 比 0.924–0.971。const/linear は 1.062/0.993 と 3D では良好（2D 64×64 の const のような 50k 破綻はない）。
- **超高精度 m=205 / exact の理論 sd は数値的な床 ~3.9e-11 に支配される**: `var_theory = u_src − T_ref²` は ~1.3e-7 の二数の差で真の分散が ~1e-21 以下になると double の桁落ち（~1e-21, sd ~3.9e-11）が支配的。exact の真の分散は 0（MC zero-var）だが var_theory は 1.48e-21 と表示される。m=205 の MC sd 1.38e-14 はこの床よりずっと小さく、比 3.5e-4 は理論側の数値床による見かけ。m=140 は variable 1.65e-20 で床の ~10 倍、比 0.842 と影響が残る。
- MC pooled |z|≤3: ALL OK。max |sd_MC/sd_th−1| = 0.9997（m205 の数値床による）。

## 3. 解釈

- **3D 16³ の Exp038 headline は有限分散の根拠を持つ**: m=79 (1e-6) は ρ=0.870、m=140/205 も ρ=0.870（同じく有限）で、Exp038 の T 最適 m=79 は正当。2D 64×64 では m=95 が発散（Exp042）だったのと対照的で、**次元・方向数（4 vs 6）で ρ(M2) の境界が大きく変わる**。
- **m=49 でも 3D では有限**（ρ=0.892）。支持 minQ>0 だけでは不十分という Exp041 の教訓は次元・モデル依存であり、ρ(M2) を実際に計算する必要がある。
- **数値的注意**: 超高精度場では `u_src − T_ref²` の桁落ちが理論分散の下限を作る。分散を直接解く式（中心化した二乗モーメント）や long double/反復精密化が必要（未実装）。
- 3D では const/linear も 50k で理論分散と一致し、2D 64×64 より重い裾が軽い（coll 数も少ない）。

## 4. 失敗・限界・未解決

- 発散場は 0 だったが、**より低 m（例 m=20–30）や別配置・高吸収では ρ≥1 の可能性**は未検証。
- **m=205/exact の理論 sd は数値床 ~3.9e-11** のため比較不能。高精度域の理論分散には中心化式または高精度演算が必要。
- **1 配置（x=10,b=0.15）・3D 16³ のみ**。分布源・複数バリア・3D 大格子は未検証。
- MC 50k。3D は重い裾が軽いが、高精度 m=140 では比 0.842 と MC 分散の揺らぎ/数値床の影響。
- dense `(I−M2)` 求解 N=4096（~1.5s/場、メモリ ~134MB）。より大格子では反復法/前処理が必要。
- ρ はべき乗法 5000 反復の推定。

## 5. 次のアクション

- 中心化した分散方程式の実装で超高精度域の数値床を除去。
- 3D の低 m・分布源・複数バリア・高吸収での ρ(M2) 境界。
- 2D/3D の ρ(M2) 境界のスケーリング則（dimension, direction count, 吸収）。
- 残差指標 + ρ の停止基準統合、ρ の安価推定。
- PR #3 リベース後レビュー。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\043-second-moment-3d\src\main.cpp" -o "build\exp043.exe"
& "build\exp043.exe"
```

トップレベル CMakeLists に `exp043` を追加済み。seed `baseSeed=20261223` + 101×(seed index+1)、S=5, H=10,000。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: <https://github.com/lagmajin/nuclear-transport-research/issues/2>
- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp042 [../042-second-moment-64/README.md]、Exp041 [../041-second-moment-equation/README.md]、Exp038 [../038-zero-start-3d/README.md]、Exp033 [../033-mixture-support-control/README.md]。
- PR #3: <https://github.com/lagmajin/nuclear-transport-research/pull/3>。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error`（新規引用の追加なし）。
