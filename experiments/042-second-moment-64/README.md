# Exp042 — 64×64 零初期化 Jacobi 場の二次モーメント有限性検証（ρ(M2)）

- 日付: 2026-12-23
- 状態: 完了（64×64 非分離バリア、1 配置 × 9 場、S=5 seeds × H=10,000 = pooled 50,000/場）。
- 分類ラベル: 方向バイアス推定量は **B（不偏推定）**。exact は B かつゼロ分散。**M2 の spectral radius による有限性判定は A 相当の厳密計算**。MC 検証は const のみ z=−16.5 で FAILED（重い裾の有限サンプル破綻、後述）、他は OK。

---

## 1. 目的と手法

Exp038 までの高精度場（32×32・64×64・3D）の FOM/SE が「真の有限分散」に基づくかを確認する。32×32 では Exp041 で m=49 が ρ(M2)>1（発散）と判明した。本実験は 64×64（Exp037 と同じ config A: x=40, b=0.15）で、零初期化 Jacobi m=64, 80, 95, 128, 176, 258 と const/linear/exact の `κ(M2)` および理論分散 vs MC 分散を検証する。

- M2, rhs は Exp041 と同じ定義（4 方向、`(s_i/4)²/q_d`）。`u=M2u+rhs`, `Var=u_src−T_ref²`, 有限 iff ρ(M2)<1。
- べき乗法 5000 反復で ρ を算出。ρ<1 の場は `(I−M2)u=rhs` を dense(4096) で求解。
- MC: S=5×H=10k=50k/場。T_ref=2.46313e-10。

## 2. 結果（生データ `results/exp042-second-moment-64.txt`）

| field | minQ | ρ(M2) | var_theory | sd_theory | sd_MC | sd_MC/sd_th | relvar_MC | z | check |
|---|---|---|---|---|---|---|---|---|---|
| const(1) | 2.50e-1 | 0.8070 | 2.017e-14 | 1.420e-7 | 2.874e-9 | 0.0202 | 7.157e3 | **−16.524** | **CHECK FAILED** |
| linear | 1.25e-1 | 0.8071 | 9.928e-15 | 9.964e-8 | 2.816e-8 | 0.2826 | 1.527e4 | −0.146 | OK |
| **zero(m=64)** | 8.55e-7 | **89.32** | inf | inf | 7.145e-10 | n/a | 8.85 | −1.929 | **DIVERGENT (ρ≥1)** |
| **zero(m=80)** | 8.12e-3 | **1.868** | inf | inf | 2.711e-10 | n/a | 1.223 | −0.932 | **DIVERGENT (ρ≥1)** |
| **zero(m=95)** | 2.14e-2 | **1.328** | inf | inf | 1.415e-10 | n/a | 0.3285 | 1.034 | **DIVERGENT (ρ≥1)** |
| **zero(m=128)** | 4.72e-2 | **1.023** | inf | inf | 1.516e-11 | n/a | 3.792e-3 | −1.129 | **DIVERGENT (ρ≥1)** |
| zero(m=176) | 5.25e-2 | **0.9170** | 2.138e-25 | 4.624e-13 | 4.850e-13 | **1.049** | 3.877e-6 | 1.705 | OK |
| zero(m=258) | 5.25e-2 | **0.8970** | 7.346e-32 | 2.710e-16 | 3.221e-16 | 1.188 | 1.710e-12 | 2.109 | OK |
| exact | 5.25e-2 | 0.8969 | 2.407e-34 | ~0 | 0 | — | ~0 | 0.000 | OK(zero-var) |

- **ρ(M2) が 1 を跨ぐ境界**: m=128 で 1.023（発散）、m=176 で 0.917（有限）。**m≤128 の零初期化場は真の二次モーメントが無限**。支持 minQ>0、MC の |z|≤3 を満たしても有限分散は保証されない（Exp041/PR #3 と同じ）。
- **Exp037 の最適場 m=176 は有限分散（ρ=0.917）** で、理論 sd 4.624e-13 は MC sd 4.850e-13 と比 1.049。Exp037 の headline T(rel 1e-4)=2678µs (m=176) は正当。m=258 も有限（0.897、比 1.188）。
- **const(1)（IC 的）は 64×64 で z=−16.52 の検証失敗**（Exp037 の ImplicitCapture z=−3.91 と同根の重い裾）。理論分散は有限（ρ=0.807）だが、50k の MC 標本分散は理論の 2% しか捉えず（ratio 0.0202）、平均も下振れ。linear も標本分散は理論の 28%。**有限分散でも重い裾では 50k の MC 分散推定は大きく過小**。

## 3. 解釈

- **高精度場の現場検証**: Exp037 で最良とされた m=176 (1e-10) は ρ<1 で理論分散と MC が一致 → 以前の FOM/T の主張は有限分散の根拠を持つ。一方、m=64/80/95/128 の FOM（Exp037 の 1e-4/1e-3 など低 m 表）は**有限サンプルの見かけ値**であり、真の分散は無限（FOM の意味なし）。
- **2D では dimension/格子が大きいほど ρ(M2)=1 の境界 m が増える**: 32×32 では m=49 発散/66 有限（境界 49–66）、64×64 では m=128 発散/176 有限（境界 128–176）。高精度化（m 増）は分散有限化にも必要。
- **const/linear の重い裾**: ρ<1 でも 50k では分散推定が破綻し得る（const ratio 0.0202）。理論 variance 計算の重要性を示す。

## 4. 失敗・限界・未解決

- **6 場が ρ≥1（zero m=64,80,95,128 ×1配置）** と const の MC FAILED。低 m 場の FOM は有限サンプル指標としてのみ解釈すべき。
- **この実験は config 1 つ（x=40,b=0.15）のみ**。他バリア配置・3D・分布源は未検証（3D は Exp043）。
- **MC は 50k**。const/linear のように ρ<1 でも重い裾の場では分散推定が大きく過小（理論値と 70–98% ずれ）。より大 H や分散低減が必要。
- ρ はべき乗法 5000 反復の推定（収束は良好）。ρ が 1 に極めて近い場合の判定誤差は残る。
- dense (I−M2) solve は N=4096 の直接解法（メモリ ~134MB）。より大格子では反復法/前処理が必要。
- exact の var_theory は 2.4e-34（丸め）で実質 0 だが、高精度場では `u_src−T_ref²` の桁落ちが理論 sd の下限を作る（Exp043 で顕著）。

## 5. 次のアクション

- 3D 16³ の同検証（Exp043 予定/実施）。
- 分布源・複数バリア・3D 大格子での ρ(M2) 境界。
- ρ(M2) の安価推定と停止基準（残差指標 + ρ<1）の統合。
- 発散場・重い裾場での H 依存破綻の定量化。
- PR #3 リベース後レビュー。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\042-second-moment-64\src\main.cpp" -o "build\exp042.exe"
& "build\exp042.exe"
```

トップレベル CMakeLists に `exp042` を追加済み。seed `baseSeed=20261223` + 101×(seed index+1)、S=5, H=10,000。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: <https://github.com/lagmajin/nuclear-transport-research/issues/2>
- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp037 [../037-zero-start-64-scaling/README.md]、Exp033 [../033-mixture-support-control/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: <https://github.com/lagmajin/nuclear-transport-research/pull/3>。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error`（新規引用の追加なし）。
