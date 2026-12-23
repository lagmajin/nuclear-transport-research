# Exp040 — 訪問頻度 v の安価な Neumann 近似による残差指標の計算（Issue #2 続き）

- 日付: 2026-12-23
- 状態: 完了（32×32 非分離バリア、3 配置 × 9 場、S=5 seeds × H=10,000 = pooled 50,000/場）。
- 分類ラベル: 方向バイアス推定量は **B（不偏推定）**（重み補正 `0.25/q`、q>0 支持）。exact は B かつゼロ分散。残差指標は**経験的停止指標**（上界の証明なし）。

---

## 1. 目的と手法

Exp039 で訪問頻度重み付き残差 `m3 = Σ v_i |r_i| / (v·b)` が分散順位を最もよく予測したが、`v` の計算 `L^T v = e_src` は dense 解法で T と同程度の O(N³) コストだった。本実験は **Neumann 打ち切り近似**で安価に v を近似できるか検証する:

```
v_K = Σ_{j=0}^{K} (K^T)^j e_src,   (K^T w)_i = Σ_{j~i} (s_j/4) w_j
m3K = Σ vK_i |r_i| / (vK·b),   m1K = max|r| / (vK·b)
```

- 配置・場・MC は Exp039 と同じ（A: x=20,b=0.15 / B: x=12,b=0.20 / C: x=24,b=0.10、const/linear/zero m=32..165/exact、S=5×H=10k=50k）。
- K = 5, 10, 20, 40, 80, 160, 320。exact v（dense）との L∞ 相対誤差、`vK·b / T_ref`、`m1K/m3K` と `log10(relvar)` の Spearman / Pearson、および `K * (1 回の K^T 適用時間) / dense solve 時間` を記録。
- 全 27 場 support OK、MC pooled |z|≤3: ALL OK（Exp039 と同一）。

## 2. 結果（生データ `results/exp040-visit-approx.txt`）

### 2.1 v_K の精度・正規化・コスト（config A/B/C 同傾向）

| K | relErrV (L∞/max) | vK·b / T_ref | cost K·ktUs / dense | m1K Spearman / Pearson | m3K Spearman / Pearson |
|---|---|---|---|---|---|
| 5 | 1.08e-1 | **0.000e+00** | 5.8e-4 | 0.000 / 0.000 | 0.000 / 0.000 |
| 10 | 3.95e-2 | **0.000e+00** | 1.2e-3 | 0.000 / 0.000 | 0.000 / 0.000 |
| **20** | **8.5e-3** | **3.3–3.6e-4** | **2.3–4.1e-3** | **1.000 / 0.973–0.980** | **1.000 / 0.924–0.930** |
| 40 | 5.5e-4 | 0.24–0.28 | 4.4–8.2e-3 | 1.000 / 0.973–0.980 | 1.000 / 0.929–0.934 |
| 80 | 3.6e-6 | 0.96–0.97 | 8.7–16.4e-3 | 1.000 / 0.973–0.980 | 1.000 / 0.930–0.935 |
| 160 | 2.5e-10 | 1.000 | 1.8–3.3e-2 | 1.000 / 0.973–0.980 | 1.000 / 0.930–0.935 |
| 320 | 3.1e-16 | 1.000 | 3.5–6.6e-2 | 1.000 / 0.973–0.980 | 1.000 / 0.930–0.935 |

（ktUs ≈ 2.0–2.5 µs/回、dense solve ≈ 14–18 ms。config A の値で代表。）

- **K=5, 10 は vK·b = 0**: source (16,16) から右境界 x=32 までの距離 16 より K が小さいため、`(K^T)^j e_src` が右境界に到達せず `vK·b=0`。すると `m1K/m3K` の分母が 0 になり指標が未定義（相関 0）→ **K ≥ source から境界までの距離**が必要。
- **K=20（距離 16 以上）**で vK の相対誤差は 0.85%（vK·b は T_ref の 3.3–3.6e-4 とまだ小さい）だが、**m3K の順位予測 Spearman は 1.000（exact v と同一）、Pearson(log10) 0.924–0.930（exact 0.930–0.935 とほぼ同等）**。m1K も exact m1 と同一（1.000 / 0.973–0.980）。
- **コストは dense solve の 0.23–0.41%**（K=20）→ Exp039 の v dense 求解の ~250–430 倍安価。K=40 でも 0.44–0.82%。
- 大きい K は vK·b/T_ref を 1 に近づけ（K=80 で ~0.97, K=160 で 1.000）、m3K の Pearson は exact に近づく（0.935）が、**順位予測 (Spearman) は K=20 から飽和**。

### 2.2 pooled（3 配置 n=24 非ゼロ分散場）

| K | m1K Spearman | m1K Pearson | m3K Spearman | m3K Pearson |
|---|---|---|---|---|
| 5, 10 | 0.00 | 0.00 | 0.00 | 0.00 |
| 20 | 0.99 | 0.98 | 1.00 | 0.93 |
| 40–320 | 0.98 | 0.98 | 1.00 | 0.93 |

exact v (Exp039) の pooled: m1 0.982/0.976、m3 0.999/0.933 と同等。

## 3. 解釈

- **Exp039 の最重要な実用上の欠点（v の dense 求解コスト）を、Neumann 打ち切り K=20 で解消**: コストは dense solve の ~0.3% で、m3 の順位予測性能は exact v と実質同等（Spearman 1.000, Pearson 0.93）。`vK·b` を使うため `T_ref` も不要。
- **必要条件 K ≥ source-境界距離（本モデル 16）**: K が小さいと vK·b=0 で正規化不能。K=20 はその直上で十分（vK·b は T_ref の 1/3000 程度でも順位予測は変わらない：分散順位は residual の重み付き平均の相対順序に敏感で、全体スケールは効かない）。
- **m1K は分母が config 内で定数**なので順位予測は max|r| と同じ。m3K は訪問頻度分布の形状を使うため、pooled でも 1.00 の順位予測。
- コスト面: K^T 適用は O(N)（~2 µs）; K=20 で ~40 µs vs dense solve ~15–18 ms。**停止指標を O(N) で近似可能**。

## 4. 失敗・限界・未解決

- **K < source-境界距離 で vK·b=0（未定義）**。K の下限は幾何（距離）に依存し、一般の 3D・分布源・複数境界では source から最遠の正ペイオフ境界までの距離以上が必要。
- **vK·b/T_ref は K=20 で 3.5e-4 と非常に小さい**（vK は境界近傍の訪問をまだ過小評価）。m3K の順位は保たれるが、m3K の絶対値は exact m3 と一致しない（正規化が vK·b で小さいため m3K は相対的に大きくなる可能性）。本実験は相関のみ評価し絶対値の一致は未検証。
- **指標は経験的**（上界なし）。3 配置・32×32・9 場（const/linear/zero 列/exact）のみ。MG・mixture 等の多様な場、3D、分布源、高吸収では未検証。
- MC は S=5×H=10k=50k/場、Exp039 と同一 seed。pooled |z|≤3 ALL OK だが、分散推定の統計誤差は残る。
- vK の打ち切りは長経路訪問を無視する近似。K=20 で順位予測が良いのは本実験の場の族（zero-start の単調列を含む）に依存する可能性がある。

## 5. 次のアクション

- 実モデルでの**二次モーメント方程式**（`(I−M2)u=rhs`, `ρ(M2)<1` 判定）の構築と MC 分散照合（Exp041 予定 / Issue #2 残タスク）。
- 多様な近似場・3D・分布源・高吸収での m3K の頑健性と K 下限の一般化。
- m3K の絶対値校正（vK·b の過小評価をどう補正するか）。
- PR #3（Exp034 二択過程補助検証）のリベース後レビュー。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\040-visit-frequency-approximation\src\main.cpp" -o "build\exp040.exe"
& "build\exp040.exe"
```

トップレベル CMakeLists に `exp040` を追加済み。seed `baseSeed=20261223` + 101×(seed index+1)、S=5, H=10,000。

## 7. 出典

- **GitHub Issue #2**（本実験の提案元）: <https://github.com/lagmajin/nuclear-transport-research/issues/2>
- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp039 [../039-residual-variance-predictor/README.md]（残差指標の初版）、Exp033 [../033-mixture-support-control/README.md]、Exp035 [../035-jacobi-positivity-high-accuracy/README.md]。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error`（新規引用の追加なし）。
