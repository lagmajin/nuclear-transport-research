# Exp039 — 随伴残差から分散悪化を予測できるか（GitHub Issue #2 の初版検証）

- 日付: 2026-12-23
- 状態: 完了（32×32 非分離バリア、3 配置 × 9 場、S=5 seeds × H=10,000 = pooled 50,000/場）。Issue #2 の「残差から分散悪化・手法順位を予測する経験的指標」の初版。
- 分類ラベル: 方向バイアス推定量は **B（不偏推定）**（重み補正 `0.25/q`、q>0 支持）。exact は **B かつゼロ分散**。残差指標は**経験的停止指標**であり、上界の証明は行わない（Issue #2 の指示通り）。

---

## 1. 目的と手法（Issue #2 の初版）

真の随伴解 T がない環境で補正をいつ止めるか判断するため、次を比較する:

- モデル: 32×32 層状 a(y) + バリア列。3 配置:
  - A: x=20, b=0.15（Exp031–036 で使用）
  - B: x=12, b=0.20（未使用）
  - C: x=24, b=0.10（未使用）
- 場（各配置 9 種）: `const(1)`, `linear(x/(gx+1))`, 零初期化 Jacobi m=32, 49, 66, 91, 139, 165, `exact(T)`。
- 残差 `r = L f − b`。
- 指標:
  - **m1** = `max_i |r_i| / T_ref`（T_ref は dense 解; 実用上は `v·b` で代替可能）
  - **m2** = `max_i |r_i| / max(|f_i|, δ)`、δ=1e-9（**診断用**、抽選確率の下限とは区別）
  - **m3** = `Σ_i v_i |r_i| / (v·b)`、m3s = `|Σ_i v_i r_i| / (v·b)`
    - `v` は訪問頻度: `L^T v = e_src` を解いて得る（`v·b = T_ref` を数値確認）。`m3s` は恒等的に `|f(src)−T_ref|/T_ref`。
- MC: 各場で S=5 seeds × H=10,000 = pooled 50,000、相対分散 `relvar = Var_sample/mean²`、z、FOM を測定。指標と `log10(relvar)` の Spearman / Pearson(log10) を配置別・pooled で評価。

## 2. 結果（生データ `results/exp039-residual-predictor.txt`）

### 2.1 検証・恒等式

- **v·b = T_ref** を 3 配置で確認（A diff 0, B diff 1.7e-21, C diff −3.4e-21）。
- 全 27 場（3 配置×9 場）で support OK（minQ>0）、**MC pooled |z|≤3: ALL OK**（24 非ゼロ分散場 + 3 exact zero-var）。
- 例（config A）: const FOM 31, linear 251, zero(m=32) 1.31e5, m=49 5.98e6, m=66 1.06e8, m=91 1.16e10, m=139 2.39e14, m=165 7.15e16, exact inf。relvar は 7.49e2 (const) → 1.30e-11 (m=165) → 0 (exact)。

### 2.2 指標と `log10(relvar)` の相関

配置別:

| config | metric | Spearman | Pearson(log10) |
|---|---|---|---|
| A | m1=maxR/T | **1.000** | 0.977 |
| A | m2=relR | 0.976 | **0.982** |
| A | m3=v\|r\|/vb | **1.000** | 0.935 |
| A | m3s=srcErr | **1.000** | 0.935 |
| B | m1=maxR/T | **1.000** | 0.973 |
| B | m2=relR | **1.000** | **0.985** |
| B | m3=v\|r\|/vb | **1.000** | 0.930 |
| B | m3s=srcErr | **1.000** | 0.930 |
| C | m1=maxR/T | **1.000** | 0.980 |
| C | m2=relR | 0.976 | **0.982** |
| C | m3=v\|r\|/vb | **1.000** | 0.933 |
| C | m3s=srcErr | **1.000** | 0.933 |

Pooled（3 配置・n=24 非ゼロ分散場）:

| metric | Spearman | Pearson(log10) |
|---|---|---|
| m1=maxR/T | 0.982 | 0.976 |
| m2=relR | 0.962 | **0.983** |
| m3=v\|r\|/vb | **0.999** | 0.933 |
| m3s=srcErr | **0.999** | 0.933 |

- **順位予測**: m3 / m3s（訪問頻度重み付き）が pooled Spearman 0.999 と最良、m1 は 0.982、m2 は 0.962。配置内では m1・m3・m3s が完全順位（1.000）。
- **大きさ（log 線形）予測**: m2 が最も良い Pearson(log10) 0.982–0.985。m1 は 0.973–0.980。m3/m3s は 0.930–0.935 とやや劣る。
- **m3 と m3s は本実験の全場で数値的に一致**（表示桁）。v 重み付き残差の符号がほぼ揃うためと解釈。m3s は恒等式 `|f(src)−T_ref|/T_ref`。
- **δ の影響**: m2 は δ=1e-9 で極小重要度ノードの相対残差が飽和し、高精度場で順位の同点/逆転が生じた（config A/C で Spearman 0.976 < 1）。δ を変えると順位が変わり得る（δ は診断用で抽選下限と無関係）。
- すべての指標は T_ref なしで計算可能: m2 は不要、m3/m3s は `v·b`（=T_ref）で正規化、m1 も `v·b` で正規化可。

## 3. 解釈

- Issue #2 の「残差から分散悪化・順位を予測できるか」に対し、**初版の答えは肯定的（経験的）**: 単純な max|r|/T_ref (m1)、局所相対残差 (m2)、訪問頻度重み付き残差 (m3) いずれも 24 場の log 分散と Spearman ≥0.96 で強く相関。
- **順位予測には m3（訪問頻度重み付き）が最良**（pooled Spearman 0.999）。**分散の大きさの log 予測には m2/m1 が良好**（Pearson ~0.98）。単一の指標で両方を最適化するなら m1 がバランス良い（Spearman 0.982 / Pearson 0.976）。
- **トレードオフ**: 高精度場では m2 の δ クリップにより順位予測が劣化し得る。m3 は v の計算が必要。m1 は O(N) で最も安価だが T_ref 規模の正規化に `v·b` が必要（`v` を解かなければ近似が必要）。
- 指標はいずれも**経験的**であり、上界の証明はない（Issue #2 の方針通り）。「局所支持があっても分散有限を仮定しない」ことも Exp033/PR #3 と整合。

## 4. 失敗・限界・未解決

- **上界の証明なし**（経験的相関のみ）。Issue #2 の要求のうち「二次モーメント方程式を実際の遷移確率から組み有限性と MC 分散を照合」は未実施（PR #3 の抽象二択過程が部分対応）。
- **v（訪問頻度）の計算コスト**: 本実験では `L^T v = e_src` を dense 解法で解いた（T と同程度の O(N³)）。停止指標として安価に使うには、MC 訪問頻度や安価な代理近似で v を近似する必要がある（未検証）。
- **δ=1e-9 固定のみ**。δ のスケーリング、複数 δ での順位安定性は未検証。
- 3 配置・32×32・単一 source・9 場（const/linear/zero-start 各 m/exact）のみ。MG 場・混合場・3D・分布源では未検証。場の族が zero-start の単調列を含むため、Spearman が高く出やすいバイアスがある（const/linear を入れて緩和したが、より多様な近似場が必要）。
- H=10,000×5=50,000/場。分散推定の相対誤差 ~0.6% だが、高精度場の relvar は極小で Welford long double でも下限がある（exact は zero-var として除外）。
- タイミング・denseUs は参考（3 配置合計 54ms）。
- 既存手法との前処理込み同一精度総時間の比較は本実験の主目的ではない（別途 Exp028 等で実施）。

## 5. 次のアクション

- Issue #2 の残り: 小格子で遷移確率と重みから推定量の二次モーメント方程式を構築し、有限性条件と MC 分散を照合（PR #3 の抽象結果を実モデルへ）。
- v を MC 訪問頻度/安価な代理で近似した場合の m3 の予測性能とコスト検証。
- 多様な近似場（MG、mixture、density ratio 等）・3D・分布源・より多い配置での順位予測の頑健性確認、失敗する反例の記録。
- δ と正規化のスケール不変性の検討。
- PR #3（Exp034 二択過程補助検証）のリベース後レビュー。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\039-residual-variance-predictor\src\main.cpp" -o "build\exp039.exe"
& "build\exp039.exe"
```

トップレベル CMakeLists に `exp039` を追加済み。seed `baseSeed=20261223` + 101×(seed index+1)、S=5, H=10,000（pooled 50,000/場）。

## 7. 出典

- **GitHub Issue #2**（本実験の提案元）: <https://github.com/lagmajin/nuclear-transport-research/issues/2>
- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp033 [../033-mixture-support-control/README.md]（支持と heavy-tail）、Exp035 [../035-jacobi-positivity-high-accuracy/README.md]、Exp036 [../036-zero-start-jacobi/README.md]、Exp038 [../038-zero-start-3d/README.md]。
- GitHub Issues/PR: Issue #1, PR #3: [../../docs/02-roadmap.md](../../docs/02-roadmap.md)。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error`（新規引用の追加なし）。
