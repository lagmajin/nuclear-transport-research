# Exp120 — 尾モデル選択の閾値安定性（面源・体積源）

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、面源・体積源、各 200,000 履歴、k=n/1000, n/100, n/10）。
- 分類ラベル: 尾の統計は経験的（C 相当）。ρ は A 相当。

---

## 1. 目的と手法

Exp119 では点源で lognormal 型の尾が全閾値で選ばれた。本実験は **面源（x=1）と体積一様源**で同じ 3 閾値の比較を行い、選択の閾値安定性を確認する。

- 場: 3D 周期 m_cert=24。各源 200k 履歴（正の重みのみ）。
- 閾値 `u=W_(k)`、k=n/1000, n/100, n/10。
- モデル: GPD（Pareto 型）/ Weibull 型 `S=exp(−c t^β)` / lognormal 型（W~LogNormal(μ,σ) を W>u で条件付け）を MLE で当てはめ、Vuong z で比較（z>0 は行モデルが列モデルより良い）。

## 2. 結果（生データ `results/exp120-threshold-stability-sources.txt`）

### 面源 x=1

| k | GPD ξ | Weibull logLik | lognormal logLik | z (LN vs GPD) | z (LN vs Weib) |
|---|---|---|---|---|---|
| 200 | +0.382 | 4.667e+02 | **6.517e+02** | 30.85 | 292.74 |
| 2000 | +0.420 | 6.569e+03 | **8.424e+03** | 56.73 | 410.50 |
| 20000 | **−0.048** | 8.656e+04 | **1.050e+05** | 175.61 | 1375.42 |

### 体積源

| k | GPD ξ | Weibull logLik | lognormal logLik | z (LN vs GPD) | z (LN vs Weib) |
|---|---|---|---|---|---|
| 200 | +0.582 | 7.079e+02 | **8.936e+02** | 9.33 | 156.31 |
| 2000 | +0.018 | 9.476e+03 | **1.142e+04** | 87.85 | 36.16 |
| 20000 | **−0.268** | 2.228e+04 | **3.967e+04** | 356.55 | 374.70 |

- **lognormal 型が両源・全閾値で圧勝**（Vuong z は GPD に対し 9–357）。点源（Exp119）と同じく閾値に安定。
- **GPD の ξ は閾値で不安定**: 面源 +0.38→+0.42→−0.05、体積源 +0.58→+0.02→−0.27。
- GPD vs Weibull は混在: 小 k では GPD、k=20k では面源・体積源とも Weibull が勝つ（z=−95、−60）。

## 3. 解釈

- **事前漸近の重み分布が lognormal 型で記述される**という結論は、点源・面源・体積源のすべてで、閾値を 3 桁変えても成り立つ。非常に頑健。
- Pareto 型（GPD）の形状は閾値で符号を変え、尾指数の定量には使えない。Hill と GPD の食い違い（Exp078 以降）の説明になる。
- Weibull 型は GPD よりは安定だが lognormal 型に有意に劣る。
- 漸近的な有限性は依然として ρ(M2) の厳密判定が担う（m_cert=24 で ρ=0.9465）。

## 4. 失敗・限界・未解決

- 1 媒質のみ。k=n/1000 は 200 履歴で MLE の安定性が低い。
- 座標降下による MLE は大域最適を保証しない。
- モデル比較は有限性の判定には使えない（ρ が唯一の厳密基準）。

## 5. 次のアクション

- 推定された lognormal 型からの E[W²] と ρ の整合確認。
- 他の媒質・次元での確認。
- クロス項の再導出（ブロックの再開時）。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\120-threshold-stability-sources\src\main.cpp" -o "build\exp120.exe"
& "build\exp120.exe"
```

トップレベル CMakeLists に `exp120` を追加済み。実行時間は約 8 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp077 [../077-hill-tail-index/README.md]、Exp092 [../092-source-tail-gpd/README.md]、Exp118 [../118-preasymptotic-models/README.md]、Exp119 [../119-threshold-model-stability/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
