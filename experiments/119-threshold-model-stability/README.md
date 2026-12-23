# Exp119 — 尾モデル選択の閾値安定性（点源）

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、点源、200,000 履歴、k=n/1000, n/100, n/10）。
- 分類ラベル: 尾の統計は経験的（C 相当）。ρ は A 相当。

---

## 1. 目的と手法

Exp118 では lognormal 型の尾が GPD・Weibull より強く選ばれたが、閾値 k=n/100 の 1 点のみだった。本実験は点源で **k=n/1000, n/100, n/10** の 3 閾値で同じ 3 モデル（MLE + Vuong 検定）を比較し、選択が閾値に安定かを確かめる。

- 場: 3D 周期 m_cert=24、点源 (8,8,8)、200k 履歴（正の重みのみ）。
- 閾値 `u=W_(k)`。超過分 `y=W−u` に GPD / Weibull 型 / lognormal 型を MLE。
- Vuong z は行モデル − 列モデルの対数尤度差から（z>0 は行が有利）。

## 2. 結果（生データ `results/exp119-threshold-model-stability.txt`）

| source | model | params | logLik | z vs GPD | z vs Weibull | z vs lognormal |
|---|---|---|---|---|---|---|
| point | GPD k=200 | ξ=**0.528**, σ=2.74e-03 | 8.739e+02 | - | 1.24 | −63.30 |
| point | Weibull k=200 | β=0.119 | 8.712e+02 | −1.24 | - | −274.80 |
| point | lognormal k=200 | μ=−7.50, σ=1.13 | **1.053e+03** | **63.30** | **274.80** | - |
| point | GPD k=2000 | ξ=**−0.292**, σ=1.70e-02 | 7.917e+03 | - | −45.80 | −81.74 |
| point | Weibull k=2000 | β=0.135 | 1.027e+04 | 45.80 | - | −591.43 |
| point | lognormal k=2000 | μ=−7.75, σ=1.05 | **1.210e+04** | **81.74** | **591.43** | - |
| point | GPD k=20000 | ξ=**−0.382**, σ=2.31e-02 | 7.475e+04 | - | −239.72 | −336.44 |
| point | Weibull k=20000 | β=0.114 | 1.196e+05 | 239.72 | - | −1618.68 |
| point | lognormal k=20000 | μ=−8.60, σ=1.07 | **1.379e+05** | **336.44** | **1618.68** | - |

- **lognormal 型が全 3 閾値で圧勝**（Vuong z は GPD に対し 63–336、Weibull に対し 275–1619）。モデル選択は閾値に安定。
- **GPD の ξ は閾値で激変**: +0.528（k=200）→ −0.292（2,000）→ −0.382（20,000）。Pareto 型の当てはめはこのデータでは不安定。
- Weibull の β は 0.11–0.14 で安定。
- GPD vs Weibull は k=200 ではほぼ互角（z=1.24）で、k を増やすと Weibull が大差で勝つ。

## 3. 解釈

- **「事前漸近の重み分布は lognormal 型でよく記述される」は閾値に依らない**（Exp118 の結論を 3 桁の k の範囲で確認）。
- GPD の形状が閾値で符号を変える（+0.53 → −0.38）ことは、Pareto 型の推定値（Hill/GPD）を尾指数の定量に使えないことの強い証拠。
- Weibull 型 β は安定だが lognormal 型に有意に劣る。
- いずれも事前漸近の形状の話で、漸近的な有限性は ρ(M2) の厳密判定が担う。

## 4. 失敗・限界・未解決

- 点源・1 媒質のみ。k=n/1000 は 200 履歴で MLE の安定性が低い。
- 座標降下による MLE は大域最適を保証しない。
- モデル比較は有限性の判定には使えない（ρ が唯一の厳密基準）。

## 5. 次のアクション

- 面源・体積源での閾値安定性。
- 推定された lognormal 型からの E[W²] と ρ の整合確認。
- 他の媒質・次元。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\119-threshold-model-stability\src\main.cpp" -o "build\exp119.exe"
& "build\exp119.exe"
```

トップレベル CMakeLists に `exp119` を追加済み。実行時間は約 5 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp077 [../077-hill-tail-index/README.md]、Exp092 [../092-source-tail-gpd/README.md]、Exp096 [../096-vuong-endpoint/README.md]、Exp118 [../118-preasymptotic-models/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
