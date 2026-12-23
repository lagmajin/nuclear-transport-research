# Exp118 — 事前漸近の尾モデル比較（GPD vs Weibull vs lognormal）

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、3 源 × 200,000 履歴、閾値 k=n/100）。
- 分類ラベル: 尾の統計は経験的（C 相当）。ρ は A 相当。

---

## 1. 目的と手法

分布源の尾指数は Hill と GPD で大きく食い違い（Exp078–099）、GPD は軽い尾を確認できなかった（Exp092）。本実験は **3 つの尾モデルを同じ超過分に最尤で当てはめ、Vuong 検定で比較**する。

- データ: 3D 周期 m_cert=24 の場から、点源・面源（x=1）・体積一様源で各 200k 履歴。正の重みのみ。
- 閾値 `u = W_(k)`、k = n/100。
- モデル（超過分 `y=W−u` の密度）:
  - **GPD（Pareto 型）**: `ξ, σ` の MLE。
  - **Weibull 型**: `S(t)=exp(−c t^β)` の `β, c` の MLE。
  - **lognormal 型**: `W ~ LogNormal(μ, σ)` を `W>u` で条件付けた分布の `μ, σ` の MLE。
- 2 パラメータ最適化は座標ごとの黄金分割（各モデル共通）。Vuong z は各観測の対数尤度差 `d_i` から `z=√k·mean(d)/sd(d)`。z>0 は行モデルが列モデルより良い。

## 2. 結果（生データ `results/exp118-preasymptotic-models.txt`）

| source | model | params | logLik | z vs GPD | z vs Weibull | z vs lognormal |
|---|---|---|---|---|---|---|
| point | GPD | ξ=−0.292, σ=1.70e-02 | 7.917e+03 | - | −45.80 | −81.74 |
| point | Weibull | β=0.135 | 1.026e+04 | 45.80 | - | −591.43 |
| point | lognormal | μ=−7.75, σ=1.05 | **1.210e+04** | **81.74** | **591.43** | - |
| plane | GPD | ξ=0.420, σ=8.33e-03 | 6.735e+03 | - | 4.90 | −56.73 |
| plane | Weibull | β=0.356 | 6.569e+03 | −4.90 | - | −410.50 |
| plane | lognormal | μ=−6.56, σ=0.56 | **8.424e+03** | **56.73** | **410.50** | - |
| volume | GPD | ξ=0.018, σ=2.82e-03 | 9.636e+03 | - | 2.17 | −87.85 |
| volume | Weibull | β=2.242 | 9.476e+03 | −2.17 | - | −36.16 |
| volume | lognormal | μ=−5.81, σ=0.185 | **1.142e+04** | **87.85** | **36.16** | - |

- **lognormal 型が 3 源すべてで圧勝**: 対数尤度は GPD より 1,200–2,700、Weibull より 1,000–1,700 大きい。Vuong z は 36–591 で有意。
- GPD vs Weibull は混在: 面源・体積源は GPD が僅差で勝ち（z=4.9, 2.2）、点源は Weibull が勝つ（45.8）。
- GPD の ξ は不安定: 点源 −0.292（Hill は 0.397）、面源 0.420（Hill 0.024）、体積源 0.018（Hill 0.007）。

## 3. 解釈

- **事前漸近（200k 履歴・上位 1%）の重み分布は lognormal 型でよく記述される**。これは Pareto 型推定（Hill/GPD）が互いに食い違い、軽い尾源で GPD が肩を当てはめてしまう理由の自然な説明になる。
- 漸近的な尾（H→∞）がどうなるかはこれとは別問題で、**有限性は ρ(M2) の厳密判定が担う**（本実験はそれを変えない）。
- lognormal 型の優勢は「この H・閾値での事前漸近形状」の話で、真の尾が lognormal だという証明ではない。

## 4. 失敗・限界・未解決

- 単一の閾値（k=n/100）・単一媒質での比較で、閾値依存性は未評価。
- Weibull/lognormal の MLE は座標降下で、大域最適の保証はない。
- 非入れ子モデルの Vuong 検定はモデル誤特定の下で解釈が限定的。
- 尾モデルの比較は有限性の判定には使えない（ρ が唯一の厳密基準）。

## 5. 次のアクション

- 閾値 k を変えたときのモデル選択の安定性。
- 推定された lognormal 型分布から E[W²] を計算し、ρ の判定と比較する（有限性の整合確認）。
- 他の媒質・次元での確認。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\118-preasymptotic-models\src\main.cpp" -o "build\exp118.exe"
& "build\exp118.exe"
```

トップレベル CMakeLists に `exp118` を追加済み。実行時間は約 1 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp077 [../077-hill-tail-index/README.md]、Exp081 [../081-gpd-mle-stability/README.md]、Exp092 [../092-source-tail-gpd/README.md]、Exp096 [../096-vuong-endpoint/README.md]、Exp099 [../099-plane-10m/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
