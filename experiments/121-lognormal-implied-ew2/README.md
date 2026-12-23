# Exp121 — lognormal 型の尾フィットが予測する E[W²] と厳密値の比較

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、3 源、各 200,000 履歴）。
- 分類ラベル: 尾の統計は経験的（C 相当）。E[W²] の厳密値は A 相当（ρ の判定と密解）。

---

## 1. 目的と手法

Exp118–120 では lognormal 型の尾が GPD・Weibull より強く選ばれ、それは源と閾値に安定だった。本実験はそのモデルが **実際の二次モーメントを予測できるか**を確かめる。

- 各源で閾値 `u=W_(k)`（k=n/100）を取り、超過分に lognormal 型（μ, σ）を条件付き MLE。
- **推定 E[W²]**:
  - u 以下は経験値 `(1/n)Σ_{W≤u} W²`。
  - u 以上は `(k/n)·E[W² | W>u]`、`E[W²|W>u] = exp(2μ+2σ²)·Φ̄((log u−μ−2σ²)/σ) / Φ̄((log u−μ)/σ)`。
- **厳密 E[W²]**: `u_dense=(I−M2)^{-1}rhs` を密解し、源平均 `E_src[u_dense]`。ρ(M2)=0.9465<1 が証明済みなので有限。
- 比較は「予測 / 厳密」の比。

## 2. 結果（生データ `results/exp121-lognormal-implied-ew2.txt`）

| source | T_src | 推定 E[W²]/T² | 厳密 E[W²]/T² | 比 | ρ |
|---|---|---|---|---|---|
| point | 9.9488e-04 | 1.6153 | 1.8311 | **0.882** | 0.9465（<1 証明済み） |
| plane x=1 | 1.4821e-01 | 1.0882 | 1.0879 | **1.0004** | 同上 |
| volume | 5.4641e-02 | 4.3345 | 4.3113 | **1.005** | 同上 |

- **lognormal 型の尾フィットは E[W²] をよく予測する**: 面源は 0.04%、体積源は 0.5%、点源は 12% の差。
- lognormal はすべてのモーメントが有限なので、推定された尾は **有限の二次モーメント**を予測し、ρ=0.9465<1 の証明と整合する。
- Exp078 以降の Hill/GPD（ξ=0.02–0.42、閾値で符号が変わる）は重い尾を示唆してきたが、lognormal 型はそれを支持しない。

## 3. 解釈

- **事前漸近の重み分布は lognormal 型で量的にもよく記述される**: 上位 1% のフィットが E[W²] を 1% 級で外挿できた（面源・体積源）。
- これは Hill/GPD の食い違いと「軽い尾なのに GPD が 0.4 前後を出す」現象の説明になる: 真の分布は lognormal 型で、べき乗則モデルは肩を当てはめている。
- 有限性の厳密判定は ρ(M2)（0.9465<1）が担い、lognormal 型の予測はそれと矛盾しない。
- 点源の 12% 差は、より重い尾で上位 1% の情報だけでは外挿が不正確なため。

## 4. 失敗・限界・未解決

- 点源は 12% ずれる（1.62 vs 1.83）。
- u 以下の部分は経験値に依存する（尾の外挿だけを検証している）。
- 1 媒質・H=200k のみ。lognormal 型はあくまでヒューリスティックな族。
- クロス項込みの完全な二次モーメント（窓あり）は未解決（Exp112）。

## 5. 次のアクション

- 他の媒質・次元での確認。
- 窓をかけた重み分布に対する同様の検証（窓が尾を lognormal 型のまま軽くするか）。
- H を増やしたときの予測の安定性。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\121-lognormal-implied-ew2\src\main.cpp" -o "build\exp121.exe"
& "build\exp121.exe"
```

トップレベル CMakeLists に `exp121` を追加済み。実行時間は約 19 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp077 [../077-hill-tail-index/README.md]、Exp092 [../092-source-tail-gpd/README.md]、Exp118 [../118-preasymptotic-models/README.md]、Exp119 [../119-threshold-model-stability/README.md]、Exp120 [../120-threshold-stability-sources/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
