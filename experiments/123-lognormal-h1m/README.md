# Exp123 — lognormal 外挿 E[W²] の H 依存（点源、H=1M）

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、点源、H=1M、analog/窓）。
- 分類ラベル: 尾の統計は経験的（C 相当）。analog の E[W²] は A 相当（密解）。

---

## 1. 目的と手法

Exp122 では上位 1% の lognormal 型フィットから外挿した E[W²] が、点源 analog で 1.6153·T²（厳密値 1.8311 の 88%）だった。本実験は履歴数を 5 倍（S=5×200k=1M）にして、この 12% の差が H とともに縮むかを確認する。

- 点源、analog と窓（W=f [0.1,4]）。閾値 k=n/100。
- 推定 E[W²] = u 以下の経験値 + (k/n)·E[W²|W>u]（lognormal 型）。
- 厳密値は analog の密解 `E_src[(I−M2)^{-1}rhs]` = 1.8311·T²。

## 2. 結果（生データ `results/exp123-lognormal-h1m.txt`）

| variant | H | 推定 E[W²]/T² | 厳密 E[W²]/T² | 比 |
|---|---|---|---|---|
| analog | 200k（Exp122） | 1.6153 | 1.8311 | 0.882 |
| **analog** | **1M** | **1.6458** | 1.8311 | **0.899** |
| window | 200k（Exp122） | 1.5003 | （1.8311 analog） | 0.819 |
| **window** | **1M** | **1.5155** | （1.8311 analog） | 0.828 |

- H を 5 倍にすると analog の推定は 1.6153 → 1.6458 と厳密値に近づく（差は 12% → 10%）。収束は遅いが方向は正しい。
- 窓ありも 1.5003 → 1.5155 と同様に微増。
- 推定値はすべて有限で、ρ(M2)=0.9465<1 と整合。

## 3. 解釈

- lognormal 外挿は点源で 10% 程度の系統差を残す。これは重い尾（ξ≈0.4）の遅い収束と整合し、H を増やすとゆっくり改善する。
- 面源・体積源では 1% 未満で一致していた（Exp121）ので、差は尾の重さに比例している。
- 窓ありの推定が analog より低いのは、窓が尾を軽くするため（Exp093 の Hill 0.397 → 0.168）。

## 4. 失敗・限界・未解決

- 点源 analog の 10% 差は解消していない（H=1M でも）。
- 窓ありの厳密 E[W²] はクロス項ブロックのため未確定。
- 1 媒質のみ。k=n/100 固定。

## 5. 次のアクション

- H をさらに増やす（10M 級）か、閾値 k を変えて外挿の安定性を確認。
- y 周期の境界条件。
- 他媒質・次元。
- クロス項の再導出（ブロックの再開時）。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\123-lognormal-h1m\src\main.cpp" -o "build\exp123.exe"
& "build\exp123.exe" 0   # analog
& "build\exp123.exe" 1   # window
```

トップレベル CMakeLists に `exp123` を追加済み。実行時間は約 33 秒（両 variant）。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp093 [../093-window-tail-weibull/README.md]、Exp118 [../118-preasymptotic-models/README.md]、Exp121 [../121-lognormal-implied-ew2/README.md]、Exp122 [../122-lognormal-windowed/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
