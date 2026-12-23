# Exp122 — 窓をかけた重み分布への lognormal 尾フィットと E[W²] 予測

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、3 源 × analog/窓、各 200,000 履歴）。
- 分類ラベル: 尾の統計は経験的（C 相当）。analog の E[W²] は A 相当（密解）。

---

## 1. 目的と手法

Exp121 では analog の重み分布について、上位 1% の lognormal 型フィットが E[W²] をよく予測した（面源 0.04%、体積源 0.5%、点源 12%）。本実験は同じ解析を **RR/分割窓（W=f [0.1,4]）をかけた重み分布**にも適用し、窓が尾モデルと E[W²] 予測をどう変えるかを見る。

- 各源・各 variant（analog/窓）で 200k 履歴。閾値 `u=W_(k)`（k=n/100）に lognormal 型を条件付き MLE。
- 推定 E[W²] = u 以下の経験値 + `(k/n)·E[W²|W>u]`（Exp121 と同じ）。
- 比較対象:
  - analog の厳密値 `E_src[(I−M2)^{-1}rhs]`（1.8311·T² for the point source）。
  - 窓ありの MC `E[(ΣW)²]` = 1.7194·T²（Exp112、100M 履歴）。
  - ρ(M2)=0.9465<1（証明済みの有限性）。

## 2. 結果（生データ `results/exp122-lognormal-windowed.txt`）

| variant | source | 推定 E[W²]/T² | 厳密 E[W²]/T²（analog） | 比 |
|---|---|---|---|---|
| analog | point | 1.6153 | 1.8311 | 0.882 |
| analog | plane x=1 | 1.0882 | 1.0879 | 1.0004 |
| analog | volume | 4.3345 | 4.3113 | 1.005 |
| **window** | **point** | **1.5003** | （1.8311 analog） | **0.819** |
| window | plane x=1 | 1.0882 | 1.0879 | 1.0003 |
| window | volume | 4.3169 | 4.3113 | 1.0013 |

- **窓は点源の推定 E[W²] を下げる**: 1.6153 → 1.5003（−7%）。尾指数の低下（0.397 → 0.168、Exp093）と同方向だが、E[W²] の変化は小さい。
- **面源・体積源は窓が不発なので不変**（比 1.000–1.001 のまま）。
- 参照値との比較: 窓ありの推定 1.5003 は、窓ありの MC `E[(ΣW)²]`=1.7194 より 13% 小さく、analog の厳密値 1.8311 より 18% 小さい。点源では lognormal の外挿精度が ~10–20%（Exp121 の 12% と同程度）。
- すべて有限の値を予測し、ρ(M2)=0.9465<1 の証明と整合する。

## 3. 解釈

- 窓は重みの尾を軽くし（Hill 0.397 → 0.168）、lognormal 型フィットが予測する E[W²] も下げる。ただし E[W²] の低下は 7% に留まり、尾指数の低下ほどの効果はない。
- 窓ありの厳密な E[W²] はクロス項の未解決のため得られていない（Exp112 でブロック）。MC の 1.72 との 13% の差は lognormal 外挿の誤差の範囲（点源で 12%）。
- 分布源では窓が不発で、尾モデルは analog と同一。

## 4. 失敗・限界・未解決

- **窓ありの厳密 E[W²] は未確定**（クロス項ブロック）。比較は analog の厳密値と MC のみ。
- 点源の lognormal 外挿は 13–18% の誤差を持つ。
- 1 媒質・H=200k のみ。

## 5. 次のアクション

- y 周期の境界条件での同検証。
- 他媒質・次元での確認。
- クロス項の再導出（ブロックの再開時）。
- H を増やしたときの外挿の安定性。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\122-lognormal-windowed\src\main.cpp" -o "build\exp122.exe"
& "build\exp122.exe" 0   # analog
& "build\exp122.exe" 1   # window
```

トップレベル CMakeLists に `exp122` を追加済み。実行時間は約 26 秒（両 variant）。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp093 [../093-window-tail-weibull/README.md]、Exp112 [../112-cross-reference-100m/README.md]、Exp118 [../118-preasymptotic-models/README.md]、Exp121 [../121-lognormal-implied-ew2/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
