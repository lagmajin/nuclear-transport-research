# Exp100 — mean-excess による肩の自動除去と GPD プラトー選択

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、面源・体積源、各 10M 履歴）。
- 分類ラベル: 尾の統計は経験的（C 相当）。ρ は A 相当（m_cert=24 で ρ=0.9465、有限性は証明済み）。

---

## 1. 目的と手法

Exp099 まで、分布源の尾指数は Hill と GPD で大きく食い違い、閾値の選び方が目視だった。本実験は **肩の自動除去則**を実装する。

- **mean-excess 関数** `e(u) = E[W−u | W>u] = (Σ_{W_i>u}(W_i−u)) / #{W_i>u}`。GPD 尾なら `u` に対して線形で、傾きは `ξ/(1−ξ)`。
- **規則**: k のグリッド（100 から n/10 まで幾何）で、区間 [k, 10k] の mean-excess の線形回帰 R² を計算し、R²≥0.99 を満たす最大の k（=最も広い線形領域）を k_sel とする。
- k_sel で GPD MLE・Hill・mean-excess の傾き由来の ξ を比較し、周辺 [k_sel/4, 4k_sel] の GPD 中央値を「プラトー」として報告する。

## 2. 結果（生データ `results/exp100-mean-excess-shoulder.txt`）

| source | k_sel | u_sel | mean-excess 傾き ξ | GPD ξ at u_sel | GPD CI | Hill at k_sel | Hill CI | GPD プラトー中央値 |
|---|---|---|---|---|---|---|---|---|
| plane x=1 | 100 | 5.266e-01 | 0.487 | 0.600 | [0.287, 0.914] | 0.310 | [0.249, 0.370] | **0.535** |
| volume uniform | 5481 | 4.581e-01 | 0.585 | 0.494 | [0.454, 0.534] | 0.038 | [0.037, 0.039] | **0.512** |

- 面源は **k=100**（最上位 0.001%）でのみ線形性が成り立ち、CI は [0.287,0.914] と極端に広い。
- 体積源は k=5,481 で GPD 0.494 [0.454,0.534]、Hill 0.038。
- **GPD・mean-excess・プラトー中央値はいずれも 0.49–0.60 で 0.5 の周り〜上にあり、証明済みの有限性 ρ=0.9465（ξ<0.5 を要求）と矛盾する**。
- Hill は 0.04–0.31 で 0.5 未満。

## 3. 解釈

- **自動の肩除去でも Hill–GPD の不一致は解消しない**。mean-excess の R² 基準は極端な尾（k=100）にしか線形性を見出さず、そこでの推定は不確か。
- **GPD 系の推定が 0.5 以上になるのは統計的アーティファクト**と言える: ρ(M2)=0.9465<1 が証明済みで、真の ξ は 0.5 未満でなければならない。したがって GPD/mean-excess の 0.5 前後の値は信頼できない。
- Hill の 0.04–0.31 は 0.5 未満だが、Exp099 の通り H とともに増加する未収束値。
- 結論: 分布源の尾指数の定量は、閾値選択を自動化しても未解決。有限性の判定は ρ の証明が唯一の手段である。

## 4. 失敗・限界・未解決

- **自動則は面源で k=100 という無意味な閾値を選ぶ（負の結果）**。
- GPD 系の推定は証明済みの有限性と矛盾する値を出し得る。
- 1 媒質・2 源のみ。mean-excess の R² 基準は局所的で、漸近モデルの検証にはなっていない。
- 肩と尾を分けることは、この H では本質的に難しい。

## 5. 次のアクション

- 事前漸近（pre-asymptotic）な尾モデル（Weibull 型・対数正規型など）の当てはめ比較。
- 有限性が確定した場では尾指数の追及を打ち切り、ρ の証明と窓の効果（重みの軽減）に注力する。
- 他の媒質・次元での確認。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\100-mean-excess-shoulder\src\main.cpp" -o "build\exp100.exe"
& "build\exp100.exe"
```

トップレベル CMakeLists に `exp100` を追加済み。実行時間は約 13 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp077 [../077-hill-tail-index/README.md]、Exp092 [../092-source-tail-gpd/README.md]、Exp097 [../097-threshold-stability/README.md]、Exp099 [../099-plane-10m/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
