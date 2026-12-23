# Exp099 — 面源の尾指数の H=10,000,000 再測定

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、面源、S=5×2M=10M 履歴、k=1k..50k）。
- 分類ラベル: 尾の統計は経験的（C 相当）。ρ は A 相当。

---

## 1. 目的と手法

Exp098 では面源の Hill（0.050）と GPD（0.429）が 8 倍食い違い、確定しなかった。本実験は **H を 10M（Exp098 の 10 倍）**にして同じ k 掃引を行い、どちらの推定量が収束しているかを判定する。GPD の MLE は負の ξ（有界支持）も許容している（黄金分割の範囲 [−0.45, 2.0]）。

- 場・源: 3D 周期 m_cert=24、面源（x=1）。
- Hill: `ξ_k = mean log(W_(i)/W_(k))`、CI `ξ±1.96ξ/√k`。
- GPD: 閾値 `u=W_(k)` の超過分に MLE、CI `ξ±1.96(1+ξ)/√k`。

## 2. 結果（生データ `results/exp099-plane-10m.txt`）

| source | k | Hill ξ | Hill CI | GPD ξ | GPD CI |
|---|---|---|---|---|---|
| plane | 1000 | 0.198 | [0.186, 0.211] | 0.384 | [0.298, 0.469] |
| plane | 5000 | 0.147 | [0.142, 0.151] | 0.373 | [0.335, 0.411] |
| plane | 10000 | 0.124 | [0.121, 0.126] | 0.380 | [0.353, 0.407] |
| plane | 20000 | 0.104 | [0.103, 0.106] | 0.371 | [0.352, 0.390] |
| plane | 50000 | 0.081 | [0.080, 0.081] | 0.381 | [0.368, 0.393] |

- **GPD は k=1k–50k で 0.37–0.38 と安定**（プラトー）。
- **Hill は k とともに減少**（0.198 → 0.081）するが、**固定 k では H とともに増加**する: k=20k で H=200k の 0.024 → 1M の 0.050 → **10M の 0.104**（H 1 桁ごとに約 2 倍）。
- 負の ξ（有界支持）は選ばれない（全 CI が正）。

## 3. 解釈

- **Hill は収束していない**: 固定 k で H 1 桁ごとに約 2 倍になる対数的な遅さで GPD の ~0.38 に近づいている。したがって以前の「軽い尾」（0.007–0.05）は有限 H の見かけであり、機構が説明できた。
- GPD のプラトー（0.37–0.38）が現時点で最も信頼できる面源の尾指数で、`E[W²]` は有限（ξ<0.5）。ρ=0.9465 の証明とも矛盾しない。
- ただし GPD が肩を当てはめている可能性は排除できず、Hill が 0.38 に到達する H は外挿で 1G 級になる。

## 4. 失敗・限界・未解決

- **完全な決着ではない**: Hill の収束は H=10M でも未達で、GPD プラトーの正当性は経験的。
- 肩の自動除去則は未実装（k のプラトーを目で選んでいる）。
- 1 媒質・1 源のみ。CI は漸近近似。
- 負の ξ は選ばれなかったが、より大 k では負になる可能性は残る。

## 5. 次のアクション

- 肩の自動除去（mean-excess の線形性検査など）と GPD プラトーの自動選択。
- H をさらに増やす（100M、約 40 秒）か、尾の外挿。
- 他の媒質・次元での確認。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\099-plane-10m\src\main.cpp" -o "build\exp099.exe"
& "build\exp099.exe"
```

トップレベル CMakeLists に `exp099` を追加済み。実行時間は約 4 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp077 [../077-hill-tail-index/README.md]、Exp092 [../092-source-tail-gpd/README.md]、Exp097 [../097-threshold-stability/README.md]、Exp098 [../098-tail-1m/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
