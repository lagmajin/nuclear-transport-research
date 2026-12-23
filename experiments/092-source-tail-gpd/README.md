# Exp092 — 源依存の尾指数の GPD-MLE による確認

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、3 源 × 200,000 履歴、GPD は k=500/2000/10000）。
- 分類ラベル: 尾の統計は経験的（C 相当）。ρ は A 相当。

---

## 1. 目的と手法

Exp091 で Hill 尾指数は点源 0.397、面源 0.024、体積源 0.007 となり、窓の便益が源に依存することを説明した。本実験は同じサンプルに **GPD の MLE**（プロファイル尤度、`ξ ± 1.96(1+ξ)/√k` の漸近 CI）を当てはめて確認する。

- 場・源・履歴数は Exp091 と同一（3D 周期、m_cert=24、S=5×H=40k）。
- 閾値 k=500 / 2,000 / 10,000（上位重み）。

## 2. 結果（生データ `results/exp092-source-tail-gpd.txt`）

| source | nodes | Hill ξ (Exp091) | Hill CI | GPD 500 | GPD 2000 | GPD 10000 | GPD CI (2000) |
|---|---|---|---|---|---|---|---|
| point (8,8,8) | 1 | 0.397 | [0.390, 0.403] | 0.389 | **0.330** | 0.377 | [0.271, 0.388] |
| plane x=1 | 256 | 0.024 | [0.023, 0.024] | 0.441 | **0.421** | 0.469 | [0.359, 0.483] |
| volume uniform | 4096 | 0.007 | [0.007, 0.007] | 0.559 | **0.365** | −0.223 | [0.305, 0.425] |

- **点源は GPD でも確認**: 0.33–0.39 で Hill の 0.397 と整合（CI [0.27, 0.39]）。
- **面源・体積源は GPD と Hill が大きく食い違う**: GPD は 0.37–0.47 だが Hill は 0.007–0.024。閾値による変動も大きい（体積源は −0.22〜0.56）。
- GPD は k=2000 で「点源 0.330 < 面源 0.421」と Hill と逆の順序を与える。

## 3. 解釈

- 面源・体積源の重み分布は実質的に有界に近く（maxW/T_ref は 2.7 / 9.3）、上位 1% の領域はべき乗則の尾ではなく分布の「肩」にある。GPD はそこを無理に当てはめるため、正の形状（~0.4）という見かけの値を出す。
- Hill はより大きな k（10% 前後）で 0.007–0.024 とほぼ 0 を与え、maxW/T の小ささとも整合する。**質的な順序（点源が圧倒的に重い）は Hill・maxW・窓の効果の 3 者が一致**しており、GPD はそれを確認できていない。
- したがって「源依存の尾」の結論は点源については確実、面源・体積源は Hill と maxW による弱い証拠に留まる（GPD は不適切な外挿）。

## 4. 失敗・限界・未解決

- **GPD-MLE は面源・体積源の軽い尾を確認できず、Hill と逆の順序を与える（負の結果）**。
- k の選択に強く依存し、有界に近い分布では GPD の仮定自体が破綻する。
- 200k 履歴・1 媒質のみ。Hill の CI はバイアスを含まない。
- 軽い尾（ξ≈0）の判定には、有界性を仮定しない別の指標が必要。

## 5. 次のアクション

- 有界・軽い尾に対する推定（例: 経験分布の上端、maxW の H 依存、Weibull 型の当てはめ）。
- 点源の ξ≈0.4 をより大きい H で確認。
- 窓適用後の尾指数の変化。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\092-source-tail-gpd\src\main.cpp" -o "build\exp092.exe"
& "build\exp092.exe"
```

トップレベル CMakeLists に `exp092` を追加済み。実行時間は約 1 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp072 [../072-volume-source-window/README.md]、Exp077 [../077-hill-tail-index/README.md]、Exp081 [../081-gpd-mle-stability/README.md]、Exp091 [../091-source-tail-validation/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
