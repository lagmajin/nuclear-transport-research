# Exp091 — 分布源の尾検証（Hill 尾指数と CI）

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、3 源 × 200,000 履歴）。
- 分類ラベル: 尾の統計は経験的（C 相当の推定）。ρ は A 相当。

---

## 1. 目的と手法

Exp072/073 で窓（RR/分割）の便益が源に依存することが分かった（点源 0.758、面源 1.000、体積源 1.034）。本実験は **源ごとの重み分布の尾指数**を Hill 推定量（MSE 代理で k 選択、漸近 95% CI `ξ±1.96ξ/√k`）で測り、窓の便益との対応を確認する。`E[W²] < ∞ ⟺ ξ < 0.5`。

- 場: 3D 16³ xyz 周期、零初期化 Jacobi m_cert=24（ρ=0.9465 で有限、Exp062）。
- 源: 点源 (8,8,8) / 面源（x=1、全 y,z）/ 体積一様（全 4096 ノード）。
- 各源 S=5×H=40,000 = 200,000 履歴。正の重みのみ。

## 2. 結果（生データ `results/exp091-source-tail-validation.txt`）

| source | nodes | positives | k* | ξ | 95% CI | ξ<0.5? |
|---|---|---|---|---|---|---|
| point (8,8,8) | 1 | 200000 | 16634 | **0.397** | [0.390, 0.403] | yes |
| plane x=1 | 256 | 200000 | 19960 | **0.024** | [0.023, 0.024] | yes |
| volume uniform | 4096 | 200000 | 2688 | **0.007** | [0.007, 0.007] | yes |

- 3 源とも **ξ<0.5** で、m_cert=24 の場（ρ=0.9465）が有限であることと整合。
- **点源が最も重い**（ξ=0.397）。面源（0.024）・体積源（0.007）はほぼ尾がない。
- 源によって重み分布の尾が大きく変わる（M2 カーネルは源に依存しないのに）。

## 3. 解釈

- **窓の便益が源に依存する理由を尾指数で説明できる**: 点源は重い尾（ξ≈0.4、maxW/T=60.5）なので分割が効く。面源・体積源は尾が軽く（ξ≈0.01–0.02、maxW/T=2.7/9.3）、窓がやることがない。
- これは Exp072（点源 0.758 / 面源 1.000 / 体積源 1.034）と順序まで一致する。
- 停止則の m_cert と ρ は源に依存しないが、分散・裾は源に依存する。実運用では源の形も考慮する必要がある。

## 4. 失敗・限界・未解決

- Hill 推定は k 選択に依存し、バイアスを持つ（CI はバイアスを含まない）。ξ≈0.02 のような極小値は「尾がない」ことの確認で、CI は狭すぎる可能性がある。
- 200k 履歴・1 媒質のみ。
- GPD による確認はしていない。

## 5. 次のアクション

- GPD-MLE での尾指数の確認（点源の ξ≈0.4 は GPD と比較済み: Exp081 の 2D と同様の注意）。
- 他の媒質・次元での源依存性。
- 源の形を考慮した窓の有効化（ξ の推定は H 依存のため、実用には maxW などの簡易指標との組み合わせが必要）。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\091-source-tail-validation\src\main.cpp" -o "build\exp091.exe"
& "build\exp091.exe"
```

トップレベル CMakeLists に `exp091` を追加済み。実行時間は 1 秒未満。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp072 [../072-volume-source-window/README.md]、Exp073 [../073-source-sweep-window/README.md]、Exp077 [../077-hill-tail-index/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
