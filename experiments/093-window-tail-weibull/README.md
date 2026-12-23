# Exp093 — 窓適用時の尾指数と Weibull 型の有界尾推定

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、4 行 × 200,000 履歴）。
- 分類ラベル: 尾の統計は経験的（C 相当）。ρ は A 相当。

---

## 1. 目的と手法

Exp092 では GPD が面源・体積源の軽い尾を確認できなかった。本実験は:

1. **窓（RR/分割、W=f [0.1,4]）を有効にしたときの尾指数**を点源で測り、Exp091 の analog ξ=0.397 と比較する。
2. **有界・軽い尾の推定**として、Weibull 型の尾 `P(W>t)~exp(−c t^β)` の形状 β を上位 1% の回帰（`log(−log S)` vs `log W`）で推定する。β>1 は指数より軽い（有界寄り）尾の目安、べき乗則では β→0。

- 場・源・履歴数は Exp091/092 と同じ（3D 周期、m_cert=24、S=5×H=40k）。
- Hill ξ（MSE 代理の k 選択、CI 付き）と k=2000 での Hill 値（GPD 閾値の類似量）、maxW/T、q99.9/T も記録。

## 2. 結果（生データ `results/exp093-window-tail-weibull.txt`）

| source | window | maxW/T | q99.9/T | Hill ξ | 95% CI | Hill@k=2000 | Weibull β |
|---|---|---|---|---|---|---|---|
| point (8,8,8) | off | 6.247e+01 | 9.265 | **0.397** | [0.390, 0.403] | 0.377 | **0.432** |
| point (8,8,8) | on | 1.697e+01 | 7.434 | **0.168** | [0.139, 0.198] | 0.283 | **0.655** |
| plane x=1 | off | 6.242e+00 | 1.639 | 0.024 | [0.023, 0.024] | 0.060 | **1.632** |
| volume uniform | off | 1.365e+01 | 8.271 | 0.007 | [0.007, 0.007] | 0.007 | **9.090** |

- **窓は点源の尾指数を半減させる**: Hill ξ 0.397 → **0.168**（CI は重ならない）、maxW/T 62.5 → **17.0**。どちらも 0.5 未満で、窓が裾の重さ自体を下げることが確認された。
- **Weibull β が源の性質を分ける**: 点源は 0.43（べき乗則寄り）、面源 1.63、体積源 9.09（指数より軽い/有界寄り）。Hill の順序（点源 ≫ 面源 > 体積源）と整合する。
- 体積源は maxW/T=13.7 と面源（6.2）より大きいのに β は 9.09 と非常に軽い（最大値が外れ値でも尾全体は軽い）。
- k=2000 の Hill は面源で 0.060 と軽いが、Exp092 の GPD-MLE は同じ閾値で 0.421 だった。GPD は肩を当てはめて形状を膨らませるためで、この点でも GPD の軽い尾への不適切さが確認できる。

## 3. 解釈

- **窓は重い尾を実際に軽くする**（ξ 0.40 → 0.17）。有限性（ρ<1、Exp085–089）と合わせて、窓は裾の形状にも効果があることが分かった。
- 分布源の軽い尾は Weibull β>1 で支持される（Hill の ξ≈0 と整合）。GPD/Hill の低 k 推定は有界に近い尾では不適切で、β の方が安定な診断。
- すべての行で ξ<0.5 であり、m_cert=24 の場が有限（ρ=0.9465）であることと矛盾しない。

## 4. 失敗・限界・未解決

- Weibull β は経験的なヒューリスティックで、CI はない。
- 窓ありの測定は点源のみ（面源・体積源は analog のみ）。
- 200k 履歴・1 媒質のみ。Hill は k 選択とバイアスに依存する。
- 点源の窓あり ξ=0.168 も 0.5 未満だが、窓付き推定量の真の尾指数の理論的裏付けはない。

## 5. 次のアクション

- Weibull β の不確かさ（ブートストラップ）と他の尾の形状（有界性検定）。
- 窓ありの面源・体積源の尾指数。
- 他の媒質・次元での確認。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\093-window-tail-weibull\src\main.cpp" -o "build\exp093.exe"
& "build\exp093.exe"
```

トップレベル CMakeLists に `exp093` を追加済み。実行時間は約 1 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp072 [../072-volume-source-window/README.md]、Exp077 [../077-hill-tail-index/README.md]、Exp091 [../091-source-tail-validation/README.md]、Exp092 [../092-source-tail-gpd/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
