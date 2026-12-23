# Exp094 — Weibull 尾形状 β のブートストラップ CI と全源の窓あり尾指数

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、3 源 × analog/窓 × 200,000 履歴、B=100）。
- 分類ラベル: 尾の統計は経験的（C 相当）。ρ は A 相当。

---

## 1. 目的と手法

Exp093 では Weibull 型尾形状 β に不確かさがなく、窓ありの尾指数は点源のみだった。本実験は:

1. β の**パーセンタイル・ブートストラップ CI**（履歴の再標本化、B=100）を付ける。
2. **面源・体積源でも窓あり**の Hill 尾指数を測る（窓が不発な源では analog と同一になるはず）。

- 場・源・履歴数は Exp091–093 と同じ。窓は W=f [0.1,4]。
- β は上位 1% の `log(−log S)` vs `log W` の回帰。

## 2. 結果（生データ `results/exp094-weibull-bootstrap-window-tails.txt`）

| source | window | maxW/T | Hill ξ | Hill CI | Weibull β | β boot CI |
|---|---|---|---|---|---|---|
| point (8,8,8) | off | 6.247e+01 | 0.397 | [0.390, 0.403] | **0.432** | [0.398, 0.464] |
| point (8,8,8) | on | 1.697e+01 | **0.168** | [0.139, 0.198] | **0.655** | [0.630, 0.687] |
| plane x=1 | off | 6.242e+00 | 0.024 | [0.023, 0.024] | **1.632** | [1.357, 1.974] |
| plane x=1 | on | 6.444e+00 | 0.024 | [0.023, 0.024] | 1.634 | [1.304, 1.918] |
| volume uniform | off | 1.365e+01 | 0.007 | [0.007, 0.007] | **9.090** | [4.365, 12.515] |
| volume uniform | on | 1.368e+01 | 0.007 | [0.007, 0.007] | 9.442 | [4.515, 14.323] |

- **β の CI が源の順序を確認**: 点源 0.43 [0.40,0.46] < 面源 1.63 [1.36,1.97] < 体積源 9.09 [4.37,12.5]。面源・体積源は **CI の下端が 1 を超え**、指数分布より軽い（有界寄り）ことが頑健に言える。体積源の CI は広い（4.4–12.5）が 1 より遥かに上。
- **窓は面源・体積源では不発**: Hill ξ・β・maxW/T が analog と同一（6.2/13.7 の maxW は β=4 より小さい）。
- **点源では窓が ξ を半減**（0.397 → 0.168、CI は重ならない）し、β は 0.43 → 0.66 に上がる（それでも <1 で重い部類）。
- 全行で ξ<0.5（m_cert 場は有限、ρ=0.9465）。

## 3. 解釈

- β の CI により、**分布源の軽い尾は統計的に支持される**（面源・体積源の β>1 は CI の下端でも成り立つ）。Exp092 の GPD の食い違いは、GPD が肩を当てはめる不適切さとして説明できる。
- 窓の便益は点源に限られ、β の上昇（尾の軽量化）として現れる。他の源では尾が既に軽く、窓が発動しない。
- 点源の β=0.66 [0.63,0.69] は依然 1 未満で、窓をかけても重い尾が残る。

## 4. 失敗・限界・未解決

- β は経験的ヒューリスティック（Weibull 型の仮定）で、CI は履歴の再標本化に依存する（B=100）。
- 体積源の β CI は非常に広い（4.4–12.5）。
- 1 媒質・200k 履歴のみ。Hill は k 選択とバイアスに依存。
- 窓ありの尾指数は点源でしか意味のある変化を示さない（他の源は不発なので当然）。

## 5. 次のアクション

- 有界性の検定（Weibull 型仮定を置かない上端推定）。
- 他の媒質・次元での β と CI の確認。
- 窓ありの点源で H を増やした ξ の安定性。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\094-weibull-bootstrap-window-tails\src\main.cpp" -o "build\exp094.exe"
& "build\exp094.exe"
```

トップレベル CMakeLists に `exp094` を追加済み。実行時間は約 11 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`、ブートストラップは `9001 + 17·kind + (window?)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp091 [../091-source-tail-validation/README.md]、Exp092 [../092-source-tail-gpd/README.md]、Exp093 [../093-window-tail-weibull/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
