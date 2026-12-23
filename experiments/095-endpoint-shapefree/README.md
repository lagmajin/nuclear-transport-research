# Exp095 — Weibull 仮定を置かない有界尾チェックと点源窓の H×4 再測定

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、4 行 × H=40k/160k、S=5）。
- 分類ラベル: 尾の統計は経験的（C 相当）。ρ は A 相当。

---

## 1. 目的と手法

Exp094 の Weibull β は Weibull 型の尾を仮定しており、体積源の CI は 4.4–12.5 と広かった。本実験は **Weibull を仮定しない** 2 つの診断を行う。

1. **上端の安定性**: maxW を H=40k と 160k で比較する。有界なら安定し、重い尾なら伸び続ける。
2. **尾の族の当てはまり比較（shape-free）**: 上位 1% について
   - Weibull 型: `log(−log S)` vs `log W`
   - Pareto 型: `log S` vs `log W`
   の線形回帰の R² を比べ、どちらの族が良いかを決める（特定の形状を仮定しない）。

点源の窓ありは Exp094 の H×4 再測定として ξ の安定性も見る。

## 2. 結果（生データ `results/exp095-endpoint-shapefree.txt`）

| source | window | H | maxW | Hill ξ | Weibull R² | Pareto R² |
|---|---|---|---|---|---|---|
| point | off | 40k | 6.213e-02 | 0.397 | 0.983 | **0.998** |
| point | off | 160k | 1.372e-01 | 0.394 | 0.987 | **0.999** |
| point | on | 40k | 1.687e-02 | 0.168 | **0.999** | 0.979 |
| point | on | 160k | 2.623e-02 | **0.157** | **1.000** | 0.981 |
| plane x=1 | off | 40k | 9.256e-01 | 0.024 | 0.822 | **0.899** |
| plane x=1 | off | 160k | 1.226e+00 | 0.026 | 0.827 | **0.906** |
| volume | off | 40k | 7.482e-01 | 0.007 | 0.587 | **0.695** |
| volume | off | 160k | 2.356e+00 | 0.007 | 0.434 | **0.543** |

- **上端は安定しない**: maxW は全行で H とともに増加（点源 0.062→0.137、窓あり 0.017→0.026、面源 0.93→1.23、体積源 0.75→2.36）。**有界尾の仮説は支持されない**。
- **尾の族は Pareto が優勢**: 点源 analog・面源・体積源は Pareto の R² が Weibull より高い。Weibull が勝つのは**窓ありの点源のみ**（0.999–1.000 vs 0.979–0.981）。
- **窓あり点源の ξ は H×4 でも安定**: 0.168 → **0.157**（Exp094 の再現）。
- 体積源の R² は H とともに悪化（0.587→0.434）し、どちらの族も良く当てはまらない。

## 3. 解釈

- **分布源の軽い尾は「有界」ではなく「ξ の極めて小さい Pareto 型」**と解釈するのが妥当: 上端は伸び続け、Pareto の当てはまりが Weibull より良い。Exp094 の Weibull β>1 は局所的な曲率の記述で、有界性の証拠ではない。
- 窓は点源の尾を Weibull 型（より軽い族）に変える（R² が Weibull 優位に反転）。ξ も半減し、H で安定。
- 体積源は H とともに当てはまりが悪化し、単純な尾族では記述できない（有限の上端があるかは未確定）。

## 4. 失敗・限界・未解決

- **上端の安定性はどの源でも確認できず、有界性は未確定**。
- R² による族の比較は弱い基準（log-log 上の当てはまりのみ）。尤度比検定は未実装。
- 1 媒質・2 つの H のみ。maxW は重い尾のため H 依存が強い。
- 体積源はどちらの族にも当てはまらない。

## 5. 次のアクション

- 上端推定量の CI 付き実装（Hall 型など）と有界性検定。
- Weibull vs Pareto の尤度比検定。
- 他の媒質・次元での確認。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\095-endpoint-shapefree\src\main.cpp" -o "build\exp095.exe"
& "build\exp095.exe"
```

トップレベル CMakeLists に `exp095` を追加済み。実行時間は約 5 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp077 [../077-hill-tail-index/README.md]、Exp091 [../091-source-tail-validation/README.md]、Exp093 [../093-window-tail-weibull/README.md]、Exp094 [../094-weibull-bootstrap-window-tails/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
