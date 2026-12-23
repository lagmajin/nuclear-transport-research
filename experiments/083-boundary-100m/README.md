# Exp083 — m=49 境界場の尾の測定（H=100,000,000）

- 日付: 2026-12-24
- 状態: 完了（2D 32×32、m=49、S=5×20M=100M 履歴、ストリーミング top-K ヒープ）。
- 分類ラベル: 尾の統計は経験的。**ρ の判定は A 相当の厳密計算**（m=49 は ρ=1.205 で真の分散無限、Exp041/046）。

---

## 1. 目的と手法

Exp082 では H=10M で GPD の ξ=0.446、CI [0.383,0.510] と 0.5 を跨ぎ「undecided」だった。本実験は **H=100M（Exp081 の 500 倍）**まで増やして ξ が 0.5 を越えるかを確認する。

- 場: 2D 32×32 の m=49。正の重みのみ。
- メモリ対策: 全重みを保持せず、**上位 K=1,000,001 個の min-heap** とカウント・和だけを保持するストリーミング実装（O(K) メモリ）。
- スナップショットは seed 完了後（20M/40M/60M/80M/100M）に取得。
- 指標: Hill（k=1%）、GPD の MLE（k=2000）と漸近 CI、maxW/mean、q99.9/mean。
- `E[W²] < ∞ ⟺ ξ < 0.5`。

## 2. 結果（生データ `results/exp083-boundary-100m.txt`）

| H | Hill (1%) | GPD ξ (k=2000) | 95% CI | maxW/mean | q99.9/mean | GPD 判定 |
|---|---|---|---|---|---|---|
| 20M | 0.309 | 0.483 | [0.418, 0.548] | 3.344e+02 | 14.77 | undecided |
| 40M | 0.309 | 0.453 | [0.389, 0.516] | 3.343e+02 | 19.55 | undecided |
| 60M | 0.309 | 0.408 | [0.347, 0.470] | 3.344e+02 | 23.48 | finite |
| 80M | 0.309 | 0.428 | [0.365, 0.490] | 3.541e+02 | 26.14 | finite |
| **100M** | 0.309 | **0.438** | **[0.375, 0.501]** | 4.718e+02 | 28.37 | **undecided** |

- **100M でも 0.5 を確定できない**: ξ=0.438、CI 上端 0.501（判定 undecided）。
- **ξ は H とともに単調増加しない**: 0.483 → 0.453 → 0.408 → 0.428 → 0.438 と 0.44 前後で揺れる。Exp082 の 10M（0.446）と同程度で、H を 10 倍にしても改善しない。
- **Hill（k=1%）は全 H で 0.309 の完全な平坦**。
- maxW/mean は 334 → 472 と緩やかに伸び、q99.9/mean は 14.8 → 28.4 と着実に伸びる（重い尾の存在を示す）。

## 3. 解釈

- H=100M（500 倍）でも GPD の ξ は 0.44 前後で停滞し、CI が 0.5 に触れるだけ。**サンプルサイズを増やす経路は実用的でない**（次の桁は 1B 履歴 = 約 20 分）。
- 一方 maxW と q99.9 は伸び続け、尾が重いこと自体は明確。真の ξ は 0.5 を超える（ρ>1 より）が、その漸近領域は 100M 標本でも現れない。
- Hill の完全な平坦（0.309）は、固定割合 k では尾の出現に鈍感であることを再確認。
- **発散の厳密判定は ρ(M2) の証明で行う**という結論が、500 倍の H でも変わらない。

## 4. 失敗・限界・未解決

- **ξ は 100M でも 0.5 を越えず、H を増やしても単調に改善しない（負の結果）**。
- 途中スナップショットは seed 完了後なので Exp082 の 10M（2M/seed × 5）とは標本構成が異なる。
- 2D 32×32 の 1 場のみ。トップ K ヒープ実装のため Hill の k は K に制限される（100M でちょうど k=1M）。
- 漸近 CI は閾値選択の不確かさを含まない。

## 5. 次のアクション

- 尾の質量の外挿（GPD を超えて 1/F の形を仮定する等）や、重みの生成過程に基づく解析的な尾の評価。
- 窓付きカーネルの二次モーメント作用素の解析。
- β の適応化・y 周期の境界条件。
- 分布源・多次元形状での尾の検証。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\083-boundary-100m\src\main.cpp" -o "build\exp083.exe"
& "build\exp083.exe"
```

トップレベル CMakeLists に `exp083` を追加済み。実行時間は約 126 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp046 [../046-integrated-stopping-rule/README.md]、Exp078 [../078-hill-ci-2d/README.md]、Exp080 [../080-gpd-tail-fit/README.md]、Exp081 [../081-gpd-mle-stability/README.md]、Exp082 [../082-boundary-large-h/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
