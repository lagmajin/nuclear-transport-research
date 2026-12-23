# Exp115 — 2D の有限性証明はビン離散化の産物か（nb=4..32）

- 日付: 2026-12-24
- 状態: 完了（2D 4×4、m=4、nb=4/8/16/32 = 64..512 状態、MC は 500k 履歴）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側上界）。

---

## 1. 目的と手法

Exp114 では 2D の m=4 で analog ρ=1.1293 に対し ρ_window が 0.726（nb=4）/0.682（nb=8）と証明された。しかし nb が小さいため、この証明がビン離散化の産物である可能性を排除できない。本実験は nb=16/32 まで増やして ρ_window<1 を再確認する。

- 2D 4×4 格子、m=4（m_pos）、窓 [0.1,4]。
- ρ は analog（nb=1、窓なし）と窓ありの両方を Collatz 両側上界で証明。
- 稠密解 u（クロス項なし）と MC の `ΣW²`・`(ΣW)²` も記録。

## 2. 結果（生データ `results/exp115-tiny-2d-fine-bins.txt`）

T_ref=4.78967e-02。

| m | nb | D | ρ analog | ρ window [lo, hi] | <1? | u dense/T² | MC ΣW²/T² | MC (ΣW)²/T² |
|---|---|---|---|---|---|---|---|---|
| 4 | 4 | 64 | 1.1293 | [0.7256, 0.7256] | yes | 0.9898 | 0.9586 | 2.4532 |
| 4 | 8 | 128 | 1.1293 | [0.6818, 0.6818] | yes | 0.8719 | 0.9586 | 2.4532 |
| 4 | 16 | 256 | 1.1293 | [0.6848, 0.6848] | yes | 1.1160 | 0.9586 | 2.4532 |
| 4 | 32 | 512 | 1.1293 | [0.6659, 0.6659] | yes | 0.9550 | 0.9586 | 2.4532 |

- **ρ_window は nb=4..32 で 0.666–0.726 と安定し、全て Collatz 証明された <1**。analog は 1.1293。**ビン離散化の産物ではない**。
- 稠密解 u は nb=32 で 0.9550 と MC の `ΣW²`（0.9586）に 0.4% で一致（nb=16 は 1.116 と非単調だが、nb の粗い領域）。
- 完全な二次モーメント `E[(ΣW)²]` は 2.4532 でクロス項支配（Exp112 のブロック項目）。

## 3. 解釈

- 2D の有限性証明は離散化に頑健: analog が発散する場（ρ=1.1293>1）で窓ありは 8 倍のビン数変化に対しても ρ<1 を保つ。
- ビン離散化は「値 u」にはまだ影響するが（nb 依存）、「有限性 ρ<1」の判定には影響しない。
- 完全な二次モーメントの値だけがクロス項の未解決に依存する。

## 4. 失敗・限界・未解決

- **クロス項込みの値は未解決**（Exp112）。
- u は nb で非単調（0.99/0.87/1.12/0.96）に揺れ、収束は遅い。
- 4×4・m=4 のみ。MC は 500k。

## 5. 次のアクション

- クロス項の再導出（ブロックの再開時）。
- 事前漸近の尾モデルの比較。
- 分布源・周期境界との組合せ。
- より大きい 2D 格子での ρ の確認。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\115-tiny-2d-fine-bins\src\main.cpp" -o "build\exp115.exe"
& "build\exp115.exe"
```

トップレベル CMakeLists に `exp115` を追加済み。実行時間は 1 秒未満。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp085 [../085-windowed-kernel-spectrum/README.md]、Exp112 [../112-cross-reference-100m/README.md]、Exp114 [../114-tiny-2d-analog/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
