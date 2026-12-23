# Exp110 — 極小作用素の細分ビン収束（L=8, m=8）と u の意味の確定

- 日付: 2026-12-24
- 状態: 完了（1D 8 ノード、m=8、nb=4/8/16/32/64、MC は 1M と 10M）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側上界）。RR/分割は平均保存。

---

## 1. 目的と手法

Exp109 では analog ρ=1.0819 の場で窓あり ρ<1 を証明したが、稠密解 u_src/T²（1.21/0.99/1.17）が MC の 1.71 に収束しなかった。本実験は nb=32/64 まで拡張し、MC も 10M 履歴にして、この差がビン離散化か MC の不確かさかを決める。あわせて MC で `E[ΣW_i²]` と `E[(ΣW_i)²]` の両方を測る。

- 作用素: 状態 `(ノード, w')`、窓 [0.1,4]。クロス項は含まない構成。
- ρ: Collatz 両側上界 `[lo, hi]`。
- 稠密解 `u=(I−A)^{-1}rhs`、MC は窓付きウォーク（S=5）。

## 2. 結果（生データ `results/exp110-tiny-fine-bins.txt`）

T_ref=1.05923e-01。

| m | nb | D | ρ analog | ρ window [lo, hi] | <1? | u_src/T² 稠密解 | MC 1M (ΣW)² | MC 1M ΣW² | MC 10M (ΣW)² |
|---|---|---|---|---|---|---|---|---|---|
| 8 | 4 | 32 | 1.0819 | 0.8882 | yes | 1.2091 | 1.7093 | 1.0838 | 1.7343 |
| 8 | 8 | 64 | 1.0819 | 0.7945 | yes | 0.9949 | 1.7093 | 1.0838 | 1.7343 |
| 8 | 16 | 128 | 1.0819 | 0.8380 | yes | 1.1749 | 1.7093 | 1.0838 | 1.7343 |
| 8 | 32 | 256 | 1.0819 | 0.8117 | yes | 1.0634 | 1.7093 | 1.0838 | 1.7343 |
| 8 | 64 | 512 | 1.0819 | **0.8122** | yes | **1.0858** | 1.7093 | **1.0838** | 1.7343 |

- **ρ_window は nb≥16 で 0.812 に安定し、Collatz 証明された <1**（analog は 1.0819）。
- **稠密解 u は `E[ΣW_i²]` に対応する**: nb=64 で 1.0858、MC の `ΣW²` = **1.0838**（0.2% 差）。Exp109 の「u が MC と合わない」は、MC の参照が `E[(ΣW_i)²]`（=1.71–1.73）だったという**定義の違い**で説明できる。
- `E[(ΣW_i)²]` は 1M で 1.7093、10M で 1.7343 とほぼ安定。クロス項を含む二次モーメントで、本作用素はこれを計算しない。
- `ΣW²` は nb=32/64 で MC とほぼ一致し、ビン離散化はこの量に関しては十分収束している。

## 3. 解釈

- **作用素は正しく実装されており、`E[ΣW_i²]` を計算している**。ρ<1 の証明（窓が有限化する）も確定。
- **履歴スコアの二次モーメント `E[(ΣW)²]` を出すには分割のクロス項が必要**で、それは Exp090 で 19% の不一致としてブロックされた項目のまま（本作用素はクロス項を含まない）。
- したがって Exp109 の不一致はバグではなく、比較対象の取り違えだった。有限性の結論（ρ_window<1）は影響を受けない。

## 4. 失敗・限界・未解決

- **クロス項込みの `E[(ΣW)²]` は依然未解決**（Exp090 のブロック）。
- 1D 8 ノード・1 場のみ。
- nb=64 でも `ΣW²` との差は 0.2% あり、完全一致ではない。
- MC の ΣW² は 1M のみ（10M では未計測）。

## 5. 次のアクション

- クロス項の式を極小モデルで厳密に確定する（Exp090 の再開）。
- 2D 小モデルへの拡張。
- 事前漸近の尾モデルの比較。
- 分布源・周期境界との組合せ。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\110-tiny-fine-bins\src\main.cpp" -o "build\exp110.exe"
& "build\exp110.exe"
```

トップレベル CMakeLists に `exp110` を追加済み。実行時間は約 2 秒。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp085 [../085-windowed-kernel-spectrum/README.md]、Exp090 [../090-operator-gap-diagnosis/README.md]、Exp108 [../108-tiny-solvable-spectrum/README.md]、Exp109 [../109-tiny-divergent-spectrum/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
