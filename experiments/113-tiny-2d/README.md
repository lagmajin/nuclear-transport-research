# Exp113 — 極小 2D ケースでの二次モーメント作用素の検証

- 日付: 2026-12-24
- 状態: 完了（2D 4×4 ノード × nb=4/8 = 64/128 状態、m=4/6/8、MC は 500k 履歴）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側上界）。RR/分割は平均保存。

---

## 1. 目的と手法

Exp108–110 では 1D の極小モデルで作用素の線形部分を検証した。本実験は同じ検証を **2D 4×4 格子**（左/y 面吸収、x=gx の脱出は検出、バリア x=3）に拡張する。

- 状態: `(ノード, w')`、nb=4/8 ビン、窓 [0.1,4]。N=16 ノードなので D=64/128。
- ρ: Collatz 両側上界 `[lo, hi]`（`hi<1` で有限性を証明）。
- 稠密解 `u=(I−A)^{-1}rhs`（クロス項なし）。
- MC: `E[ΣW_i²]`（クロス項なし作用素の参照）と `E[(ΣW_i)²]`（完全な二次モーメント）を 500k 履歴で測定。

## 2. 結果（生データ `results/exp113-tiny-2d.txt`）

T_ref=4.78967e-02。

| m | nb | D | ρ window [lo, hi] | <1? | u dense/T² | MC ΣW²/T² | MC (ΣW)²/T² |
|---|---|---|---|---|---|---|---|
| 4 | 4 | 64 | [0.7256, 0.7256] | yes | 0.9898 | 0.9586 | 2.4532 |
| 4 | 8 | 128 | [0.6818, 0.6818] | yes | 0.8719 | 0.9586 | 2.4532 |
| 6 | 4 | 64 | [0.7563, 0.7563] | yes | 1.1029 | 1.0572 | 1.0994 |
| 6 | 8 | 128 | [0.7563, 0.7563] | yes | 1.1029 | 1.0572 | 1.0994 |
| 8 | 4 | 64 | [0.6976, 0.6976] | yes | 1.0144 | 1.0143 | 1.0144 |
| 8 | 8 | 128 | [0.6976, 0.6976] | yes | 1.0144 | 1.0143 | 1.0144 |

- **ρ_window<1 が全ケースで Collatz 証明された**（0.68–0.76）。
- **クロス項なし作用素は MC の `E[ΣW²]` と一致**: m=8 で 1.0144 vs 1.0143（0.01%）、m=6 で 1.103 vs 1.057（4%）、m=4 で 0.87–0.99 vs 0.959（最大 9%、nb=8 が粗い）。
- **完全な二次モーメント `E[(ΣW)²]` は m=4 で 2.45** と `ΣW²` の 0.96 を大きく上回る（クロス項が支配的）。m=8 では窓が不発で両者一致（1.014）。
- 参考: analog の ρ は本実行では計算していない。

## 3. 解釈

- 2D でも作用素の線形部分は MC の `ΣW²` と（nb の粗さの範囲で）一致し、ρ<1 が証明された。1D の結論が 2D に拡張された。
- 完全な二次モーメントとの差は分割クロス項で、Exp112 でブロックされた項目のまま。m=4（m_pos）で特に大きい。
- 窓ありでも ρ<1 なので、この極小 2D ケースの二次モーメントは有限。

## 4. 失敗・限界・未解決

- **クロス項込みの値は未解決**（Exp112 のブロック）。
- 2D 4×4・nb≤8 のみ。MC は 500k。
- analog ρ の比較は未実施（窓の有限化効果を「analog が発散する場」で示すには必要）。

## 5. 次のアクション

- analog ρ>1 の 2D 場での再検証（窓の有限化効果）。
- クロス項の再導出（ブロックの再開時）。
- 事前漸近の尾モデルの比較。
- 分布源・周期境界との組合せ。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\113-tiny-2d\src\main.cpp" -o "build\exp113.exe"
& "build\exp113.exe"
```

トップレベル CMakeLists に `exp113` を追加済み。実行時間は 1 秒未満。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp085 [../085-windowed-kernel-spectrum/README.md]、Exp110 [../110-tiny-fine-bins/README.md]、Exp112 [../112-cross-reference-100m/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
