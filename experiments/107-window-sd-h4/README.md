# Exp107 — 窓あり sd 比の H×4 検証（24×12×12 完全周期）

- 日付: 2026-12-24
- 状態: 完了（3D 24×12×12 完全周期、点源・面源 × analog/窓 × H=10k/40k の入れ子、S=5）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**。方向バイアス推定量は **B（不偏推定）**。RR/分割は平均保存。

---

## 1. 目的と手法

Exp106 では窓ありの sd 比が 0.815 で、H=10k の標本誤差かどうか不明だった。本実験は同じ 24×12×12 完全周期ボックスで **H を 40k（×4、入れ子）**に増やし、窓あり sd/sd_th が動くかを確認する。

- 理論 sd は analog の M2 から求めた sd_th（密解）。
- 点源 (12,6,6) と面源（x=1）で analog/窓を比較。
- Hill ξ も記録。

## 2. 結果（生データ `results/exp107-window-sd-h4.txt`）

m_pos=13、m_cert=35（[0.9315, 0.9408]）。

| source | variant | H | mean/T_src | sd/sd_th | z | Hill ξ | maxW/T_src |
|---|---|---|---|---|---|---|---|
| point | analog | 10k | 0.9989 | 0.913 | −0.324 | 0.384 | 35.3 |
| point | analog | 40k | 0.9997 | 0.938 | −0.193 | 0.382 | 53.4 |
| point | window | 10k | 0.9978 | **0.815** | −0.729 | 0.320 | 12.4 |
| point | window | 40k | 1.0009 | **0.813** | 0.589 | 0.221 | 16.8 |
| plane | analog | 10k/40k | 1.0002/1.0001 | 1.000/1.001 | 0.19/0.21 | 0.003 | 1.58/1.77 |
| plane | window | 10k/40k | 1.0002/1.0001 | 1.000/1.001 | 0.19/0.21 | 0.003 | 1.58/1.77 |

- **窓あり sd 比は 0.815 → 0.813 で H 不変**。したがって H=10k の偶然ではなく、**窓付き推定量の分散が analog の理論分散の約 0.66 倍（0.813²）である**ことを示す。
- **これは「失敗」ではなく窓の効果そのもの**: sd_th は analog の M2 から出した参照値で、窓は推定量の分散を意図的に下げる。窓ありの比 <1 は分散低減の度合いを表す。
- analog の sd 比は 0.913 → 0.938 で、重い裾による標本分散の過小評価が H とともに緩やかに改善する方向（Exp099 と同様の遅さ）。
- 面源は窓が不発で、sd 比は 1.000（理論と一致）。
- Hill ξ（点源・窓）は 0.320 → 0.221 とまだ H 依存で未収束（Exp099 の Hill の遅い収束と同じ）。

## 3. 解釈

- Exp106 の「窓あり sd 比 0.815 が未解決」は、**H を 4 倍にしても変わらない安定な分散低減率**として説明できた（サンプルサイズの産物ではない）。
- 窓付き推定量の分散は analog の 0.66 倍で、平均は保存される（mean/T_src ≈ 1.00、|z|≤0.73）。窓の設計意図（重い裾の分散低減）と整合する。
- analog の 0.93 は依然として過小評価で、真に収束するには大 H が必要。
- 尾指数は窓で下がる方向（0.384 → 0.22–0.32）だが、Hill の収束は遅い。

## 4. 失敗・限界・未解決

- 窓付きカーネルの**真の**二次モーメント（分散）は未解析で、0.66 倍という値は MC の推定（sd 比の安定性から）。
- Hill ξ は未収束（H 依存）。
- 1 ボックス（24×12×12）・2 源のみ。窓の重要度場は f 固定。
- クロス項を含む作用素解析はブロックのまま（be58b68）。

## 5. 次のアクション

- 別形状での窓あり sd 比の確認。
- 窓付きカーネルの二次モーメントを小モデルで厳密に求める（密固有値）。
- 事前漸近の尾モデルの比較。
- 分布源 + 完全周期 + 窓の組合せ。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\107-window-sd-h4\src\main.cpp" -o "build\exp107.exe"
& "build\exp107.exe"
```

トップレベル CMakeLists に `exp107` を追加済み。実行時間は約 21 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp085 [../085-windowed-kernel-spectrum/README.md]、Exp090 [../090-operator-gap-diagnosis/README.md]、Exp105 [../105-window-periodic/README.md]、Exp106 [../106-window-periodic-noncubic/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
