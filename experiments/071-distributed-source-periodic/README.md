# Exp071 — 分布源（x=1 面）を xyz 周期 3D 媒質で検証

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期 A、点源 vs 面源、S=5×H=10,000/源）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式）。方向バイアス推定量は **B（不偏推定）**。

---

## 1. 目的と手法

Exp070 までで証明付き走査則を周期媒質に適用した。本実験は **分布源**を xyz 周期 3D 媒質に組み合わせ、(i) m_cert が源に依存しないこと、(ii) 停止場の MC が源平均の理論分散 `E_src[u]−T_src²` と一致することを検証する。

- 媒質: 3D 16³ xyz 周期、バリア x=10、b=0.15（Exp061/062/070 と同じ）。
- 源: 点源 (8,8,8) と面源（x=1、全 y,z の 256 ノード一様）。
- 停止: 証明付き則（delay 1.25×、間隔 ×1.25、probe 40、`ρHigh≤0.95`）で m_cert を決定し、accept 後に ρ を 1% ギャップまで締める。
- 理論分散: `u=(I−M2)^{-1}rhs` を密解し、`var_th = E_src[u] − T_src²`（T は厳密随伴の密解）。
- MC: 各履歴で源を一様に選び、S=5×H=10k。

## 2. 結果（生データ `results/exp071-distributed-source-periodic.txt`）

- m_pos=9、**m_cert=24**（証明区間 [0.9417, 0.9499]、締め 1 反復、走査 178 反復）で Exp070 と一致。

| source | nodes | T_src | var_th | mean/T_src | sd_MC | sd/sd_th | z | maxW/T_src |
|---|---|---|---|---|---|---|---|---|
| point (8,8,8) | 1 | 9.9488e-04 | 8.2265e-07 | 0.9995 | 8.645e-04 | 0.953 | −0.13 | 6.05e+01 |
| plane x=1 (all y,z) | 256 | 1.4821e-01 | 1.9299e-03 | 0.9996 | 4.378e-02 | 0.997 | −0.30 | 2.69e+00 |

- **m_cert は源に依存しない**（M2 カーネルは場 f のみで決まる）。
- 面源では T_src が 0.148 と大きい（周期により x=1 は −x で x=gx に隣接し、検出面まで 2 歩のため）。そのぶん重みの広がりが小さく、maxW/T_src は 2.69（点源 60.5）。
- **両源とも MC は理論分散と一致**: sd 比 0.953 / 0.997、|z|≤0.30。
- var_th は面源の方が大きい（1.93e-03 vs 8.23e-07）が、これは T_src が大きく相対分散は小さいという性質。

## 3. 解釈

- 停止則の m_cert と ρ の証明は源分布に依存せず、分布源でも停止場の分散が理論と一致した（B の確認）。
- 面源は x 周期により検出面の近くに置かれるため、点源より「易しい」問題になっている（T_src 大・maxW 小）。より内側の分布源（体積一様など）では別の裾特性になり得る。
- maxW は重い裾の統計量で、RNG 列が少し違うだけで大きく変わる（同一場・同 H でも過去実験では 153、本実験は 60.5）。maxW の絶対値の比較には注意が必要。

## 4. 失敗・限界・未解決

- 面源は x=1 の 1 種類のみ。内部・体積一様の分布源は未検証。
- 50k 履歴の sd と maxW は重い裾のため不確かさが大きい。
- 3D 16³ A のみ。
- 窓（RR/分割）とは組み合わせていない。

## 5. 次のアクション

- 内部・体積一様の分布源での検証。
- 窓（β 適応）との組み合わせ。
- 他の媒質・次元での汎用性確認。
- maxW の H 依存（事前検出）の再検証。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\071-distributed-source-periodic\src\main.cpp" -o "build\exp071.exe"
& "build\exp071.exe"
```

トップレベル CMakeLists に `exp071` を追加済み。実行時間は約 8 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp058 [../058-distributed-source-absorption/README.md]、Exp061 [../061-periodic-2d3d/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp070 [../070-end-to-end-3d/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
