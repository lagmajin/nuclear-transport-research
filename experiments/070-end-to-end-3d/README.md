# Exp070 — end-to-end: 3D 周期停止場での複合有効化判定

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期 config A、S=5×H=10,000 の MC を 3 方策で）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式）。方向バイアス推定量は **B（不偏推定）**。RR/分割は平均保存。

---

## 1. 目的と手法

Exp069 では 2D で複合判定が activate するものの窓が不発（maxW/T=1.18–2.03）だった。本実験は、窓の便益が実測されている **3D 16³ xyz 周期の停止場（m_cert=24、maxW/T_ref=153）**で、証明付き走査 + 複合判定（`ρLow>0.90 かつ m_cert≥1.25·m_pos`）を end-to-end で走らせ、never / always / criterion の var×cost を比較する。

- 証明付き則（3D 方策）: delay 1.25×、間隔 ×1.25、probe 40（直前上界 <1.20）、accept 条件 `ρHigh≤0.95`。
- accept 後に ρ の両側上界を 1% ギャップまで締めて判定。
- 窓: W=f [0.1,4]（`pred=w·f(pos)/f(src)`、β=4、α=0.1）。

## 2. 結果（生データ `results/exp070-end-to-end-3d.txt`）

| m_pos | m_cert | 締めた区間 | 締めコスト | 走査コスト | activate |
|---|---|---|---|---|---|
| 9 | 24 | [0.9417, 0.9499] | 1 | 178 | **yes** |

| policy | mean/T_ref | maxW/T_ref | 平均コスト | var×cost | regret | never 比 |
|---|---|---|---|---|---|---|
| never（analog） | 1.0000 | 1.528e+02 | 27.4 | 3.2e-05 | 1.983 | 1.000 |
| always（窓） | 0.9919 | 1.419e+01 | 33.1 | 1.6e-05 | 1.000 | **1.983** |
| criterion | 0.9919 | 1.419e+01 | 33.1 | 1.6e-05 | 1.000 | **1.983** |

- **判定は activate**: 締めた ρ は [0.9417, 0.9499] で 0.90 超、m_cert=24 ≥ 1.25·9=11.25。締めコストは 1 反復（accept 時点で既に 1% ギャップ）。
- **criterion は always と同じで、never に対し var×cost 1.98 倍の改善**。maxW/T_ref は 152.8 → 14.2。
- 窓のコストは履歴あたり 27.4 → 33.1（+21%）だが、分散の低下が上回る。
- mean/T_ref は 1.0000 / 0.9919 で、平均保存と整合（50k の範囲）。

## 3. 解釈

- Exp068 の判定（`ρ>0.90 かつ m≥1.25·m_pos`）は、**窓が実際に効く重い裾の場では正しく有効化し、便益を回収する**（1.98 倍）。
- Exp069（2D、maxW≈1.4）では同じ判定が activate しても窓は不発で regret 1.000。両者を合わせると、判定は「安全（regret は 1 を下回らない）」で、便益は裾が重いときに限られる。
- 締めコストは accept 時の区間が既に狭ければ微小（1 反復）。Exp069 では 400–900 反復だった。`ρHigh>0.90` の上限のみの判定でも同じ結論になる。

## 4. 失敗・限界・未解決

- 1 ケースのみ（3D 16³ xyz 周期 A）。50k 履歴の var×cost は重い裾のため不確かさが大きい（1.98 倍も ±20% 程度は揺れ得る）。
- 窓のパラメータ（[0.1,4]）は固定で、適応化は未検証。
- 分布源 + 周期境界は未検証。
- 締めコストは場に依存（今回は 1、2D は 400–900）。

## 5. 次のアクション

- 分布源 + 周期境界。
- 窓パラメータ β を停止場の maxW/T に応じて適応化。
- 他の媒質・次元での判定の汎用性確認。
- 重い裾の事前検出（maxW の H 依存）。
- PR #3 はマージ済み（7aaddf3）で、PR #3 関連の残タスクはない。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\070-end-to-end-3d\src\main.cpp" -o "build\exp070.exe"
& "build\exp070.exe"
```

トップレベル CMakeLists に `exp070` を追加済み。実行時間は 1 秒未満。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp061 [../061-periodic-2d3d/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp068 [../068-window-activation-guard/README.md]、Exp069 [../069-auto-activation-2d/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
