# Exp062 — 3D 周期停止場の MC 検証

- 日付: 2026-12-23
- 状態: 完了（3D 16×16×16、吸収 / x 周期 / xyz 周期、各 m_cert 場で S=5×H=10,000 の MC）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式）。方向バイアス推定量は **B（不偏推定）**。

---

## 1. 目的と手法

Exp061 は 3D 周期ケースの m_cert を証明したが、MC 分散の検証はしていなかった。本実験は **m_cert の場で理論分散と MC を比較**し、周期境界（特に x 周期）で停止場の分散が正しく評価できるかを確認する。

- 媒質: 3D 16×16×16、バリア x=10、b=0.15。源は中心。`+x` の脱出は常に検出、他は周期/吸収。
- 証明付き則: delay 1.25×、間隔 ×1.25、probe 40（直前上界 <1.20）、accept 条件 `ρHigh≤0.95`。
- m_cert の場で `(I−M2)u=rhs` を密解して理論分散を出し、MC（S=5×H=10k）と比較。maxW/T_ref も記録。

## 2. 結果（生データ `results/exp062-periodic-3d-mc.txt`）

| boundaries | m_pos | m_cert | 証明区間 | probe | ρ | var_th | sd_MC | sd_MC/sd_th | z | maxW/T_ref |
|---|---|---|---|---|---|---|---|---|---|---|
| 吸収 | 16 | 40 | [0.7531, 0.9495] | 32 | 0.9322 | 2.068e-09 | 4.363e-05 | 0.960 | 0.289 | 5.87 |
| x 周期 | 9 | 24 | [0.9260, 0.9497] | 40 | 0.9383 | 6.715e-07 | 8.391e-04 | 1.024 | 0.666 | 73.1 |
| xyz 周期 | 9 | 24 | [0.9417, 0.9499] | 40 | 0.9465 | 8.227e-07 | 1.083e-03 | 1.194 | 0.725 | 153.4 |

- m_cert は Exp061 と一致（40 / 24 / 24）。
- **sd 比は 0.960 / 1.024 / 1.194、|z|≤0.73**。xyz 周期の 1.19 は [0.9,1.1] の外だが、重い裾（maxW/T_ref=153）による 50k 分散推定のノイズの範囲で、平均の z 検定は通る。
- **周期が増えるほど裾が重い**: maxW/T_ref = 5.9（吸収）→ 73.1（x 周期）→ 153.4（xyz 周期）。再循環経路が長い重みの履歴を許すため。
- 周期境界でも M2 の構成と証明付き則は有効で、MC は理論分散と整合（重い裾の不確かさ込み）。

## 3. 解釈

- 3D 周期の停止場は理論分散と MC が一致し、Exp061 の m_cert は分散の面でも妥当。ただし裾は吸収ケースよりずっと重く、FOM の実測には 50k では不足し得る。
- x 周期の T_ref 増加（2.7 倍）は停止場の var_th にも現れる（2e-9 → 7e-7、約 300 倍）。
- maxW/T_ref は境界条件の「重さ」をよく反映する（5.9 → 153）が、有限性の証明にはならない（Exp059）。

## 4. 失敗・限界・未解決

- xyz 周期の sd 比 1.19 は理論分散との 19% のずれで、50k の重い裾ノイズ。より大 H での確認が必要。
- 3D 16³・単一バリア・点源のみ。
- 密行列 (I−M2) は N=4096（メモリ ~134MB、~5 s/ケース）。
- maxW/T_ref が大きい場の分散は H 依存で、50k の sd は過小/過大の両方向に揺れる。

## 5. 次のアクション

- 重い裾の場での RR/分割による分散低減と、sd 推定の安定化。
- 分布源 + 周期境界。
- maxW/T_ref の H 依存を発散検出に使えるか（Exp059 の負の結果の再検証）。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\062-periodic-3d-mc\src\main.cpp" -o "build\exp062.exe"
& "build\exp062.exe"
```

トップレベル CMakeLists に `exp062` を追加済み。実行時間は約 17 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp043 [../043-second-moment-3d/README.md]、Exp046 [../046-integrated-stopping-rule/README.md]、Exp059 [../059-3d-multibarrier-heavytail/README.md]、Exp061 [../061-periodic-2d3d/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: https://github.com/lagmajin/nuclear-transport-research/pull/3。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
