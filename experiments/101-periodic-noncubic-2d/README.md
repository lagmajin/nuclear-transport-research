# Exp101 — 2D 非立方形状での周期境界の効果

- 日付: 2026-12-24
- 状態: 完了（形状 32×64, 64×32, 96×48 × 境界条件 3 種、証明付き走査のみ）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側上界で accept を証明）。

---

## 1. 目的と手法

Exp061 では 2D 立方 32×32 と 3D ボックスで周期境界を調べたが、**2D 非立方形状**は未検証だった。本実験は形状 32×64 / 64×32 / 96×48 で、吸収・x 周期・y 周期の 3 種を比較し、m_pos と m_cert を測る。

- 媒質: 層状吸収（y 境界層 a=0.20、内部 0.10）+ バリア x=round(0.625·gx), b=0.15。+x の x=gx 脱出は常に検出、周期面は巻き戻り、非周期面は吸収（スコア 0）。
- 証明付き則: delay 1.25×、間隔 ×1.25、probe 40（直前上界 <1.20）、accept 条件 `ρHigh≤0.95`。

## 2. 結果（生データ `results/exp101-periodic-noncubic-2d.txt`）

| shape | boundary | m_pos | m_cert | 証明区間 | 証明反復数 |
|---|---|---|---|---|---|
| 32×64 | 吸収 | 32 | 79 | [0.660, 0.950] | 245 |
| 32×64 | x 周期 | **17** | **44** | [0.934, 0.950] | 363 |
| 32×64 | y 周期 | 32 | 79 | [0.727, 0.950] | 285 |
| 64×32 | 吸収 | 64 | 157 | [0.929, 0.950] | 592 |
| 64×32 | x 周期 | **33** | **84** | [0.940, 0.950] | 393 |
| 64×32 | y 周期 | 64 | 157 | [0.932, 0.950] | 591 |
| 96×48 | 吸収 | 96 | 235 | [0.936, 0.950] | 964 |
| 96×48 | x 周期 | **49** | **154** | [0.400, 0.924] | 761 |
| 96×48 | y 周期 | 96 | 235 | [0.939, 0.950] | 973 |

- **m_cert は gx だけで決まる**: 吸収時の m_cert は 79（gx=32）/ 157（gx=64）/ 235（gx=96）で、Exp053 の立方形状（32², 64², 96²）の値と完全に一致する。gy には依存しない。
- **x 周期は m_pos を半減**（gx/2+1 = 17 / 33 / 49）し、**m_cert も大きく減らす**（79→44、157→84、235→154）。gy に依存しない。
- **y 周期は m_pos/m_cert を変えない**（3 形状とも吸収と同一）。証明区間の下界だけが少し動く。

## 3. 解釈

- 2D 非立方形状でも **gx が支配的**（Exp045 の結論）で、y 方向の長さは m_pos/m_cert に影響しない。
- 周期境界の効果は **x 方向（スコア面と直交する輸送方向）に限られる**（Exp061 と同じ）。y 周期は厚い吸収層に隠れて無効。
- x 周期で m_pos=gx/2+1、m_cert が約半分になるのは、巻き戻しで場が両側から埋まるため。

## 4. 失敗・限界・未解決

- MC 検証はしていない（証明は厳密で、境界条件ごとの分散整合は Exp062 で確認済みの範囲）。
- 2D の 3 形状のみ。3D 非立方（非立方ボックス）は Exp061 で一部確認済み。
- y 周期の効果がゼロなのは吸収層の厚さに依存する。

## 5. 次のアクション

- 3D 非立方ボックスでの同確認。
- 分布源 + 周期境界の組合せ。
- 窓（RR/分割）と周期境界の組合せ。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\101-periodic-noncubic-2d\src\main.cpp" -o "build\exp101.exe"
& "build\exp101.exe"
```

トップレベル CMakeLists に `exp101` を追加済み。実行時間は 1 秒未満。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp045 [../045-shape-dimension-mstar/README.md]、Exp053 [../053-certified-rule-shapes/README.md]、Exp061 [../061-periodic-2d3d/README.md]、Exp062 [../062-periodic-3d-mc/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
