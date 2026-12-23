# Exp102 — 3D 非立方ボックスでの周期境界の効果

- 日付: 2026-12-24
- 状態: 完了（ボックス 32×16×16, 16×32×16, 16×16×32 × 境界条件 3 種、証明付き走査のみ）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側上界で accept を証明）。

---

## 1. 目的と手法

Exp101 で 2D 非立方形状では m_cert が gx だけで決まり、周期の効果は x 方向に限られることを確認した。本実験は **3D 非立方ボックス**で同じ検証を行う。

- 媒質: 層状吸収（y 境界層 a=0.20、内部 0.10）+ バリア x=round(0.625·gx), b=0.15。+x の x=gx 脱出は常に検出、周期面は巻き戻り、非周期面は吸収（スコア 0）。
- ボックス: 32×16×16、16×32×16、16×16×32（すべて N=8192）。
- 境界条件: 吸収 / x 周期 / y 周期（z は常に吸収）。
- 証明付き則: delay 1.25×、間隔 ×1.25、probe 40（直前上界 <1.20）、accept 条件 `ρHigh≤0.95`。

## 2. 結果（生データ `results/exp102-periodic-3d-noncubic.txt`）

| box | boundary | m_pos | m_cert | 証明区間 | 証明反復数 |
|---|---|---|---|---|---|
| 32×16×16 | 吸収 | 32 | 99 | [0.400, 0.944] | 466 |
| 32×16×16 | x 周期 | **17** | **55** | [0.484, 0.950] | 175 |
| 32×16×16 | y 周期 | 32 | 99 | [0.533, 0.944] | 452 |
| 16×32×16 | 吸収 | 16 | 40 | [0.947, 0.950] | 316 |
| 16×32×16 | x 周期 | **9** | **30** | [0.562, 0.948] | 271 |
| 16×32×16 | y 周期 | 16 | 40 | [0.947, 0.950] | 335 |
| 16×16×32 | 吸収 | 16 | 40 | [0.933, 0.950] | 227 |
| 16×16×32 | x 周期 | **9** | **24** | [0.932, 0.950] | 172 |
| 16×16×32 | y 周期 | 16 | 40 | [0.933, 0.950] | 238 |

- **m_cert は gx で決まる**: gx=32 で 99、gx=16 で 40（gy, gz によらず、16×32×16 と 16×16×32 は 16³ 立方体の Exp061 の 40 と一致）。
- **x 周期は m_pos を半減**（gx/2+1 = 17 / 9 / 9）し、**m_cert を減らす**（99→55、40→30、40→24）。
- **y 周期は m_pos/m_cert を変えない**（3 ボックスとも吸収と同一）。証明区間の下界だけが動く。

## 3. 解釈

- 3D 非立方でも **gx が支配的**で、y/z の長さは m_pos/m_cert を変えない（Exp045/101 と同じ）。
- 周期境界の効果は **x 方向（スコア面と直交する輸送方向）に限られる**（Exp061/101 と同じ）。y 周期は厚い吸収層に隠れて無効。
- x 周期で m_pos=gx/2+1、m_cert 減少は巻き戻しで場が両側から埋まるため。

## 4. 失敗・限界・未解決

- MC 検証はしていない（証明は厳密。境界条件ごとの分散整合は Exp062 の範囲）。
- z 周期はテストしていない（x/y で傾向は十分）。
- 3 ボックスのみ。

## 5. 次のアクション

- z 周期を含む完全周期ボックスの非立方形状。
- 分布源 + 周期境界の組合せ。
- 窓（RR/分割）と周期境界の組合せ。
- 事前漸近の尾モデルの比較（未解決の Hill–GPD 不一致に対して）。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\102-periodic-3d-noncubic\src\main.cpp" -o "build\exp102.exe"
& "build\exp102.exe"
```

トップレベル CMakeLists に `exp102` を追加済み。実行時間は約 1 秒。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp045 [../045-shape-dimension-mstar/README.md]、Exp061 [../061-periodic-2d3d/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp101 [../101-periodic-noncubic-2d/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
