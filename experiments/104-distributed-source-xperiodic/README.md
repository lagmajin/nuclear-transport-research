# Exp104 — x 周期のみの 3D 媒質での分布源と MC 検証

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16、x 方向のみ周期、点源・面源、各 S=5×H=10,000）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**。方向バイアス推定量は **B（不偏推定）**。

---

## 1. 目的と手法

Exp071/072 は完全周期（xyz）媒質で分布源を検証した。本実験は **x 方向のみ周期**（y/z 面は吸収）の 3D 媒質で、点源と面源（x=1、全 y,z）を MC 検証する。

- 媒質: 3D 16³、バリア x=10、b=0.15、+x の x=gx 脱出は検出、x=1 は gx に巻き戻り、y/z 面は吸収（スコア 0）。
- 停止: 証明付き則（delay 1.25×、間隔 ×1.25、probe 40、`ρHigh≤0.95`）→ m_cert。
- 理論分散: `u=(I−M2)^{-1}rhs` を密解し、`var_th = E_src[u] − T_src²`。
- MC: S=5×H=10k。

## 2. 結果（生データ `results/Exp104-distributed-source-xperiodic.txt`）

- m_pos=9、**m_cert=24**（証明区間 [0.9329, 0.9420]、締め 25、走査 154）。x 周期が支配的で、完全周期の Exp070/071 と同じ 24。

| source | nodes | T_src | var_th | mean/T_src | sd_MC | sd/sd_th | z | maxW/T_src |
|---|---|---|---|---|---|---|---|---|
| point (8,8,8) | 1 | 9.7160e-04 | 6.7150e-07 | 0.9981 | 7.775e-04 | 0.949 | −0.544 | 5.99e+01 |
| plane x=1 (all y,z) | 256 | 1.3113e-01 | 2.5209e-03 | 1.0009 | 5.014e-02 | 0.999 | 0.497 | 2.88e+00 |

- 両源とも MC 平均は T_src と整合（0.998 / 1.001）。
- **sd 比は 0.949（点源）/ 0.999（面源）**で源平均の理論分散と一致（|z|≤0.54）。
- m_cert=24 は x 周期のみでも完全周期と同じ（y/z の境界条件は停止 m に影響しない、Exp102 と整合）。

## 3. 解釈

- x 周期のみの境界条件でも、分布源に対する停止場の分散整合（B）が確認された。
- m_cert は x 周期で決まり、y/z の周期・吸収は変えない（θ の場は x 方向の輸送で支配される）。
- 面源は点源より T_src が大きく裾が軽い（maxW/T 2.88 vs 59.9）— Exp091 の尾指数の源依存と整合。

## 4. 失敗・限界・未解決

- 3D 16³・2 源のみ。50k 履歴。
- y/z 周期を個別に変えた組合せは Exp061/102 で m のみ確認済みで、分散の MC 検証は本実験の 1 条件のみ。
- 窓（RR/分割）との組合せは未検証。

## 5. 次のアクション

- 窓（RR/分割）と周期境界の組合せ。
- 事前漸近の尾モデルの比較（未解決の Hill–GPD 不一致）。
- 他の媒質・次元での分布源 + 周期の確認。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\104-distributed-source-xperiodic\src\main.cpp" -o "build\exp104.exe"
& "build\exp104.exe"
```

トップレベル CMakeLists に `exp104` を追加済み。実行時間は約 33 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp071 [../071-distributed-source-periodic/README.md]、Exp072 [../072-volume-source-window/README.md]、Exp091 [../091-source-tail-validation/README.md]、Exp102 [../102-periodic-3d-noncubic/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
