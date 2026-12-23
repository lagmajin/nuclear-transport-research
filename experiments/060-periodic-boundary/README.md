# Exp060 — 左面周期的境界での証明付き停止則（2D 32×32）

- 日付: 2026-12-23
- 状態: 完了（2D 32×32 config A、吸収左面と周期左面の対比、MC は停止場ごとに S=5×H=10,000）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式で `ρHigh≤0.95` を証明）。方向バイアス推定量は **B（不偏推定）**。

---

## 1. 目的と手法

Exp041–059 はすべて左面（x=1）と y 面が吸収（脱出スコア 0）の境界条件だった。本実験は **x=1 の左面を周期的**（−x 移動が x=gx に巻き戻る）にして、証明付き停止則がそのまま機能するか、m_pos・m_cert がどう変わるかを測定する。

- 周期の意味: −x が x=1 → x=gx に巻き戻り、+x が x=gx → 脱出（スコア 1）はそのまま。つまり x 方向が周期的で、x=gx の右側に検出面が埋め込まれた形。y 面はこれまで通り吸収（スコア 0）。
- 媒質・配置: 32×32、バリア x=20、b=0.15、層状吸収は Exp041 と同じ。源は中心。
- 証明付き則（2D 方策）: delay 1.25×、間隔 ×1.25、probe 40（直前上界 <1.20）、accept 条件 `ρHigh≤0.95`。
- 各ケースで m_pos、m_cert、証明区間、m(1e-6)、m(1e-6) の場の ρ、m_cert の場の MC（S=5×H=10k）と理論分散を比較。

## 2. 結果（生データ `results/exp060-periodic-boundary.txt`）

| case | T_ref | m_pos | m_cert | 証明区間 | m(1e-6) | ρ(1e-6) | MC(cert): sd 比, z, maxW/T_ref |
|---|---|---|---|---|---|---|---|
| 左面吸収（基準） | 8.08984e-06 | 32 | 79 | [0.6319, 0.9491] | 91 | 0.9020 | 0.967, −0.88, 1.72 |
| **左面周期** | **2.11478e-05** | **17** | **44** | [0.7487, 0.9499] | 91 | 0.8894 | 1.032, 0.81, 33.1 |

- **m_pos が 32 → 17 に半減**: 周期の巻き戻し辺（x=1 → x=gx）により x=1 が m=2 で正になり、左向きの波面と右向き（巻き戻り後）の波面が中央で出会うため。約 `gx/2+1`。
- **m_cert が 79 → 44 に減少**。周期により場が両側から埋まり、方向バイアス場が早く平滑化する。
- **T_ref は 2.6 倍**（8.09e-06 → 2.11e-05）: 吸収で失われていた粒子が巻き戻って再循環するため、スコア確率が上がる。
- **m(1e-6) は 91 で不変**: 誤差 `max|f−T|` は源近傍の局所的な性質で、境界条件の影響を受けにくい（Exp053 の 2D 飽和と整合）。
- m(1e-6) の場は ρ=0.889 で有限（周期でも安全）。m_cert の場は ρ=0.9348 で、MC sd 比 1.032・z=0.81 と理論分散に一致（区間 [0.7487, 0.9499] で証明）。
- **m_cert 場の maxW/T_ref=33.1** は吸収ケース（1.72）より重い裾。周期境界で長い再循環経路が可能になるため。

## 3. 解釈

- 周期的境界でも M2 の構成（巻き戻しを in-domain 遷移として扱う）と停止則はそのまま有効で、`ρHigh≤0.95` の accept を証明できた。
- 周期境界は **停止を早める**（m_pos 半減、m_cert −44%）。一方で T_ref が上がり、停止場の裾は重くなる（maxW 33 vs 1.7）。「有限性の証明」は保たれるが、FOM の評価には注意が必要。
- m(1e-6) 閾値は境界条件に鈍感で、m_cert は敏感。両者は別の量（局所誤差 vs 大域スペクトル）を測っているという Exp053 の見方を補強。

## 4. 失敗・限界・未解決

- 32×32 config A のみ。x 1 方向の周期のみで、y 周期・3D 周期・非立方は未検証。
- 「左面周期」は −x の巻き戻しと +x の検出を併存させる解釈で、他の解釈（両面で巻き戻し、検出器を別に置く等）は未検証。
- m_cert 場の MC は 50k で sd 比 1.03 と一致したが、maxW/T_ref=33 の重い裾のため大 H での確認が望ましい。
- 理論分散は密解 N=1024 で計算。

## 5. 次のアクション

- y 方向も周期にした場合、3D 周期、非立方での m_pos/m_cert。
- 分布源 + 周期境界の組合せ。
- 重い裾（maxW/T_ref）の H 依存と RR/分割。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\060-periodic-boundary\src\main.cpp" -o "build\exp060.exe"
& "build\exp060.exe"
```

トップレベル CMakeLists に `exp060` を追加済み。実行時間は 1 秒未満。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp045 [../045-shape-dimension-mstar/README.md]、Exp046 [../046-integrated-stopping-rule/README.md]、Exp047 [../047-certified-scan-loop/README.md]、Exp053 [../053-certified-rule-shapes/README.md]、Exp059 [../059-3d-multibarrier-heavytail/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: https://github.com/lagmajin/nuclear-transport-research/pull/3。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
