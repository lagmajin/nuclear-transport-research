# Exp058 — 証明付き停止則を分布源・高吸収ケースに適用

- 日付: 2026-12-23
- 状態: 完了（2D 32×32、点源/線源 × aScale=1/2 の 4 ケース、MC は停止場ごとに S=5×H=10,000）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式で `ρHigh≤0.95` を証明）。方向バイアス推定量は **B（不偏推定）**。MC pooled |z|≤3 は全 8 場で OK だが、**ρ≥1 の場でも OK になる**（下記）。

---

## 1. 目的と手法

Exp053–057 で証明付き停止則（delay 1.25×、間隔 1.25、probe 40、閾値は 2D で 1.20、accept 条件 `ρHigh≤0.95`）を形状セットで最適化した。本実験は **分布源**と**高吸収**のケースで則と MC の挙動を検証する。

- 媒質: 32×32 非分離バリア（x=20, b=0.15）。`aScale=1`（標準）と `aScale=2`（吸収を倍増）。
- 源: 点源（16,16）と線源（x=1, y=8..24 の一様）。
- 各ケースで:
  - 証明付き則の m_cert と証明区間。
  - 誤差閾値 m(1e-6) の場の ρ（完全収束）。
  - 両方の場で理論分散 `var_th = E_src[u] − T_src²`（u は `(I−M2)u=rhs` の密解）と MC（S=5×H=10k）を比較。

**重要な構造的事実**: M2 のカーネルは方向バイアス場 `f^m=Σ K^j b` だけで決まり、MC の源分布には依存しない。したがって m_cert は源に依存しない（源は w0 と T_src にだけ入る）。本実験はこれを数値で確認する。

## 2. 結果（生データ `results/exp058-distributed-source-absorption.txt`）

| case | m_pos | m_cert | 証明区間 | m(1e-6) | ρ(1e-6) | MC(1e-6): z, maxW/T_src | MC(cert): sd 比, z, maxW/T_src |
|---|---|---|---|---|---|---|---|
| point, aScale=1 | 32 | 79 | [0.6319, 0.9491] | 91 | 0.9020 | −0.12, 1.22 | 0.969, −0.91, 1.66 |
| line, aScale=1 | 32 | 79 | [0.6319, 0.9491] | 91 | 0.9020 | −1.44, 9.40 | 1.006, −0.87, 32.8 |
| point, aScale=2 | 32 | 63 | [0.3000, 0.8753] | 44 | **1.1156** | 0.93, 2.81 | 1.003, 0.02, 1.11 |
| line, aScale=2 | 32 | 63 | [0.3000, 0.8753] | 44 | **1.1156** | 0.54, **581** | 0.982, **−2.80**, 10.45 |

- **m_cert は源に依存しない**: 点源と線源で同一（79 / 63）。aScale=2 では吸収が強く m_cert=63 と早い。
- **aScale=2 の m(1e-6)=44 は ρ=1.116 で真の分散が無限**。それでも MC の z は 0.93 / 0.54 で「正常」に見え、線源では maxW/T_src=581 の重い裾が現れている。
- aScale=1・aScale=2 のどの m_cert でも ρ<1（0.822–0.924）で、sd 比は 0.969–1.006。
- 線源は点源より重い裾（aScale=1 で maxW/T_src 32.8 vs 1.66、aScale=2 の m_cert で z=−2.80）。
- aScale=2 の証明は probe 1 反復で accept し、区間は広い（[0.30, 0.875]）。

## 3. 解釈

- **分布源は m_cert を変えない**（理論どおり）。源分布は推定器の第二モーメントの「開始点平均」にだけ入るため、有限性の判定はカーネルの ρ で完結する。
- **高吸収は停止を早める**（m\* が小さい, Exp045/054 と整合）が、m(1e-6) 則の安全性は変わらない: aScale=2 では m(1e-6)=44 が ρ>1。
- 線源・高吸収では経路重みの裾が重く、50k MC でも sd/平均の推定が揺らぐ（z=−2.80 は 3σ 以内だが警告的）。証明付き則は ρ<1 を保証するが、FOM の実測には分散低減が必要。

## 4. 失敗・限界・未解決

- **m(1e-6) 則の失敗**: aScale=2 で ρ=1.116。MC の z は検出できない。
- 線源 aScale=2 の m_cert 場は z=−2.80 と 3σ に近い（重い裾の有限サンプル揺らぎ）。失敗ではないが、より大きい H での確認が望ましい。
- 32×32 の 4 ケースのみ。3D・複数バリア・周期境界は未検証。
- aScale=2 の accept 区間は広い（[0.30, 0.875]）。証明として有効だが緩い。
- 実時間は計測していない（反復数は決定的: m_cert 走査は 165 / 326 反復）。

## 5. 次のアクション

- 3D・複数バリア・周期境界での同検証。
- 重い裾の事前検出（maxW/T_ref、経路重み分位点）と RR/分割による分散低減。
- aScale=2 の accept 区間を狭める（probe 後の上界改善）。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\058-distributed-source-absorption\src\main.cpp" -o "build\exp058.exe"
& "build\exp058.exe"
```

トップレベル CMakeLists に `exp058` を追加済み。実行時間は約 1 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`、線源は各サンプルで一様に 1 点を選ぶ。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp042 [../042-second-moment-64/README.md]、Exp045 [../045-shape-dimension-mstar/README.md]、Exp046 [../046-integrated-stopping-rule/README.md]、Exp053 [../053-certified-rule-shapes/README.md]、Exp057 [../057-dimension-thresholds/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: https://github.com/lagmajin/nuclear-transport-research/pull/3。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
