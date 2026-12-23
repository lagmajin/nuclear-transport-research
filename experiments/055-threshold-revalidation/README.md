# Exp055 — probe 閾値の次元横断再検証（1.20 vs 1.50、probe 40）

- 日付: 2026-12-23
- 状態: 完了（2D A/B/C × 32×32/64×64、3D 16³ A、1D L=512 参照、3 variant）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式で `ρHigh≤0.95` を証明）。証明は任意の正の初期ベクトルで厳密で、変わるのはコストのみ。

---

## 1. 目的と手法

Exp050/051 では 2D/3D で probe 閾値 1.20 が最良だったが、Exp054 で 1D は閾値 1.40–1.60 でないと probe が発動せず、L=512 のコストが 4,174 → 28 反復になることが分かった。本実験は **同じケース（2D A/B/C × 32×32/64×64、3D 16³）で閾値 1.20 と 1.50 を直接比較**し、次元に依らない推奨値を決める。1D L=512 も参照として含める。

- probe 長 40、delay 1.25×、チェックポイント間隔 ×1.25、accept 条件 `ρHigh≤0.95`。
- variant: `t1.20`（従来）/ `t1.50` / `always`（ゲートなし）。
- 閾値は「直前の証明済み上界」に対して判定する（次のチェックポイントから probe）。

## 2. 結果（生データ `results/exp055-threshold-revalidation.txt`）

| case | variant | m_cert | iterations | accept call |
|---|---|---|---|---|
| 2D A 32×32 | t1.20 / t1.50 / always | 79 | 165 / 165 / 245 | 7 |
| 2D B 32×32 | t1.20 / t1.50 / always | 79 | 166 / 166 / 246 | 7 |
| 2D C 32×32 | t1.20 / t1.50 / always | 79 | 165 / 165 / 245 | 7 |
| 2D A 64×64 | t1.20 / t1.50 / always | 157 | 333 / 333 / 413 | 31 |
| 2D B 64×64 | t1.20 / t1.50 / always | 157 | 334 / 334 / 414 | 31 |
| 2D C 64×64 | t1.20 / t1.50 / always | 157 | 330 / 330 / 410 | 31 |
| 3D A 16³ | t1.20 / t1.50 / always | 40 | 113 / 113 / 193 | 32 |
| 1D A L=512 | t1.20 / t1.50 / always | 1000 | **4174** / **28** / 68 | 4149 / 3 / 3 |

- **2D/3D では t1.20 と t1.50 が完全に一致**（全 7 ケースで同一の反復数）。m_cert・accept 呼び出しも同一（7 / 31 / 32 反復）。
- **1D L=512 では t1.50 が 4,174 → 28（約 1/150）**。t1.20 は probe が発動しない。
- **`always`（ゲートなし）は全ケースで悪化**（2D/3D で +80 反復、1D で +40）。reject のチェックポイントでも毎回 probe するため（probe 2 回 × 40 反復）。
- 閾値 1.50 が 2D/3D で無駄を生まないのは、ゲート判定が「直前の呼び出しの上界」を使うため: 場が良くなったチェックポイント自体では probe せず、次のチェックポイントで発動する（2D 64×64 では m=125 の直前上界は 2.815 > 1.5 で発動せず、accept の m=157 で 1.127 < 1.5 により発動）。

## 3. 解釈

- **推奨: 閾値 1.50、probe 40、delay 1.25×、間隔 1.25**。本データの範囲では、2D/3D で 1.20 と同等、1D で大幅に良い唯一の設定（次元非依存）。
- `always` は不可（全次元で悪化）。1.20 は 1D を取りこぼす。1.50 が「次元別にしなくてよい」妥協点。
- 1D では accept 時点の場が 3 反復で上界 0.947–0.949 を与える。2D/3D では 31–32 反復必要で、probe 長 40 がちょうど足りる。

## 4. 失敗・限界・未解決

- **`always`（ゲートなし）は失敗**: reject でも probe するため全ケースで悪化。
- 1D は L=512 の 1 ケースのみ、2D/3D も A/B/C 32/64 と 3D 16³ A のみ。閾値 1.50 の最適性（1.6, 2.0 との差）は未検証だが、`always` が悪いので上限はある。
- 「1.50 で無駄が出ない」のはデータ依存: 直前上界 <1.5 のチェックポイントが reject になる場合、40 反復の無駄が出る。
- probe で確定した accept の区間は広い（例 [0.63,0.95]）。証明として有効だが緩い。
- MC は再実行していない（証明は厳密で accept 条件は同じ）。実時間は反復数が決定的なため計測していない。

## 5. 次のアクション

- 閾値 1.50 を Exp053 の形状セット（1D 全部・非立方・3D）に適用し、総コストを再測定。
- 分布源・複数バリアへの適用。
- 重い裾の事前検出（maxW/T_ref）と RR/分割。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\055-threshold-revalidation\src\main.cpp" -o "build\exp055.exe"
& "build\exp055.exe"
```

トップレベル CMakeLists に `exp055` を追加済み。実行時間は 1 秒未満。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp047 [../047-certified-scan-loop/README.md]、Exp050 [../050-adaptive-probe-delay/README.md]、Exp051 [../051-adaptive-probe-validation/README.md]、Exp053 [../053-certified-rule-shapes/README.md]、Exp054 [../054-1d-certificate-cost/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: https://github.com/lagmajin/nuclear-transport-research/pull/3。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
