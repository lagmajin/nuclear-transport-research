# Exp054 — 長い 1D ケースの証明コスト削減（delay / spacing / probe / margin の掃引）

- 日付: 2026-12-23
- 状態: 完了（1D L=128/256/512、9 variant）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式で `ρHigh≤0.95` を証明）。証明は任意の正の初期ベクトルで厳密で、変わるのはコストのみ。

---

## 1. 目的と手法

Exp053 で 1D の証明コストが最大（L=512 で 4,174 反復）と分かった。内訳は accept 呼び出しがほぼ全て（4149/4174 = 99.4%）で、チェックポイントのスケジューリング（delay・間隔）や probe の設定で削減できるかを掃引する。

- 1D 鎖: 吸収 a=0.10、バリア b=0.15 at x=0.625L、スコアは右端、方向数 2。
- variant（delay = 初回チェックの m_pos 倍率、ratio = チェックポイント間隔、probe = 場からの最大反復数、threshold = probe を発動する直前上界、margin = accept する ρHigh の上限）:
  - `base d1.25 r1.25 p40`（delay 1.25, ratio 1.25, probe 40, threshold 1.20, margin 0.95）
  - `d2.00` / `r2.00`（スケジューリングのみ変更）
  - `always p40` / `always p100`（threshold なし）
  - `thresh 1.40 p40` / `thresh 1.60 p40`
  - `margin 1.00` / `always p40 + margin 1.00`
- 反復数は決定的。

## 2. 結果（生データ `results/exp054-1d-certificate-cost.txt`）

総反復数（base 比は L ごと）:

| variant | L=128 | L=256 | L=512 |
|---|---|---|---|
| base d1.25 r1.25 p40 | 829 (1.00×) | 2570 (1.00×) | 4174 (1.00×) |
| d2.00 | 815 (0.98×) | 1673 (0.65×) | 4273 (1.02×) |
| r2.00 | 750 (0.90×) | 2138 (0.83×) | 3782 (0.91×) |
| always p40 | 71 (0.09×) | 69 (0.03×) | 68 (0.02×) |
| **thresh 1.40 p40** | **31 (0.04×)** | **29 (0.01×)** | **28 (0.01×)** |
| thresh 1.60 p40 | 31 | 29 | 28 |
| always p100 | 131 (0.16×) | 129 (0.05×) | 128 (0.05×) |
| margin 1.00 | 577 (0.70×) | 1165 (0.45×) | 2974 (0.71×) |
| always p40 + margin 1.00 | 198 (0.24×) | 286 (0.11×) | 1223 (0.29×) |

- **base のコストは accept 呼び出しが 97–99.4%**（801/829、2544/2570、4149/4174）。
- **probe の発動閾値を 1.40–1.60 にすると accept 呼び出しが 3 反復で確定**し、総反復は L=512 で **4,174 → 28（約 150 分の 1）**。1D では accept 時点の場が上界ベクトルとして非常に優れている。
- 閾値 1.20 では 1D で発動しない: accept 直前のチェックポイントの上界が 1.33–1.36 のため。
- スケジューリング（d2.00, r2.00）は ±10% 程度で、m_cert を遅らせる割に効果が小さい。
- **margin を 1.00 にすると accept は早まるが reject が高くつく**（下界を 1.0 まで詰める必要があるため）。always p40 + margin 1.00 は L=512 で 1,223 反復と、margin 0.95 の always p40（68）より悪い。
- probe 長 100 は 40 より悪い（reject 時の無駄が増える）。

## 3. 解釈

- 1D では「accept の証明」がコストのすべてで、場からの probe が 3 反復で上界 0.947–0.949 を与える。したがって **probe の閾値は 1D では 1.4 以上が必要**。
- これは 2D/3D の結果（Exp050/051: 閾値 1.20、accept に 29–33 反復必要）と**次元依存**で、1D は場が Perron ベクトルの良い近似になる。
- 一様な閾値を使うなら 1.5 前後が妥協点になる可能性がある（1D は最良、2D/3D では reject 時の probe がやや無駄）。この検証は次アクション。
- margin 0.95 は accept を遅らせるが reject を安くする。margin を緩めるのは「accept 側だけ」には効かない。

## 4. 失敗・限界・未解決

- **margin 1.00 の単独変更は失敗**（reject が遅くなる）。
- 閾値 1.40/1.60 は 1D での値。2D/3D では Exp050/051 の 1.20 が基準で、1.5 が両方で良いかは未検証。
- 媒質は 1D 鎖 1 種類（単一バリア・均一吸収）のみ。分布源・複数バリアは未検証。
- probe で確定した accept の区間は広い（例 [0.63, 0.95]）。証明として有効だが緩い。
- MC は再実行していない（証明は厳密で accept 条件は Exp047 で MC 検証済みのものと同じ）。
- 実時間は計測していない（反復数が決定的）。

## 5. 次のアクション

- 閾値 1.5 を Exp051 の 2D A/B/C・3D 16³ で再検証し、次元に依らない推奨値を決める（だめなら次元別）。
- 1D の m_cert を早める（margin を下げずに accept を早める別の上界）。
- 分布源・複数バリアへの適用。
- 重い裾の事前検出と RR/分割。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\054-1d-certificate-cost\src\main.cpp" -o "build\exp054.exe"
& "build\exp054.exe"
```

トップレベル CMakeLists に `exp054` を追加済み。実行時間は 1 秒未満。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: <https://github.com/lagmajin/nuclear-transport-research/issues/2>
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp045 [../045-shape-dimension-mstar/README.md]、Exp047 [../047-certified-scan-loop/README.md]、Exp050 [../050-adaptive-probe-delay/README.md]、Exp051 [../051-adaptive-probe-validation/README.md]、Exp053 [../053-certified-rule-shapes/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: <https://github.com/lagmajin/nuclear-transport-research/pull/3>。
- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
