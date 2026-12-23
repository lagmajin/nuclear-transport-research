# Exp050 — accept 側証明コストの削減（適応 probe + delay 幅の掃引）

- 日付: 2026-12-23
- 状態: 完了（32×32・64×64 config A、9 variant × 2 サイズ）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式で `ρHigh≤0.95` を証明）。証明は任意の正の初期ベクトルで厳密で、変わるのはコストのみ。

---

## 1. 目的と手法

Exp049 で「初回チェックを遅らせる（delay）」と「場からの短い probe」を試し、64×64 では delay が総反復を半減、probe は 32×32 でのみ有効だった。残る最大のコストは 64×64 の accept 呼び出し（428 反復）。本実験は:

1. **適応 probe**: 直前の証明で得た上界 `ρHigh` が閾値未満のときだけ、場 f から 40 反復の probe を行う（accept が近いと判断できるときだけ場を使う）。閾値 1.05 / 1.10 / 1.20 を比較。
2. **delay 幅の掃引**: 初回チェックを `m_pos` の 1.10× / 1.25× / 1.50× から開始。

- 媒質・配置: 32×32/64×64 非分離バリア（`bx=0.625g`, b=0.15）、チェックポイント間隔 ×1.25、accept 条件 `ρHigh≤0.95`。
- 反復数は決定的、実時間は実行間で変動する。

## 2. 結果（生データ `results/exp050-adaptive-probe-delay.txt`）

### 32×32（m_cert は variant により 72–79）

| variant | calls | iterations | certified |
|---|---|---|---|
| d=1.25 probe0（基準） | 4 | 311 | [0.9228, 0.9498] |
| d=1.10 probe0 | 4 | 342 | [0.9463, 0.9500] |
| d=1.50 probe0 | 3 | 329 | [0.9351, 0.9500] |
| d=1.25 probe40 | 4 | 285 | [0.6319, 0.9491] |
| d=1.25 adaptive<1.05 | 4 | 311 | [0.9228, 0.9498] |
| **d=1.25 adaptive<1.10** | 4 | **165** | [0.6319, 0.9491] |
| d=1.25 adaptive<1.20 | 4 | **165** | [0.6319, 0.9491] |
| d=1.10 adaptive<1.20 | 4 | 342 | [0.9463, 0.9500] |
| d=1.50 adaptive<1.20 | 3 | 166 | [0.7332, 0.9499] |

### 64×64（m_cert は 157–188）

| variant | calls | iterations | certified |
|---|---|---|---|
| d=1.25 probe0（基準） | 4 | 730 | [0.9394, 0.9500] |
| d=1.10 probe0 | 5 | 660 | [0.9156, 0.9499] |
| d=1.50 probe0 | 4 | 848 | [0.9073, 0.9499] |
| d=1.25 probe40 | 4 | 453 | [0.7507, 0.9499] |
| d=1.25 adaptive<1.05 | 4 | 730 | [0.9394, 0.9500] |
| d=1.25 adaptive<1.10 | 4 | 730 | [0.9394, 0.9500] |
| **d=1.25 adaptive<1.20** | 4 | **333** | [0.7507, 0.9499] |
| d=1.10 adaptive<1.20 | 5 | 347 | [0.4000, 0.9441] |
| d=1.50 adaptive<1.20 | 4 | 614 | [0.4000, 0.9290] |

- **最良: delay 1.25 + adaptive<1.20 の 165 / 333 反復**（基準 311 / 730 に対し −47% / −54%、Exp049 の delay なし基準 380 / 1,462 に対し −57% / −77%）。
- accept 呼び出し: 32×32 は 153 → **7** 反復、64×64 は 428 → **31** 反復（40 反復の probe 内で場から確定）。
- **閾値 1.05/1.10 では 64×64 で発動しない**: 直前の上界が 1.127 で、accept 直前の場がここまで良くなることは上界からは読めない。閾値 1.20 で初めて accept 側に probe が入る（32×32 は直前上界 1.090 なので 1.10 でも発動）。
- delay 幅: probe0 では 64×64 で 1.10× が最小（660）、32×32 で 1.25× が最小（311）。差は ≤15% で、一様な最良値はない。
- d=1.50 の adaptive は accept を 1 反復で確定するが、証明区間は広い（[0.40, 0.929]）。安全だが緩い。
- 固定 probe40 は reject でも常に 40 反復を浪費する（285/453 = adaptive より 120 反復多い）。

## 3. 解釈

- **accept 側の削減には「直前の上界で probe を発動する」適応則が有効**。accept が近いチェックポイントでは場 f が十分良い初期ベクトルになっており、40 反復以内で `ρHigh≤0.95` を証明できる。reject 側は warm start の Perron ベクトルが引き続き最良。
- 閾値は経験的に 1.20 が最良。1.05/1.10 は保守的すぎて accept 直前でも発動しなかった。ただし 1 配置・2 サイズでの調整なので過適合の可能性がある。
- delay 幅の影響は probe0 では中程度（±15%）で、サイズで最良値が変わる。1.25× は両サイズで妥当な無難な選択。
- これで Exp047 の 1,462 反復（64×64）から **333 反復（−77%）** まで削減。

## 4. 失敗・限界・未解決

- **閾値 1.05/1.10 の適応則は 64×64 で失敗**（probe が発動せず基準と同じ）。直前上界だけでは accept 可能性を十分に予測できない。
- 適応閾値 1.20 はこの 2 サイズ・1 配置で選んだ経験値。他配置・3D での汎用性は未検証。
- accept 時の区間が広い場合がある（例 [0.63, 0.95]、[0.40, 0.929]）。証明としては有効だが、真の ρ は上界よりずっと小さい可能性がある。
- 32×32/64×64 config A のみ。分布源・3D は未検証。
- 実時間は実行間で変動するため、比較は反復数で行った。MC は再実行していない（証明は厳密で accept 条件も同じため安全性は Exp047 のまま）。

## 5. 次のアクション

- 適応閾値の他配置（B/C）・3D での検証と、上界以外の適応指標（gap の推移、場と Perron の内積）の比較。
- probe 長の適応化（40 固定ではなく、上界に応じて 10/20/40）。
- accept 側のさらなる削減: より安価な上界近似、margin の調整。
- 重い裾の事前検出（maxW/T_ref）と RR/分割。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\050-adaptive-probe-delay\src\main.cpp" -o "build\exp050.exe"
& "build\exp050.exe"
```

トップレベル CMakeLists に `exp050` を追加済み。実行時間は 1 秒未満。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: <https://github.com/lagmajin/nuclear-transport-research/issues/2>
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp046 [../046-integrated-stopping-rule/README.md]、Exp047 [../047-certified-scan-loop/README.md]、Exp048 [../048-certificate-optimization/README.md]、Exp049 [../049-certificate-first-call/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: <https://github.com/lagmajin/nuclear-transport-research/pull/3>。
- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
