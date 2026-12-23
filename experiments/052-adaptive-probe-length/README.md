# Exp052 — 適応 probe 長（10→40、Collatz ギャップの収縮に応じて延長）

- 日付: 2026-12-23
- 状態: 完了（2D A/B/C × 32×32/64×64、3D 16³ A、5 variant）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式で `ρHigh≤0.95` を証明）。証明は任意の正の初期ベクトルで厳密で、変わるのはコストのみ。

---

## 1. 目的と手法

Exp051 で probe 長 40 は 64×64・3D で必要、32×32 では 10 で十分と分かった。本実験は **probe 長を適応化**する: 場 f から 10 反復ずつ実行し、Collatz ギャップ `(ρHigh−ρLow)/ρHigh` が 1 チャンクあたり 10%（または 50%）以上収縮している間だけ 40 まで延長し、収縮が鈍ったら warm start の Perron 証明に切り替える。

- 比較: probe0（なし）/ p10 固定 / p40 固定 / adaptive(10%) / adaptive(50%)。
- ケース: 2D A/B/C × 32×32/64×64、3D 16³ A。
- probe は直前の上界 `ρHigh<1.20` のときだけ発動（Exp050/051 の規則）、delay 1.25×、間隔 ×1.25、accept 条件 `ρHigh≤0.95`。
- 反復数は決定的。

## 2. 結果（生データ `results/exp052-adaptive-probe-length.txt`）

総反復数（probe0 比）:

| case | probe0 | p10 | p40 | adaptive(10%) | adaptive(50%) |
|---|---|---|---|---|---|
| 2D A 32×32 | 311 | 165 (0.53×) | 165 | 165 | 165 |
| 2D B 32×32 | 310 | 167 (0.54×) | 167 | 167 | 167 |
| 2D C 32×32 | 312 | 164 (0.53×) | 164 | 164 | 164 |
| 2D A 64×64 | 730 | 740 (1.01×) | **333 (0.46×)** | **333** | 750 (1.03×) |
| 2D B 64×64 | 726 | 736 (1.01×) | **332 (0.46×)** | **332** | 746 (1.03×) |
| 2D C 64×64 | 730 | 740 (1.01×) | **332 (0.45×)** | **332** | 750 (1.03×) |
| 3D A 16³ | 170 | 180 (1.06×) | **113 (0.66×)** | **113** | 190 (1.12×) |

- accept 呼び出しで probe が使った反復数: 32×32 は 7、64×64 は 29–33、3D は 32。
- **adaptive(10%) は全ケースで p40 と完全に一致**（0.45–0.66×）。probe のギャップはチャンクごとに 10% 以上収縮し続けるため、早期打ち切りが一度も発動しない。
- **adaptive(50%) は早期に打ち切りすぎて失敗**（64×64・3D で accept に届かず、probe 分だけ純増。1.03–1.12×）。
- m_cert は全 variant で同一（79 / 157 / 40）。p10 は 32×32 でのみ有効（Exp051 と同じ）。

## 3. 解釈

- **probe 長の適応化は本データでは利得なし（負の結果）**。10% 基準は緩すぎて p40 と同じ挙動、50% 基準は厳しすぎて必要な長さに届かない。ギャップの収縮率は「あと何回で確定するか」の良い予測子になっていない。
- probe 長の必要量は「accept が確定するまでの反復数」（7 / 29–33 / 32）で決まり、事前には分からない。固定 40 は単純で安全な選択のまま。
- これで 64×64 の証明コストは Exp047 の 1,462 → 333 反復（−77%）、3D は 170 → 113（−34%）で、適応則（Exp050/051）が実効的な最後の改善だった。

## 4. 失敗・限界・未解決

- **適応 probe 長は改善せず**（10% で p40 と同一、50% で悪化）。
- 収縮率以外の適応信号（上界の減少率、場と Perron の内積）は未検証。
- 3D は 16³ A のみ。媒質構造は 1 種類。
- probe で確定した accept は区間が広い（例 [0.63,0.95]）。有効な証明だが緩い。
- MC は再実行していない（証明は厳密で accept 条件も同じ）。実時間も計測していない（反復数が決定的）。

## 5. 次のアクション

- 別の適応信号（上界 'ρHigh' 自体の減少、probe 前後の下界の改善）の検討。あるいは適応化を止めて p40 固定を標準とする。
- Exp045 の形状セット（1D・非立方）への規則の適用。
- 重い裾の事前検出（maxW/T_ref）と RR/分割。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\052-adaptive-probe-length\src\main.cpp" -o "build\exp052.exe"
& "build\exp052.exe"
```

トップレベル CMakeLists に `exp052` を追加済み。実行時間は 1 秒未満。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: <https://github.com/lagmajin/nuclear-transport-research/issues/2>
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp047 [../047-certified-scan-loop/README.md]、Exp049 [../049-certificate-first-call/README.md]、Exp050 [../050-adaptive-probe-delay/README.md]、Exp051 [../051-adaptive-probe-validation/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: <https://github.com/lagmajin/nuclear-transport-research/pull/3>。
- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
