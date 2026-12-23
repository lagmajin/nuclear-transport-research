# Exp049 — m_pos 初回証明コストの削減と accept-from-field / reject-from-warm hybrid

- 日付: 2026-12-23
- 状態: 完了（32×32・64×64 config A、8 variant × 2 サイズ）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式で `ρHigh≤0.95` を証明）。証明は任意の正の初期ベクトルで厳密で、変わるのはコストのみ。

---

## 1. 目的と手法

Exp047/048 で、判定証明のコストは **m_pos での初回呼び出し**（64×64 で 837 反復、全体の 57%）が支配的と分かった。本実験は以下を検証する。

1. **初回チェックを遅らせる**（delay）: m_pos の直後ではなく `m_pos + max(8, m_pos/4)` から証明を始める。m_pos は支持条件としてのみ使い、証明はより滑らかな場で行う。
2. **field probe 付き hybrid**（probe P）: 各チェックポイントでまず場 f から最大 P 反復だけべき乗法を回し、両側上界が決めたらそのまま採用（accept 側で有効な場合がある）。決まらなければ warm start した Perron ベクトルから本証明を行う（reject 側は warm が速い）。

- 媒質・配置: 32×32/64×64 非分離バリア（`bx=0.625g`, b=0.15）、チェックポイント間隔 ×1.25、accept 条件 `ρHigh≤0.95`。
- variant: baseline（Exp047/048 と同じ）/ delay / probe3 / probe10 / probe30 / delay+probe3 / delay+probe10 / delay+probe30。
- 反復数は決定的、実時間は実行間で変動する。

## 2. 結果（生データ `results/exp049-certificate-first-call.txt`）

### 32×32（m_cert=79 は全 variant 共通）

| variant | calls | iterations | time (ms) | certified |
|---|---|---|---|---|
| baseline | 5 | 380 | 19.7 | [0.9222, 0.9499] |
| delay | 4 | **311** | 10.3 | [0.9228, 0.9498] |
| probe3 | 5 | 395 | 20.9 | [0.9222, 0.9499] |
| probe10 | 5 | 262 | 16.3 | [0.6319, 0.9491] |
| probe30 | 5 | 342 | 17.6 | [0.6319, 0.9491] |
| delay+probe3 | 4 | 323 | 12.2 | [0.9228, 0.9498] |
| **delay+probe10** | 4 | **195** | 6.0 | [0.6319, 0.9491] |
| delay+probe30 | 4 | 255 | 6.6 | [0.6319, 0.9491] |

### 64×64（m_cert=157 は全 variant 共通）

| variant | calls | iterations | time (ms) | certified |
|---|---|---|---|---|
| baseline | 5 | 1462 | 190.5 | [0.9398, 0.94999] |
| **delay** | 4 | **730** | 78.6 | [0.9394, 0.94996] |
| probe3 | 5 | 1477 | 243.0 | [0.9398, 0.94999] |
| probe10 | 5 | 1512 | 198.8 | [0.9398, 0.94999] |
| probe30 | 5 | 1612 | 314.9 | [0.9398, 0.94999] |
| delay+probe3 | 4 | 742 | 90.2 | [0.9394, 0.94996] |
| delay+probe10 | 4 | 770 | 184.6 | [0.9394, 0.94996] |
| delay+probe30 | 4 | 850 | 122.2 | [0.9394, 0.94996] |

- **delay が最大の改善**: 64×64 で総反復 1,462 → **730（−50%）**、32×32 で 380 → 311（−18%）。m_pos の初回呼び出し（837 反復）が消え、最初のチェック（m=80）は **58 反復**で済む。
- **probe10 は 32×32 で有効**（380 → 262、−31%）: accept 呼び出しが場から 7 反復で確定（165 → 7）。**64×64 では無効**（1,462 → 1,512）: accept 時点の場は Perron ベクトルから遠く、30 反復の probe でも決まらない。
- **delay+probe10 が両サイズのバランス最良**（32: 195 = −49%、64: 770 = −47%）。64×64 単独なら delay のみ（730）が最良。
- 全 variant で m_cert と accept 条件は同じ（79/157、`ρHigh≤0.95`）。probe 系は accept 時の区間が広い（例 [0.6319,0.9491]）が、上界は有効な証明。
- 実時間は反復数と比例しない（例: 64×64 probe3 は 1477 反復で 243 ms、baseline は 1462 反復で 190.5 ms）。比較は反復数で行う。

## 3. 解釈

- **m_pos 直後の証明は不要だった**: 1.25·m_pos の場は十分滑らかで、初回コストが 837 → 58 に落ちる。m_pos は支持条件としてだけ使い、証明は遅らせるのが良い。
- **accept-from-field hybrid はサイズ依存**: 32×32 では場が accept 時点で十分良い初期ベクトルになるが、64×64 では劣化する。場 f と M2 の Perron ベクトルの相性は格子が大きいほど悪い（Exp048 の結論と整合）。
- 推奨設定: 一様に使うなら **delay + probe10**（195/770）。64×64 を重視するなら **delay**（730）。
- 残るコストの大半は 64×64 の accept 呼び出し（428 反復）。次は accept 側の証明を安くする工夫が必要。

## 4. 失敗・限界・未解決

- **probe 単独は 64×64 で失敗**（反復数が増える）。probe30 も改善しない。
- delay は `m_pos` と `m_pos+delay` の間に accept があると余分に進む（本データでは m_cert=79/157 で delay の影響なし）。delay 幅の最適値は未検証（25% 固定のみ）。
- 実時間は実行間で ±20% 以上変動する。反復数のみ信頼できる。
- 32×32/64×64 config A のみ。3D・分布源は未検証。
- 本実験は MC を再実行していない。証明は厳密で accept 条件も同じため、安全性の評価は Exp047 のまま変わらない。

## 5. 次のアクション

- accept 側の証明コスト（64×64 で 428 反復）の削減: 上界の安価な近似、許容 margin の調整、probe の適応化（直前の上界に応じて probe 長を変える）。
- delay 幅の掃引（1.1×, 1.5×, 2×）と、場の精度指標による適応 delay。
- 3D 16³・分布源への適用。
- 重い裾の事前検出（maxW/T_ref）と RR/分割。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\049-certificate-first-call\src\main.cpp" -o "build\exp049.exe"
& "build\exp049.exe"
```

トップレベル CMakeLists に `exp049` を追加済み。実行時間は 1 秒未満。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: <https://github.com/lagmajin/nuclear-transport-research/issues/2>
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp044 [../044-rho-boundary-scaling/README.md]、Exp046 [../046-integrated-stopping-rule/README.md]、Exp047 [../047-certified-scan-loop/README.md]、Exp048 [../048-certificate-optimization/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: <https://github.com/lagmajin/nuclear-transport-research/pull/3>。
- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
