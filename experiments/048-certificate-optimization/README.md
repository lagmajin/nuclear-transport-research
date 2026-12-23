# Exp048 — 判定証明のコスト最適化（初期ベクトル × チェックポイント間隔）

- 日付: 2026-12-23
- 状態: 完了（32×32・64×64 config A、初期ベクトル 3 種 × 間隔 4 種 = 24 走査）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式で `ρHigh≤0.95` を証明）。証明は任意の正の初期ベクトルで厳密で、変わるのは**コストだけ**。

---

## 1. 目的と手法

Exp047 で判定モードの ρ 証明を走査ループに統合し、m_pos での初回（64×64 で 837 反復）と accept 直前（572 反復）がコストの大半を占めることを確認した。本実験は:

1. 証明の初期ベクトルを **all-ones + warm start（Exp047）** から **現在の Jacobi 場 f** に変える（reviewer 提案）とコストが下がるか。
2. チェックポイント間隔（×1.10, ×1.25, ×1.50, ×2.00）を振るとコストと停止 m がどう変わるか。

- 媒質・配置は Exp047 と同じ（32×32/64×64 非分離バリア、`bx=0.625g`, b=0.15、停止条件 `ρHigh≤0.95`）。
- 初期ベクトルの 3 モード:
  - `ones+warm`: 初回 all-ones、以降は前回の Perron ベクトルから warm start（Exp047 と同じ）。
  - `field`: 毎回、現在の場 f をそのまま初期ベクトルに使う。
  - `field-first`: 初回のみ場 f、以降は warm start。
- 記録: m_cert、証明呼び出し回数、べき乗反復数の合計、実時間、accept 時の証明済み区間 [ρLow, ρHigh]、呼び出しごとのログ。

## 2. 結果（生データ `results/exp048-certificate-optimization.txt`）

### 32×32

| init | ratio | m_cert | calls | iterations | time (ms) |
|---|---|---|---|---|---|
| ones+warm | 1.10 | 73 | 9 | 446 | 9.3 |
| ones+warm | 1.25 | 79 | 5 | 380 | 7.9 |
| ones+warm | 1.50 | 72 | 3 | 459 | 9.7 |
| ones+warm | 2.00 | 128 | 3 | 361 | 7.6 |
| field | 1.10 | 73 | 9 | **1432** | 30.0 |
| field | 1.25 | 79 | 5 | **685** | 14.3 |
| field | 1.50 | 72 | 3 | 388 | 8.0 |
| field | 2.00 | 128 | 3 | 401 | 8.5 |
| field-first | 1.10 | 73 | 9 | 468 | 23.6 |
| field-first | 1.25 | 79 | 5 | 402 | 16.1 |
| field-first | 1.50 | 72 | 3 | 481 | 9.9 |
| field-first | 2.00 | 128 | 3 | 383 | 7.8 |

### 64×64

| init | ratio | m_cert | calls | iterations | time (ms) |
|---|---|---|---|---|---|
| ones+warm | 1.10 | 157 | 10 | 1508 | 127.1 |
| ones+warm | 1.25 | 157 | 5 | 1462 | 120.0 |
| ones+warm | 1.50 | 216 | 4 | 1438 | 138.0 |
| ones+warm | 2.00 | 256 | 3 | **1336** | 110.7 |
| field | 1.10 | 157 | 10 | **4024** | 369.9 |
| field | 1.25 | 157 | 5 | **1979** | 179.0 |
| field | 1.50 | 216 | 4 | 1881 | 183.4 |
| field | 2.00 | 256 | 3 | 1371 | 116.6 |
| field-first | 1.10 | 157 | 10 | 1508 | 128.4 |
| field-first | 1.25 | 157 | 5 | 1462 | 138.3 |
| field-first | 1.50 | 216 | 4 | 1438 | 118.1 |
| field-first | 2.00 | 256 | 3 | 1336 | 134.7 |

- **初期ベクトルを場 f にすると悪化する（負の結果）**: 64×64・×1.10 で 4,024 反復（ones+warm の 1,508 の 2.7 倍）、×1.25 で 1,979 vs 1,462。場 f は M2 の Perron ベクトルの良い近似ではない。特に **reject 判定**で悪化する（場の Collatz 下界が低いままで `ρLow≥0.95` に届きにくい）。一方 accept 判定では場が有効な場合がある（例: 32×32 ×2.00 で 1 反復 accept、[0.40, 0.9032]）。
- **field-first は ones+warm とほぼ同等**（反復数は同一: 1,508/1,462/1,438/1,336）。m_pos での初回は場でも ones でも 64×64 で 837 反復と同じ。
- **間隔を広げると呼び出し回数と総反復数が減る**: 64×64 で ×1.10 の 1,508 → ×2.00 の 1,336（−11%）。ただし m_cert は 157 → 256 と遅くなり、ρ の余裕はむしろ大きくなる（[0.889,0.9499]）。実時間差はタイミング変動（同一構成で 120.0 vs 138.3 ms）と同程度で、反復数の差の方が信頼できる。
- **初回（m_pos）が支配的**: 64×64 は 837/1,462 = 57%、32×32 は 110/380 = 29%。

## 3. 解釈

- 「初期ベクトルを場にする」という直感は**逆効果**だった。M2 の Perron ベクトルは場 f の重みが小さい領域に集中する傾向があり（重み ∝ 1/q² の増幅）、場はその形を捉えていない。warm start した Perron ベクトルの方が良い。
- チェックポイントを粗くしても安全性は変わらず（accept 条件は同じ）、総コストはわずかに下がり、停止は遅れて分散は小さくなる。厳密な「最小停止」が必要なら細かい間隔、FOM 重視なら粗い間隔が良い。
- 残る最大のレバーは **m_pos 初回の証明コスト**（837 反復）。初期ベクトルの工夫（場は失敗）以外に、ρ の安価な上界で reject を早める、あるいは m_pos より後から証明を始める、といった方向がある。

## 4. 失敗・限界・未解決

- **場を初期ベクトルにする最適化は失敗**（反復数が最大 2.7 倍）。accept 側では有効な場合があり、reject 側と使い分ける hybrid は未検証。
- 実時間は実行間で大きく変動する（同一構成で ±15%）。比較は反復数を主、時間を従として読むべき。
- m_pos 初回コストの削減は未達。
- 32×32/64×64 config A のみ。3D・分布源は未検証。
- 本実験では MC を再実行していない。accept 条件（`ρHigh≤0.95`）とその MC 検証は Exp047 の通りで、証明は厳密なため安全性は変わらない。

## 5. 次のアクション

- m_pos 初回コストの削減（ρ の安価な上界、チェックポイントを m_pos より後から始める、x=f を数回回してから warm に切り替える hybrid）。
- accept 用は場、reject 用は warm という hybrid の検証。
- 3D 16³・分布源への適用。
- 重い裾の事前検出（maxW/T_ref）と RR/分割。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\048-certificate-optimization\src\main.cpp" -o "build\exp048.exe"
& "build\exp048.exe"
```

トップレベル CMakeLists に `exp048` を追加済み。実行時間は約 2 秒。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: <https://github.com/lagmajin/nuclear-transport-research/issues/2>
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp044 [../044-rho-boundary-scaling/README.md]、Exp046 [../046-integrated-stopping-rule/README.md]、Exp047 [../047-certified-scan-loop/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: <https://github.com/lagmajin/nuclear-transport-research/pull/3>。
- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
