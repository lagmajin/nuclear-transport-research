# Exp038 — 3D 非分離媒質での零初期化 Jacobi 残差補正（16×16×16 vs dense exact）

- 日付: 2026-12-23
- 状態: 完了（3D 16×16×16 = N=4096、6 方向モデル、S=5 seeds × H=20,000 = pooled 100,000）。
- 分類ラベル:
  - 方向バイアス推定量は **B（不偏推定）**（重み補正 `(1/6)/q`、q>0 支持）。exact は **B かつゼロ分散**。
  - 零初期化の非負性は **A 相当**: `f^m=Σ_{j<m}K^j b ≥0`。支持 `q>0` は波が x 方向を覆う **m≥m_pos=16** 以降（m=15 は support FAIL）。

---

## 1. 目的と手法

Exp036/037（2D 32×32・64×64）で零初期化 high-iteration Jacobi が dense exact を総時間で圧倒した。本実験はこれを **3D 非分離媒質**へ拡張する。

- 3D 16×16×16、`a(x,y,z)=a_layer(y)+0.15·[x=10]`（層状 a(y): 外 4 行 0.20、中 0.10、バリアスラブ x=10 b=0.15）、source (8,8,8)。
- 6 方向モデル: 各ノードで 6 方向を一様アナログ（1/6）。離散随伴 `L=I−K`, `(K f)_i=(s_i/6)Σ_{6 nbr} f`, `b_i=s_i/6`（x=gx の右退出面のみ）。
- 零初期化 `f^0=0, f^{m+1}=K f^m+b`。非負性は 2D と同じ（`K≥0, b≥0`）。波が右面 x=gx から伝播し x=1 まで届く **m_pos=16** で全ノード厳密正・支持 OK。
- MC: 6 方向 dir bias `q ∝ max(I_neighbor,0)`（右退出 imp=1）、重み `w*=(1/6)/q`。S=5×H=20k=pooled 100k。`T=setup+H_needed·us/root`。

## 2. 結果（生データ `results/exp038-zero-start-3d.txt`）

### 2.1 決定論的検証（16×16×16, N=4096, T_ref=3.623608e-04）

- タイミング: **Jacobi step=13.471 µs**、**dense setup=1622630.7 µs (≈1.62 s)**。
- 零初期化の正値性: **m_pos=16**（min=8.107e-15、m≥16 はすべて正）、m=15 は nonpos>0/support minQ=0（FAIL）。
- 閾値: m(1e-4)=**49**, m(1e-6)=**79**, m(1e-10)=**140**, m(1e-14)=**205**（すべて m_pos より大、追加の admissible 調整不要）。
- 場診断（全 support OK）:

| m | max\|I−T\| | minRaw | min q (support) | support |
|---|---|---|---|---|
| 16 (m_pos) | 1.464e-02 | 8.107e-15 | 2.400e-04 | OK |
| 49 (1e-4) | 9.059e-05 | 1.369e-09 | 2.538e-02 | OK |
| 79 (1e-6) | 9.306e-07 | 2.634e-09 | 2.542e-02 | OK |
| 140 (1e-10) | 8.888e-11 | 2.730e-09 | 2.542e-02 | OK |
| 205 (1e-14) | 8.852e-15 | 2.730e-09 | 2.542e-02 | OK |

### 2.2 setup コスト（dense exact との比較）

| tol | m zero | zero setup µs | dense setup µs | dense/zero |
|---|---|---|---|---|
| 1e-4 | 49 | 660.08 | 1622630.70 | **2458×** |
| 1e-6 | 79 | 1064.21 | 1622630.70 | **1525×** |
| 1e-10 | 140 | 1885.94 | 1622630.70 | **860×** |
| 1e-14 | 205 | 2761.56 | 1622630.70 | **588×** |

### 2.3 MC（16×16×16, S=5×H=20k = pooled 100k）

| method | mean | SE | z(pooled) | z per-seed [min,max] | coll/root | us/root | FOM | check |
|---|---|---|---|---|---|---|---|---|
| ImplicitCapture | 3.5108e-4 | 1.2119e-5 | -0.931 | [-2.081, 0.516] | 96.503 | 1.672 | 5.020e3 | OK |
| DirBias-zero(m=49,1e-4) | 3.6234e-4 | 4.7960e-8 | -0.340 | [-1.664, 1.454] | 29.836 | 0.796 | 7.167e8 | OK |
| DirBias-zero(m=79,1e-6) | 3.6236e-4 | 1.2025e-9 | 0.057 | [-1.126, 0.809] | 30.075 | 0.806 | 1.127e12 | OK |
| **DirBias-zero(m=140,1e-10)** | 3.6236e-4 | 3.4793e-13 | -0.553 | [-1.128, 0.389] | 30.079 | 0.748 | **1.451e19** | OK |
| DirBias-zero(m=205,1e-14) | 3.6236e-4 | 4.4725e-17 | -0.611 | [-1.118, 0.403] | 30.079 | 0.818 | **8.023e26** | OK |
| DirBias-exact | 3.6236e-4 | 0 | 0.000 | [0, 0] | 30.079 | 0.793 | **inf** | OK(zero-var) |

**全手法 |z|≤3（ALL OK）**。3D では IC も 100k で検証成功（coll 96.5/root、T_ref=3.62e-4 と比較的深くないため）。

### 2.4 経路重みの裾（pooled 100k）

| method | q50 | q90 | q99 | q99.9 | max | top0.1% share |
|---|---|---|---|---|---|---|
| ImplicitCapture | 6.6470e-6 | 6.4809e-3 | 7.1790e-2 | 1.8530e-1 | 3.4868e-1 | 0.0610 |
| DirBias-zero(m=49,1e-4) | 3.5806e-4 | 3.7653e-4 | 4.2225e-4 | 5.0228e-4 | 8.6127e-4 | 0.0015 |
| DirBias-zero(m=79,1e-6) | 3.6226e-4 | 3.6265e-4 | 3.6387e-4 | 3.6645e-4 | 3.7528e-4 | 0.0010 |
| DirBias-zero(m=140,1e-10) | 3.6236e-4 | 3.6236e-4 | 3.6236e-4 | 3.6236e-4 | 3.6237e-4 | 0.0010 |
| DirBias-zero(m=205,1e-14) | 3.6236e-4 | 3.6236e-4 | 3.6236e-4 | 3.6236e-4 | 3.6236e-4 | 0.0010 |
| DirBias-exact | 3.6236e-4 | 3.6236e-4 | 3.6236e-4 | 3.6236e-4 | 3.6236e-4 | 0.0010 |

### 2.5 前処理込み同一精度総時間 T（µs）

| method | setup µs | T(rel 1e-2) | T(rel 1e-3) | T(rel 1e-4) | H_needed(1e-4) |
|---|---|---|---|---|---|
| ImplicitCapture | 0 | 1.992e6 | 1.992e8 | 1.992e10 | 1.192e10 |
| DirBias-zero(m=49,1e-4) | 660.08 | **6.744e2** | 2.055e3 | 1.402e5 | 175193 |
| DirBias-zero(m=79,1e-6) | 1064.21 | 1.065e3 | **1.066e3** | **1.154e3** | 111 |
| DirBias-zero(m=140,1e-10) | 1885.94 | 1.887e3 | 1.887e3 | 1.887e3 | 1 |
| DirBias-zero(m=205,1e-14) | 2761.56 | 2.762e3 | 2.762e3 | 2.762e3 | 1 |
| DirBias-exact | 1622630.70 | 1.623e6 | 1.623e6 | 1.623e6 | 1 |

- 最適 m は目標精度で変わる: rel 1e-2 は m=49 (674.4µs)、rel 1e-3/1e-4 は m=79 (1065/1154µs; H_needed=111)。
- **rel 1e-4 で dense exact 1.623e6 µs に対し 1154 µs（1406× 高速）**、m=140 でも 1887µs（860×）。dense setup 1.62s の 3D 直接解法を ~1ms の反復で代替できる。
- IC は rel 1e-4 で 1.99e10µs（H_needed 1.19e10）と非実用 → 方向バイアスが必須。

## 3. 解釈

- **3D 非分離でも零初期化 Jacobi の正値・支持・高精度・総時間優位が成立**: `K≥0,b≥0` の証明は次元に依存せず、m_pos=gx=16。閾値 m(1e-10)=140 は 3D 16³ で 2D 32×32 (165) より少ない（3D は 6 方向で拡散/吸収が強く ρ(K) が小さい）。
- **setup 優位は 2D 64×64 の 175× から 3D 16³ で 1406× へ拡大**: dense solve のコストは 3D 構造で大きく（N=4096 で 1.62s vs 2D 0.47s）、反復法は O(m·N) で安価。**高次元・大規模ほど反復ゼロ初期化 Jacobi が有利**。
- **3D では IC も 100k で不偏に収束**（z=-0.93）: T_ref=3.62e-4 と深部が浅く、重み裾が 2D 64×64（q50 2e-60）ほど極端でない。ただし FOM 5e3 に対し zero(m=140) は 1.45e19（~2.9e15 倍）。
- **最適 m は精度依存**: 低精度では setup の小さい m=49、rel 1e-3/1e-4 では m=79（H_needed=111）が m=140（setup 1886µs）より総時間で勝つ。高精度場の選び方は「最悪誤差最小」ではなく「setup+H_needed·us/root 最小」で選ぶべき。

## 4. 失敗・限界・未解決

- **事後検証 (Exp043)**: 3D 16³ の同配置で ρ(M2) を計算し、**全 9 場（const/linear/zero m=49..205/exact）が ρ<1（発散 0）** と確認。**本実験の最適 m=79 は ρ=0.870 で有限分散が保証され、sd_MC/sd_theory=0.954**。2D 64×64 では m=95 が発散（Exp042）だったのと対照的で、次元・方向数で ρ 境界が変わる。超高精度 m=205/exact は `u−T_ref²` の桁落ち床のため理論 sd が過大（Exp043 §2）。
- **m<m_pos=16 はゼロノードで support FAIL**（使用しない）。pre-wave m=15 は minQ=0。
- 3D は 16×16×16（N=4096）のみ。より大規模 3D（24³=13824, 32³=32768）では dense 参照が非現実的（N³）になり、反復参照や分離参照が必要。
- dense setup 1.62s（N=4096, 134MB）。単回計測だが相対優位は安定。
- source center・単一バリアスラブ・層状 a(y) のみ。分布源・複数バリア・高吸収（ρ→1）は未検証。
- H_needed は 100k サンプルの相対分散推定に基づく外挿。m=79 の H_needed(1e-4)=111 は相対分散からの推定。
- 3D 6 方向モデル（等方的な a(y)+x バリア）であり、非等方散乱・角度依存は未モデル化。
- タイミング変動（Jacobi step 13.5µs、dense 1.62s は単回）。

## 5. 次のアクション

- より大きな 3D 格子の反復零初期化 Jacobi scaling（参照は反復/分離で代替）。
- 非負性を保つ加速（Chebyshev 半反復など）で m を削減。
- 分布源・複数バリア・高吸収媒質での m_pos/m_needed スケーリング。
- Issue #2（残差からの分散悪化予測指標）の検証（次フェーズ Exp039 候補）。
- PR #3（Exp034 二択過程補助検証）のリベース後レビュー。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\038-zero-start-3d\src\main.cpp" -o "build\exp038.exe"
& "build\exp038.exe"
```

トップレベル CMakeLists に `exp038` を追加済み。seed `baseSeed=20261223` + 101×(seed index+1)、S=5, H=20,000（pooled 100,000）。

## 7. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp037 [../037-zero-start-64-scaling/README.md]、Exp036 [../036-zero-start-jacobi/README.md]、Exp035 [../035-jacobi-positivity-high-accuracy/README.md]。
- GitHub Issues/PR: Issue #1, Issue #2, PR #3: [../../docs/02-roadmap.md](../../docs/02-roadmap.md)。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error`（新規引用の追加なし）。
