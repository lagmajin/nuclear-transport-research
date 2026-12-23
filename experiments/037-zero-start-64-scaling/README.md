# Exp037 — 零初期化 Jacobi 残差補正の 64×64 スケーリング（dense exact との総時間比較）

- 日付: 2026-12-23
- 状態: 完了（64×64 非分離バリア媒質、N=4096、S=5 seeds × H=20,000 = pooled 100,000）。
- 分類ラベル:
  - 方向バイアス推定量は **B（不偏推定）**（重み補正 `0.25/q`、q>0 支持）。exact は **B かつゼロ分散**。
  - 零初期化の非負性は **A 相当**: `f^m=Σ_{j<m}K^j b ≥0`。ただし**支持 q>0 は m≥m_pos=64 以降**。raw m(1e-4)=56 は m_pos 未満でゼロノードあり **support FAIL** → **admissible m=64 (err 3.487e-5) を使用**。
  - **ImplicitCapture は H=100k で pooled z=−3.910（per-seed [−25.6, −0.36]）と検証失敗**: 理論上は B だが重い重み裾（top0.1% share 0.9946、H_needed(rel 1e-4)≈3.06e12）のため有限サンプルで著しく過小評価。**C ではなく B の有限サンプル未収束（負の結果）として記録**。

---

## 1. 目的と手法

Exp036（32×32）で零初期化 Jacobi が basis を省略し総時間で最良となった。本実験は同じ零初期化 Jacobi を **64×64（N=4096、source (32,32)、バリア x=40 b=0.15、層状 a(y)）** に拡張し、`m_pos`・閾値反復数・setup・FOM・前処理込み総時間 T を dense exact（N=4096 直接解法）と比較し、スケーリングを確認する。

- 零初期化: `f^0=0, f^{m+1}=K f^m+b, f^m=Σ_{j<m}K^j b ≥0`。
- 支持条件: 右境界から波が全格子に届く **m≥m_pos** で全ノード厳密正・支持 OK。m<m_pos はゼロノードで support FAIL。
- raw 閾値 m が m_pos 未満の場合、**admissible m = max(mNeed, m_pos)** を採用（本実験の 1e-4 で該当）。
- MC: S=5 seeds × H=20,000 = pooled 100k、`T=setup+H_needed·us/root`（setup は m·jacStepUs、dense は solve 時間）。

## 2. 結果（生データ `results/exp037-zero-start-64.txt`）

### 2.1 決定論的検証（64×64, T_ref=2.463135e-10）

- タイミング: **Jacobi step=10.906 µs**、**dense setup=469915.5 µs (≈470 ms)**。
- 零初期化の正値性: **m_pos=64**（min=1.499e-45、m≥64 はすべて正）、m=63 は nonpos>0/support minQ=0（FAIL）。
- 閾値: raw m(1e-4)=**56 (<m_pos, support FAIL)**, m(1e-6)=**95**, m(1e-10)=**176**, m(1e-14)=**258**。
- admissible 場の診断（全 support OK）:

| m | max\|I−T\| | minRaw | min q (support) | support |
|---|---|---|---|---|
| 64 (admissible 1e-4) | 3.487e-05 | 1.499e-45 | 8.549e-07 | OK |
| 95 (1e-6) | 9.113e-07 | 3.807e-32 | 2.144e-02 | OK |
| 176 (1e-10) | 8.970e-11 | 7.226e-26 | 5.249e-02 | OK |
| 258 (1e-14) | 9.341e-15 | 3.384e-25 | 5.249e-02 | OK |

（raw m=56 は min=0/support FAIL のため MC では使用せず。）

### 2.2 setup コスト（dense exact との比較）

| tol | m zero | zero setup µs | dense setup µs | dense/zero |
|---|---|---|---|---|
| 1e-4 | 64 | 697.98 | 469915.50 | **673.2×** |
| 1e-6 | 95 | 1036.07 | 469915.50 | **453.6×** |
| 1e-10 | 176 | 1919.46 | 469915.50 | **244.8×** |
| 1e-14 | 258 | 2813.75 | 469915.50 | **167.0×** |

### 2.3 MC（64×64, S=5×H=20k = pooled 100k）

| method | mean | SE | z(pooled) | z per-seed [min,max] | coll/root | us/root | FOM | check |
|---|---|---|---|---|---|---|---|---|
| ImplicitCapture | 7.7871e-11 | 4.3085e-11 | **-3.910** | [-25.583, -0.359] | 1246.54 | 13.805 | 2.366 | **CHECK FAILED** |
| DirBias-zero(m=64,1e-4) | 2.5698e-10 | 1.5858e-11 | 0.673 | [-2.229, 0.895] | 88.984 | 1.883 | 1.395e3 | OK |
| DirBias-zero(m=95,1e-6) | 2.4648e-10 | 3.9293e-13 | 0.425 | [-1.317, 1.215] | 98.513 | 2.018 | 1.950e6 | OK |
| **DirBias-zero(m=176,1e-10)** | 2.4631e-10 | 1.4732e-15 | 0.955 | [0.111, 0.717] | 102.198 | 2.119 | **1.319e11** | OK |
| DirBias-zero(m=258,1e-14) | 2.4631e-10 | 9.1956e-19 | 1.136 | [0.177, 0.774] | 102.212 | 2.121 | **3.382e17** | OK |
| DirBias-exact | 2.4631e-10 | 0 | 0.000 | [0, 0] | 102.212 | 2.175 | **inf** | OK(zero-var) |

- 方向バイアス系 5 手法はすべて |z|≤1.14 で不偏を確認。
- **IC は z=−3.91 で検証失敗**（後述）。

### 2.4 経路重みの裾（pooled 100k）

| method | q50 | q90 | q99 | q99.9 | max | top0.1% share |
|---|---|---|---|---|---|---|
| ImplicitCapture | 2.0431e-60 | 3.2485e-25 | 2.9003e-13 | 6.4478e-09 | **1.2704e-05** | **0.9946** |
| DirBias-zero(m=64,1e-4) | 1.1462e-10 | 4.3709e-10 | 2.0358e-09 | 8.0937e-09 | 1.5523e-06 | 0.1351 |
| DirBias-zero(m=95,1e-6) | 2.1914e-10 | 3.4424e-10 | 6.4294e-10 | 1.1855e-09 | 2.1448e-08 | 0.0075 |
| DirBias-zero(m=176,1e-10) | 2.4619e-10 | 2.4680e-10 | 2.4807e-10 | 2.5007e-10 | 2.7413e-10 | 0.0010 |
| DirBias-zero(m=258,1e-14) | 2.4631e-10 | 2.4631e-10 | 2.4631e-10 | 2.4632e-10 | 2.4635e-10 | 0.0010 |
| DirBias-exact | 2.4631e-10 | 2.4631e-10 | 2.4631e-10 | 2.4631e-10 | 2.4631e-10 | 0.0010 |

- IC は q50 2e-60 と 60 桁の重み分布で、上位 0.1% が総和の 99.46% を占める。H=100k では平均が過小（7.79e-11 vs T_ref 2.46e-10）、z=−3.91。per-seed に −25.6 の seed も。**H_needed(rel 1e-4)=3.06e12** と非現実的で、方向バイアスが本質的。
- zero-start 場は m を増やすと重み裾が単調に収縮（max: 1.55e-6 → 2.14e-8 → 2.74e-10 → 2.46e-10(exact)）。

### 2.5 前処理込み同一精度総時間 T（µs, T=setup+H_needed·us/root）

| method | setup µs | T(rel 1e-2) | T(rel 1e-3) | T(rel 1e-4) | H_needed(1e-4) |
|---|---|---|---|---|---|
| ImplicitCapture | 0 | 4.226e9 | 4.226e11 | 4.226e13 | 3.061e12 |
| DirBias-zero(m=64,1e-4) | 697.98 | 7.171e6 | 7.171e8 | 7.171e10 | 3.808e10 |
| DirBias-zero(m=95,1e-6) | 1036.07 | 6.166e3 | 5.140e5 | 5.129e7 | 2.541e7 |
| **DirBias-zero(m=176,1e-10)** | 1919.46 | **1.922e3** | **1.928e3** | **2.678e3** | 358 |
| DirBias-zero(m=258,1e-14) | 2813.75 | 2.816e3 | 2.816e3 | 2.816e3 | 1 |
| DirBias-exact | 469915.50 | 4.699e5 | 4.699e5 | 4.699e5 | 1 |

- **zero-start m=176 (1e-10) が全精度で最良**: T(rel 1e-4)=**2.678e3 µs**（dense exact 4.699e5 µs の **175× 高速**、32×32 Exp036 の 14.5× から優位拡大）。T(rel 1e-2)=1.922e3 µs（dense exact の 244×）。
- m=258 (1e-14) は H_needed=1 だが setup 2814µs のため m=176 より総時間で負ける（rel 1e-4）。
- m=64 (admissible 1e-4) は重み裾が重く（max 1.55e-6, top share 0.135）T(1e-4)=7.17e10 µs → 実用上 m≥95 が望ましい。

## 3. 32×32 → 64×64 スケーリング

| 量 | 32×32 (Exp036) | 64×64 (Exp037) | 比 |
|---|---|---|---|
| m_pos | 32 | 64 | 2.0× |
| m(1e-4) raw | 54 | 56 (m_pos未満, admissible 64) | ~1.0× |
| m(1e-6) | 91 | 95 | 1.04× |
| m(1e-10) | 165 | 176 | 1.07× |
| m(1e-14) | 239 | 258 | 1.08× |
| Jacobi step | 2.0–4.3 µs | 10.9 µs | ~2.5–5× (N×4) |
| dense setup | 10.2–14.2 ms | 469.9 ms | ~33–46× (N³) |
| zero setup (1e-10) | 705 µs | 1919 µs | 2.7× |
| T(rel 1e-4) zero(1e-10) | 706 µs | 2678 µs | 3.8× |
| T(rel 1e-4) dense exact | 10215–14226 µs | 469916 µs | ~33–46× |
| dense / zero (T, 1e-4) | ~14.5× | **~175×** | 優位拡大 |

- 反復数 m は格子 4 倍でわずか ~5–8% 増（ρ(K) の増加が緩やか）。m_pos は gx に比例（2 倍）。
- dense solve の setup は O(N³) で ~40 倍に増大する一方、zero-start Jacobi setup は O(m·N) で ~2.7 倍。**大規模格子ほど零初期化 Jacobi の総時間優位が拡大**（175×）。
- 高精度場（m=176, err~9e-11）の FOM は 1.32e11（32×32 m=165 の 7.35e16 より低い）。T_ref が深部で 2.46e-10 と小さく、相対誤差が同程度でも重みの相対分散が大きいため（SE/mean=6.0e-6 vs 32×32 1.1e-8）。ただし dense exact との総時間比は改善。

## 4. 失敗・限界・未解決

- **事後検証 (Exp042)**: 64×64 で ρ(M2) を計算した結果、**m=64 (89.32), m=80 (1.868), m=95 (1.328), m=128 (1.023) は ρ≥1 で真の二次モーメントが無限**、**m=176 (0.917) と m=258 (0.897) のみ有限分散**と判明。本実験の最適 m=176 (rel 1e-3/1e-4) の結論は有限分散の根拠を持つが、低 m（64–128）の FOM/T 表の値は有限サンプルの見かけ値である。停止・選択には ρ(M2)<1 の確認が必要。
- **raw m(1e-4)=56 < m_pos=64 は support FAIL**（ゼロノード）。admissible m=64 を使用した。低精度で波到達前の場を使うと支持条件違反（不偏性破壊の恐れ）。一般に m ≥ m_pos を義務付ける必要。
- **ImplicitCapture は H=100k で |z|=3.91 失敗**: 重み分布が 60 桁（q50 2e-60, max 1.27e-5, top0.1% share 0.9946）で、有限サンプルでは平均が著しく過小。推定子は B だが H_needed(rel 1e-4)=3.06e12 と実用不能。**方向バイアスが深部浸透で必須**という負の結果。
- m=64 の zero-start 場は min 1.5e-45 と dynamic range が極端で、重み裾が重い（top share 0.135, max 1.55e-6）。m=95 以上が実用。
- **2D・単一バリア・64×64・source center のみ**。3D 非分離・128×128・分布源・複数バリアは未検証。
- dense 参照解は N=4096 の直接解法（470ms、メモリ ~134MB）。より大格子では dense 参照自体が困難（反復法/分離参照が必要）。
- タイミング変動（Jacobi step 10.9µs、dense 470ms は単回計測）。相対傾向（zero が dense より 2 桁以上速い）は安定。
- H_needed は 100k サンプルの相対分散推定に基づく外挿。
- 加速（Chebyshev、非負を保つ Krylov、前処理）は未検証。ρ(K) は 64×64 でやや増加し m が ~5–8% 増。

## 5. 次のアクション

- 零初期化 Jacobi の 3D 非分離・128×128 への拡張（dense 参照は反復/分離で代替）。
- 零初期化 + 非負性を保つ加速（Chebyshev 半反復など）で m を削減。
- m_pos の一般式（=gx）と m ≥ m_pos を強制する実装ガイド。
- Issue #2（残差からの分散悪化予測指標）の検証（次テーマ候補）。
- PR #3（Exp034 二択過程補助検証）のリベース後レビュー。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\037-zero-start-64-scaling\src\main.cpp" -o "build\exp037.exe"
& "build\exp037.exe"
```

トップレベル CMakeLists に `exp037` を追加済み。seed `baseSeed=20261223` + 101×(seed index+1)、S=5, H=20,000（pooled 100,000）。

## 7. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp036 [../036-zero-start-jacobi/README.md]（32×32 零初期化）、Exp035 [../035-jacobi-positivity-high-accuracy/README.md]、Exp033 [../033-mixture-support-control/README.md]。
- GitHub Issues/PR: Issue #1, Issue #2, PR #3: [../../docs/02-roadmap.md](../../docs/02-roadmap.md)。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error`（新規引用の追加なし）。
