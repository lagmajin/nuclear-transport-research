# Exp036 — 零初期化（f⁰=0）Jacobi 残差補正による yavg 基底構築コストの省略

- 日付: 2026-12-23
- 状態: 完了（32×32 非分離バリア媒質、S=5 seeds × H=20,000 = pooled 100,000、高 H 再検証 pooled 500,000）。
- 分類ラベル:
  - 方向バイアス推定量は **B（不偏推定）**（重み補正 `0.25/q`、q>0 支持）。exact は **B かつゼロ分散**。
  - 零初期化の非負性は **A 相当の代数的事実**: `f^m=Σ_{j<m}K^j b ≥0`。ただし**厳密正・支持 q>0 は右境界からの波が格子を覆う m≥m_pos 以降**（本モデル m_pos=32）。m<m_pos はゼロノードがあり支持条件 FAIL（MC では使用しない）。
  - 低精度 m=54 場は重みの裾がやや重く、100k で pooled z=+3.18 と |z|≤3 を外したが、高 H 500k 再検証で z=−1.076 (OK) → 統計揺らぎ（有限サンプル）と確認。

---

## 1. 目的と数学的設定

Exp035 で高精度 Jacobi 残差補正（正値・支持保証）が 32×32 で最も実用的と分かったが、setup の主コストは yavg サロゲート `I0` の基底構築 `basisUs`（617–1019 µs）だった。本実験では零初期化 `f^0=0` から同じ Jacobi 反復を始め、basis 構築を完全に省略できるか検証する。

- `L=I−K`, `K≥0`, `b≥0`（右境界のみ）。零初期化 Jacobi:
  ```
  f^0=0,  f^{m+1}=K f^m + b = Σ_{j=0}^{m} K^j b ≥ 0.
  ```
- `f^m` は非負だが、右境界 `x=gx` から波が伝播するまでゼロノードが残る。本モデルでは **m_pos=32** で初めて全ノード厳密正（`min>0`, `nonpos=0`）となり、支持 `min q>0` が成立。`m<32` は support FAIL。
- 誤差: `T − f^m = K^m T`（I0 開始より初期誤差が大きい分、同精度到达に ~20–26 ステップ多く必要）。その代わり basisUs を払わない。

## 2. 結果（生データ `results/exp036-zero-start.txt`）

### 2.1 決定論的検証（32×32, source (16,16), T_ref=8.089838e-6）

- タイミング: Jacobi step=4.272 µs, basis+field(yavg) setup=745.13 µs, dense setup=10215.20 µs。
- 零初期化の正値性: **m_pos=32**（初の全ノード厳密正）、m≥32 はすべて正（min over m≥32 = 3.490e-23）。**m=31 は min=0, nonpos=32, support minQ=0（FAIL）**。
- 閾値到達反復:
  - zero-start: m(1e-4)=**54**, m(1e-6)=**91**, m(1e-10)=**165**, m(1e-14)=**239**
  - I0-start: m(1e-4)=30, m(1e-6)=66, m(1e-10)=139, m(1e-14)=213
- 零初期化 選択場の診断（全 support OK）:

| m | max\|I−T\| | minRaw | nonpos | min q (support) | support |
|---|---|---|---|---|---|
| 32 (m_pos) | 1.712e-03 | 3.490e-23 | 0 | 6.705e-05 | OK |
| 54 (1e-4) | 9.652e-05 | 5.792e-16 | 0 | 3.461e-02 | OK |
| 91 (1e-6) | 9.126e-07 | 9.852e-14 | 0 | 5.305e-02 | OK |
| 165 (1e-10) | 9.033e-11 | 2.198e-13 | 0 | 5.305e-02 | OK |
| 239 (1e-14) | 9.140e-15 | 2.203e-13 | 0 | 5.305e-02 | OK |
| I0-start m=139 (1e-10) | 9.852e-11 | 2.200e-13 | 0 | 5.305e-02 | OK |

### 2.2 setup コスト削減（同一誤差閾値）

| tol | m zero | zero setup µs | m I0 | I0 setup µs (incl basis) | saving µs |
|---|---|---|---|---|---|
| 1e-4 | 54 | 230.69 | 30 | 873.29 | **642.60** |
| 1e-6 | 91 | 388.75 | 66 | 1027.08 | **638.33** |
| 1e-10 | 165 | 704.88 | 139 | 1338.94 | **634.06** |
| 1e-14 | 239 | 1021.01 | 213 | 1655.07 | **634.06** |

→ basis 構築 ~745µs に対し追加反復は ~24–26 ステップ (~110µs)。**正味 ~634–643 µs の setup 削減**（全閾値でほぼ一定）。

### 2.3 MC（32×32, S=5 seeds × H=20k = pooled 100k）

| method | mean | SE | z(pooled) | z per-seed [min,max] | coll/root | us/root | FOM | check |
|---|---|---|---|---|---|---|---|---|
| ImplicitCapture | 7.8258e-6 | 7.8627e-7 | -0.336 | [-2.061, 0.549] | 319.354 | 3.439 | 2.880e2 | OK |
| DirBias-yavg | 8.0805e-6 | 8.1632e-9 | -1.141 | [-1.980, 1.738] | 51.382 | 1.074 | 9.123e6 | OK |
| DirBias-zero(1e-4) | 8.1119e-6 | 6.9362e-9 | **3.181** | [0.142, 2.866] | 49.115 | 1.095 | 1.249e7 | **CHECK FAILED (100k)** |
| DirBias-zero(1e-6) | 8.0898e-6 | 2.4157e-10 | -0.060 | [-0.383, 0.392] | 50.798 | 1.112 | 1.009e10 | OK |
| **DirBias-zero(1e-10)** | 8.0898e-6 | 9.1453e-14 | -0.414 | [-1.406, 1.269] | 50.861 | 1.064 | **7.353e16** | OK |
| DirBias-zero(1e-14) | 8.0898e-6 | 1.9784e-17 | -0.821 | [-1.715, 0.981] | 50.861 | 1.109 | **1.507e24** | OK |
| DirBias-I0(1e-10) | 8.0898e-6 | 7.5978e-14 | -0.232 | [-1.274, 1.378] | 50.861 | 0.932 | 1.217e17 | OK |
| DirBias-exact | 8.0898e-6 | 0 | 0.000 | [0, 0] | 50.861 | 1.241 | **inf** | OK(zero-var) |

**高 H 再検証（S=5 × H=100,000 = pooled 500,000、fresh seeds）**:

| method | mean | SE | z(pooled) | z per-seed [min,max] | coll/root | us/root | max weight | check |
|---|---|---|---|---|---|---|---|---|
| DirBias-zero(1e-4) | 8.0864e-6 | 3.1636e-9 | **-1.076** | [-1.062, 0.546] | 49.046 | 1.086 | 2.3628e-4 | **OK** |
| DirBias-yavg | 8.0918e-6 | 3.6403e-9 | 0.525 | [-1.666, 1.160] | 51.310 | 1.062 | 1.9881e-5 | OK |

→ zero(1e-4) の 100k での z=+3.18 は、重い重み裾（max weight 1.18e-4 @100k, 2.36e-4 @500k）による有限サンプル揺らぎで、高 H では不偏（|z|≤1.08）。m=54 は min=5.8e-16 と重要度の dynamic range が大きく重みの裾が重い。より高反復の zero(1e-6)/(1e-10) は裾が軽く 100k で安定。

### 2.4 経路重みの裾（pooled 100k）

| method | q50 | q90 | q99 | q99.9 | max | top0.1% share |
|---|---|---|---|---|---|---|
| DirBias-yavg | 8.5356e-6 | 1.0962e-5 | 1.2361e-5 | 1.3722e-5 | 1.6133e-5 | 0.0018 |
| DirBias-zero(1e-4) | 7.5341e-6 | 1.0116e-5 | 1.6297e-5 | 2.8191e-5 | 1.1804e-4 | 0.0048 |
| DirBias-zero(1e-6) | 8.0678e-6 | 8.1648e-6 | 8.3903e-6 | 8.7712e-6 | 1.0489e-5 | 0.0011 |
| DirBias-zero(1e-10) | 8.0898e-6 | 8.0899e-6 | 8.0899e-6 | 8.0901e-6 | 8.0923e-6 | 0.0010 |
| DirBias-zero(1e-14) | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 0.0010 |
| DirBias-I0(1e-10) | 8.0898e-6 | 8.0899e-6 | 8.0899e-6 | 8.0901e-6 | 8.0916e-6 | 0.0010 |
| DirBias-exact | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 0.0010 |

### 2.5 前処理込み同一精度総時間 T（µs, T=setup+H_needed·us/root）

| method | setup µs | T(rel 1e-2) | T(rel 1e-3) | T(rel 1e-4) | H_needed(1e-4) |
|---|---|---|---|---|---|
| ImplicitCapture | 0 | 3.472e7 | 3.472e9 | 3.472e11 | 1.009e11 |
| DirBias-yavg | 745.13 | 1.842e3 | 1.104e5 | 1.096e7 | 1.021e7 |
| DirBias-zero(1e-4) | 230.69 | 1.032e3 | 8.029e4 | 8.006e6 | 7.311e6 |
| **DirBias-zero(1e-6)** | 388.75 | **3.899e2** | **4.888e2** | 1.030e4 | 8918 |
| **DirBias-zero(1e-10)** | 704.88 | 7.059e2 | 7.059e2 | **7.059e2** | **1** |
| DirBias-zero(1e-14) | 1021.01 | 1.022e3 | 1.022e3 | 1.022e3 | 1 |
| DirBias-I0(1e-10) | 1338.94 | 1.340e3 | 1.340e3 | 1.340e3 | 1 |
| DirBias-exact | 10215.20 | 1.022e4 | 1.022e4 | 1.022e4 | 1 |

- 零初期化の最適点: **rel 1e-2/1e-3 は m=91 (1e-6) で T=389.9 / 488.8 µs**、**rel 1e-4 は m=165 (1e-10) で T=705.9 µs（H_needed=1）**。
- I0 開始（Exp035 相当）の rel 1e-4 1.496e3 µs から **~2.1× 高速化**、dense exact 1.022e4 µs から **~14.5× 高速化**（Exp035 の 9.5× から改善）。rel 1e-2 では 389.9 µs（yavg 1842µs の ~4.7×、dense exact 10215µs の ~26×）。
- m=54 (1e-4) は FOM 1.25e7・T(1e-4)=8.0e6 µs で実用最適ではない（裾が重い）。

## 3. 解釈

- **零初期化は basis 構築 634µs を確実に省略できる**: 追加反復 ~24–26 ステップ（~110µs）のコストを払っても、basis 745µs を避ける純利得 ~634µs。全誤差閾値でほぼ一定。
- **非負性は維持、支持は m≥m_pos=32 以降**: `f^m=Σ K^j b ≥0` は常に成立。厳密正・支持は波が格子を覆う m≥32。m=31 は nonpos=32 で support FAIL → 使用不可。目標精度 m=54/91/165/239 はいずれも m_pos より十分大きい。
- **高精度化の収益は大きい**: zero(1e-10) m=165 は SE 9.1e-14（相対 1.1e-8）、FOM 7.35e16、rel 1e-4 で 1 サンプル。I0-start と同じ精度を ~1.9× 低い setup で達成。
- **裾の注意**: 低反復 m=54 は min 5.8e-16 と dynamic range が大きく、weight max 1.18e-4 @100k（2.36e-4 @500k）と裾が重い。100k サンプルでは pooled z=3.18 と揺らぐが、500k では z=-1.08 で不偏。**低精度で止めず m≥91（1e-6 以下）まで反復する方が FOM/T・統計安定性の両面で良い**。
- 総合: **32×32 非分離バリアでは零初期化高反復 Jacobi（m≈91–165）が最良の実用法**（basis 不要、正値・支持保証、FOM 1e16–1e17、rel 1e-4 総時間 ~0.7ms、dense exact の ~1/14.5）。

## 4. 失敗・限界・未解決

- **m<m_pos=32 は支持 FAIL**（ゼロノード）。低 m で使う場合は不偏性が壊れる（計算しないが、使用条件として明記）。
- **m=54 (1e-4) は重量裾**: 100k で |z|>3 の統計揺らぎ（高 H 500k で解消）。H_needed(1e-4)=7.3e6 と大きく、実用最適は m=91/165。
- 零初期化の初期波伝播 m_pos は格子幅 gx に依存（本モデル 32）。より大格子では m_pos が増えるが、目標精度 m も増えるため通常は m≫m_pos。
- **2D・単一バリア (32×32)・source center のみ**。3D・64×64・分布源・複数バリアは未検証。
- タイミング変動（Jacobi step 2.0–4.3µs、basis 0.62–1.02ms、dense 10.2–14.2ms）で絶対値は実行ごとに変わる。相対傾向（zero が basis を省略し ~2× 高速）は安定。
- H_needed は 100k/500k サンプルの分散推定に基づく外挿。
- より高度な加速（Chebyshev、前処理、非負性を保つ Krylov）は未検証。K の縮小率 ρ≈0.9 で反復数が決まる。

## 5. 次のアクション

- 零初期化 Jacobi の 64×64・3D 非分離への拡張と dense exact との total-time crossover。
- 零初期化 + 非負性を保つ加速（Chebyshev 半反復など）で反復数削減。
- 分布源・複数バリア・高吸収（ρ→1）での m_pos・m_needed のスケーリング。
- Issue #2（残差からの分散悪化予測指標）の検証（次テーマ候補）。
- PR #3（Exp034 二択過程補助検証）のリベース後レビュー。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\036-zero-start-jacobi\src\main.cpp" -o "build\exp036.exe"
& "build\exp036.exe"
```

トップレベル CMakeLists に `exp036` を追加済み。seed `baseSeed=20261223` + 101×(seed index+1)（高 H 再検証は +3000+137×）、S=5, H=20,000（pooled 100,000; 高 H は H=100,000 pooled 500,000）。

## 7. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp035 [../035-jacobi-positivity-high-accuracy/README.md]（I0 開始 Jacobi の非負性保証・高精度化）、Exp033 [../033-mixture-support-control/README.md]、Exp032 [../032-positivity-mg-amortization/README.md]。
- GitHub Issues/PR: Issue #1, Issue #2, PR #3: [../../docs/02-roadmap.md](../../docs/02-roadmap.md)。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error`（新規引用の追加なし）。
