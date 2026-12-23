# Exp035 — Jacobi 残差補正の非負性・支持の保証と正値場の高精度化

- 日付: 2026-12-23
- 状態: 完了（32×32 非分離バリア媒質、S=5 seeds × H=20,000 = pooled 100,000、m=30/66/139/256 と exact を比較）。番号について: PR #3 が Exp034 を使用しているため、本実験は Exp035 として登録。
- 分類ラベル:
  - 方向バイアス推定量は **B（不偏推定）**（重み補正 `0.25/q`、q>0 支持）。exact は **B かつゼロ分散**。
  - 場そのものは決定論的反復近似（近似 C 的な場）だが、推定量の期待値は B。
  - **非負性・支持条件は代数的保証（A 相当の定理）+ 数値確認**: `K≥0, b≥0, f^0>0` よりすべての Jacobi 反復で `f^m>0` と `min q>0` が成り立つ（MG の粗補正と対照的）。

---

## 1. 目的と数学的設定

Exp032/033 で MG 補正場は 32×32 の有用域で負値ノードを持ち（np=384）、正値修復（floor/damped/cpos/mixture）はいずれも FOM を大きく失った。一方 **Jacobi 残差補正は全反復で正値**であることが観測された（Exp032）。本実験では:

1. その非負性・支持を**代数的に証明**し、全反復 m=0..300 で数値確認する。
2. 正値場を高精度化（m=30→66→139→256）し、FOM・経路重みの裾・前処理込み同一精度総時間 T を MC で比較する。

### 非負性・支持の証明（A 相当）

離散随伴方程式を `L f = b` と書く。ここで `L = I − K`、
`(K f)_i = (s_i/4) Σ_{j~i} f_j`（`s_i = 1 − a_i > 0`）、`b_i = s_i/4`（`x = gx` の右退出境界のみ）それ以外 0。よって **`K ≥ 0`（全要素非負）、`b ≥ 0`**。

Jacobi 反復は
```
f^{m+1} = f^m − (L f^m − b) = K f^m + b.
```
初期値 `f^0 = I0`（yavg サロゲート、`min I0 = 2.107e-13 > 0`）が厳密に正なら、`K≥0, b≥0` より帰納的に `f^m ≥ 0`。さらに格子は連結で各ノードに隣接があり `f^m>0` なら `(K f^m)_i>0`、`b_i≥0` なので **`f^m > 0`（全ノード厳密正）がすべての m で成り立つ**。

支持条件: 各ノードで正ペイオフ遷移（内部遷移先はすべて `T>0`、右退出は利得 1）への方向確率は `q_d = imp_d / Σ imp > 0`（`imp_d>0`）。よって **`min q > 0` がすべての m で成立**し、floor・damping・mixture などの正値修復は不要。

収束: `||K||_∞ = max_i (s_i/4)·(#neighbors_i) ≤ max_i s_i ≤ 0.9 < 1` より `K` は縮小写像で、`f^m → f* = (I−K)^{-1}b = T`。誤差は単調に減少する。

（対照: MG の V サイクル近似逆作用素は非負でなく、Exp032/033 で c=2..8 の全域で負値ノードを生じた。）

## 2. 結果（生データ `results/exp035-jacobi-positive.txt`）

### 2.1 決定論的検証（32×32, source (16,16), T_ref=8.089838e-6）

- **positivity scan m=0..300**: 全反復の最小値 = **2.107e-13**、非正値ノードを持つ反復 = **0**（代数的保証と一致）。
- 閾値到達反復: m(1e-3)=13, m(1e-4)=30, m(1e-6)=66, m(1e-10)=139, m=256 err=5.551e-16。
- タイミング: Jacobi step=3.419 µs, basis+field(yavg) setup=1019.17 µs, dense setup=14225.85 µs。
- 場診断・支持（全フィールド support OK）:

| field | max\|I−T\| | minRaw | nonpos | min q (support) | support |
|---|---|---|---|---|---|
| yavg(I0) | 8.641e-03 | 2.107e-13 | 0 | 6.035e-02 | OK |
| Jacobi m=30 (1e-4) | 9.066e-05 | 2.500e-13 | 0 | 5.272e-02 | OK |
| Jacobi m=66 (1e-6) | 8.968e-07 | 2.231e-13 | 0 | 5.305e-02 | OK |
| Jacobi m=139 (1e-10) | 9.852e-11 | 2.200e-13 | 0 | 5.305e-02 | OK |
| Jacobi m=256 | 5.551e-16 | 2.203e-13 | 0 | 5.305e-02 | OK |
| exact(T) | 0.000e+00 | 2.203e-13 | 0 | 5.305e-02 | OK |

### 2.2 MC（32×32, S=5 seeds × H=20k = pooled 100k）

| method | mean | SE | z(pooled) | z per-seed [min,max] | coll/root | us/root | FOM | check |
|---|---|---|---|---|---|---|---|---|
| ImplicitCapture | 7.8258e-6 | 7.8627e-7 | -0.336 | [-2.061, 0.549] | 319.354 | 3.583 | 2.765e2 | OK |
| DirBias-yavg | 8.0805e-6 | 8.1632e-9 | -1.141 | [-1.980, 1.738] | 51.382 | 1.167 | 8.396e6 | OK |
| DirBias-Jacobi(1e-4) | 8.0904e-6 | 6.9901e-10 | 0.800 | [-0.588, 1.570] | 50.644 | 1.083 | 1.237e9 | OK |
| DirBias-Jacobi(1e-6) | 8.0899e-6 | 1.1383e-10 | 0.375 | [-0.168, 0.545] | 50.827 | 1.118 | 4.520e10 | OK |
| **DirBias-Jacobi(1e-10)** | 8.0898e-6 | 7.5978e-14 | -0.232 | [-1.274, 1.378] | 50.861 | 1.091 | **1.040e17** | OK |
| DirBias-Jacobi(m=256) | 8.0898e-6 | 1.2497e-19 | -0.699 | [-1.673, 1.009] | 50.861 | 1.089 | 3.847e28 | OK |
| DirBias-exact | 8.0898e-6 | 0 | 0.000 | [0, 0] | 50.861 | 1.181 | **inf** | OK(zero-var) |

全手法 |z|≤3（ALL OK）。FOM は m とともに単調増加: yavg 8.4e6 → m=30 1.24e9 → m=66 4.5e10 → m=139 1.04e17 → m=256 3.8e28 → exact inf。

### 2.3 経路重みの裾（pooled 100k）

| method | q50 | q90 | q99 | q99.9 | max | top0.1% share |
|---|---|---|---|---|---|---|
| DirBias-yavg | 8.5356e-6 | 1.0962e-5 | 1.2361e-5 | 1.3722e-5 | 1.6133e-5 | 0.0018 |
| DirBias-Jacobi(1e-4) | 8.0572e-6 | 8.3676e-6 | 8.7530e-6 | 9.1343e-6 | 1.0217e-5 | 0.0011 |
| DirBias-Jacobi(1e-6) | 8.0796e-6 | 8.1310e-6 | 8.2278e-6 | 8.3605e-6 | 8.8598e-6 | 0.0010 |
| DirBias-Jacobi(1e-10) | 8.0898e-6 | 8.0899e-6 | 8.0899e-6 | 8.0901e-6 | 8.0916e-6 | 0.0010 |
| DirBias-Jacobi(m=256) | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 0.0010 |
| DirBias-exact | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 0.0010 |

重みの最大値は yavg 1.61e-5 → m=30 1.02e-5 → m=66 8.86e-6 → m=139 8.092e-6（exact 8.0898e-6）へ単調に収縮。

### 2.4 前処理込み同一精度総時間 T（µs; T=setup+H_needed·us/root）

setup には I0 構築（basisUs）を Jacobi 変種に含めた。

| method | setup µs | T(rel 1e-2) | T(rel 1e-3) | T(rel 1e-4) | H_needed(1e-4) |
|---|---|---|---|---|---|
| ImplicitCapture | 0 | 3.616e7 | 3.616e9 | 3.616e11 | 1.009e11 |
| DirBias-yavg | 1019.17 | 2.211e3 | 1.201e5 | 1.191e7 | 1.021e7 |
| DirBias-Jacobi(1e-4) | 1121.75 | **1.130e3** | 1.931e3 | 8.198e4 | 7.465e4 |
| DirBias-Jacobi(1e-6) | 1244.84 | 1.246e3 | **1.267e3** | 3.458e3 | 1.980e3 |
| **DirBias-Jacobi(1e-10)** | 1494.44 | 1.496e3 | 1.496e3 | **1.496e3** | **1** |
| DirBias-Jacobi(m=256) | 1894.49 | 1.896e3 | 1.896e3 | 1.896e3 | 1 |
| DirBias-exact | 14225.85 | 1.423e4 | 1.423e4 | 1.423e4 | 1 |

- 目標相対精度ごとに最適 m が変わる: **rel 1e-2 は m=30 (1.130e3 µs)、rel 1e-3 は m=66 (1.267e3 µs)、rel 1e-4 は m=139 (1.496e3 µs)**。
- **m=139 は rel 1e-4 で H_needed=1**（相対 SE 9.4e-9 < 1e-4）を達成し、dense exact (14225.85 µs) より **9.5 倍速い**。yavg (1.191e7 µs) より約 **8.0e3 倍**、m=30 (8.198e4 µs) より約 **55 倍**速い。
- m=256 は err 5.55e-16 でほぼ機械精度だが setup 1894µs と m=139 より高コスト。

## 3. 解釈

- **Jacobi 残差補正は「無条件に正値・支持」**: `K≥0, b≥0` より全反復で厳密正（数値でも m=0..300 で np=0、min 2.1e-13）。MG の負値問題は粗補正の非非負性に起因し、Jacobi には存在しない。正値修復（Exp030/032/033）は Jacobi には不要。
- **高精度化の効果が大きい**: 誤差を 1e-4→1e-10 に下げるだけで FOM が 1.2e9→1.0e17（~8e7 倍）に改善し、重み最大値が exact 近くまで収縮。rel 1e-4 では m=139 の 1 サンプルで目標精度に達する（相対 SE 9.4e-9）。
- **総時間の最適点**: 前処理込み総時間は目標精度で最適 m が変わる（1e-2:m=30、1e-3:m=66、1e-4:m=139）。高精度 Jacobi は dense exact の setup 14226µs を 139 ステップ 407µs（+ basis 1019µs）で置き換え、rel 1e-3/1e-4 で dense exact を上回る。loose accuracy (1e-2) では dense exact は遅く、yavg も m=30 より遅い。
- **MG との関係**: MG は反復数で勝つが (a) 正値性を壊す、(b) setup 償却が必要、(c) V-cycle 比 ~6 で per-RHS 利得が小さい。32×32 非分離バリアでは **十分な反復数の Jacobi 残差補正（正値・サポート・高精度）が最も実用的**。
- **次の改善余地**: I0 構築（basisUs 1019µs）が Jacobi setup の大部分を占める。`f^0=0`（非負）から Jacobi を開始すれば basis を省ける可能性がある（収束は遅くなるが、basis 1019µs に対し追加反復 ~数十ステップ×3.4µs で有利かも）。ただし `f^0=0` では初期の数反復でゼロノードが残り支持条件に注意が必要（十分反復すれば全ノード正）。次実験候補。

## 4. 失敗・限界・未解決

- **2D・単一バリア (32×32)・source center のみ**。3D・64×64・複数バリア・分布源は未検証。
- `f^0=0` からの零初期化 Jacobi（basis 省略）は未検証。I0 構築コスト 1019µs が Jacobi 総時間の支配項。
- H_needed は 100k サンプルの相対分散推定に基づく外挿。m=139 の相対 SE 9.4e-9 は 1e-4 目標に対し余裕が大きいが、更に高精度（1e-6 等）ではより大きな m が必要。
- タイミング変動（Jacobi step 2.2–3.4µs、dense setup 10.7–14.2ms、basis 0.97–1.02ms）で T の絶対値は実行ごとに変わる。相対比較（m=139 vs dense exact で ~10 倍）は安定。
- Exp031–033 の MG setup には I0 構築（basis）を別計上していない。MG vs Jacobi の crossover K は共通 basis が両辺で相殺されるため影響しないが、絶対 T の比較では本実験のように basis を含める必要がある（透明性のため記録）。
- 高精度 Jacobi は残差の縮小率（ρ(K)≈0.9）に依存。より大規模・高吸収で ρ→1 に近づくと m が増える（Krylov/Chebyshev 加速の余地）。

## 5. 次のアクション

- `f^0=0` 零初期化 Jacobi（basis 省略）の非負性・支持・総時間検証。
- 64×64・3D 非分離での Jacobi 高精度化と total-time crossover（dense exact との比較）。
- Chebyshev/前処理付き残差補正で ρ の影響を減らす（非負性を保つか要検証）。
- Issue #2（残差からの分散悪化予測指標）の計画立案・検証（次テーマ候補）。
- PR #3（Exp034: 二択過程の支持と二次モーメント補助検証）のリベース後レビュー。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\035-jacobi-positivity-high-accuracy\src\main.cpp" -o "build\exp035.exe"
& "build\exp035.exe"
```

トップレベル CMakeLists に `exp035` を追加済み。seed `baseSeed=20261223` + 101×(seed index+1)、S=5, H=20,000（pooled 100,000）。

## 7. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp032 [../032-positivity-mg-amortization/README.md]（MG の負値と Jacobi 正値）、Exp033 [../033-mixture-support-control/README.md]（支持と heavy-tail）、Exp030（正値保持）、Exp027（支持条件）。
- GitHub Issues/PR: Issue #1（混合分布提案）、PR #3（Exp034 二択過程補助検証）、Issue #2（残差から分散悪化予測の研究方針案）: [../../docs/02-roadmap.md](../../docs/02-roadmap.md)。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error`（新規引用の追加なし）。
