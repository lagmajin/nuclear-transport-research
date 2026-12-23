# Exp033 — 遷移確率混合 q=(1−η)qg+ηq0 による支持確保の対照実験（GitHub Issue #1）

- 日付: 2026-12-23
- 状態: 完了（32×32 非分離バリア媒質、S=5 seeds × H=20,000 = pooled 100,000 histories、η=0.001/0.01/0.05）。GitHub Issue #1 の提案を実装・検証。
- 分類ラベル:
  - mixture 推定量そのものは、重みの分母に実際の混合密度 q を使い q>0 支持が確保されるため **B（不偏推定）**（exact T・Jacobi 正値場の制御で |z|≤0.94 を確認）。
  - **MG(1e-4) 場（負値 384 点）への mixture**: η=0.001 は z=−9.81、η=0.01 は z=−3.70 で **pooled |z|≤3 の MC 検証に失敗**（heavy-tail / 有限サンプル問題）。η=0.05 は pooled z=−1.995 で辛うじて通るが per-seed に −4.30、FOM 2.98e6 で yavg 以下 → 実用上は**負の結果**。
  - MG-naive (0 クランプ) は **C（バイアス、z=−9.14、FAILED）**。floor0.1% / damped / cpos / Jacobi / exact は B（|z|≤0.95）。exact はゼロ分散。

---

## 1. 目的と手法（Issue #1 の提案）

Exp031/032 の 32×32 非分離バリア媒質で MG(1e-4) 場は 384 ノード負値（support FAIL）になる。Issue #1 の提案に従い、遷移確率の混合で支持を確保する対照実験を行った:

- モデル: 32×32、層状 `a(y)`（外 8 行 0.20、中 0.10）+ バリア列 `x=20`（b=0.15）、source (16,16)。`T_ref=8.089838e-6`。
- 正の部分から正規化した誘導分布 `qg[d] = max(I_neighbor,0)/Z_pos`（右境界退出は利得 1、`Z_pos=0` なら `q0` にフォールバック）。
- 基準分布 `q0[d]=1/4`（寄与し得る全遷移に正の確率）。
- `q[d]=(1−η)qg[d]+ηq0[d]`。重みの分母には実際の混合密度 q を使う: 各ステップで `w *= 0.25/q[dir]`。源は center 固定（源抽選は変更していない）。
- η=0.001, 0.01, 0.05。S=5 seeds（baseSeed+101..505）、各 H=20,000、pooled 100,000。
- 記録: 経路重み w の q50/q90/q99/q99.9/max と top0.1% share、pooled mean/SE/z と per-seed z 範囲、支持条件 `min q`、前処理込み同一精度総時間 `T=setup+H_needed·us/root`、MG setup 1,508µs を含む crossover K。
- 比較: IC / yavg(I0) / MG-naive / floor0.1% / damped / cpos(c=1) / MG-mix η×3 / Jacobi(1e-4) / exact / **制御: exact T への mixture ×3、Jacobi 正値場への mixture η=0.001**。

## 2. 結果（生データ `results/exp033-mixture-support.txt`）

### 2.1 場・支持条件・setup（32×32）

- タイミング: MG setup **1146.6 µs**、Jacobi step 4.1420 µs、V-cycle 24.5085 µs（**5.917 step 相当**）、basis+yavg setup 1280.1 µs、dense solve setup 18681.6 µs。
- MG cycle 別 (err, min, nonpos): c=1 1.50e-3/1.90e-6/np0、c=2 4.99e-4/−4.07e-6/np360、c=3 1.81e-4/−1.43e-6/np492、**c=4 6.73e-5/−4.15e-7/np384**（使用場）、c=5..8 も負値あり（np106/2/10/36）。`cpos=1`。
- 支持条件（正ペイオフ遷移の min q）:

| field/method | min q | support |
|---|---|---|
| yavg | 6.035e-2 | OK |
| MG-naive (clamp) | **0.000e+00** | **FAIL** |
| MG-floor0.1% | 6.138e-2 | OK |
| MG-damped | 1.252e-3 | OK |
| MG-cpos (c=1) | 6.151e-2 | OK |
| **MG-mix η=0.001** | **2.500e-4 = η/4** | **OK** |
| **MG-mix η=0.01** | **2.500e-3 = η/4** | **OK** |
| **MG-mix η=0.05** | **1.250e-2 = η/4** | **OK** |
| Jacobi(1e-4) | 5.272e-2 | OK |
| exact | 5.305e-2 | OK |

→ 混合は `q≥ηq0=η/4` を満たし、局所的な支持は確実に確保される（Issue の記述通り）。

### 2.2 setup 償却 crossover（32×32）

| target | Jacobi m | Jacobi µs/field | MG c | MG µs/field | crossover K (measured setup 1146.6µs) | crossover K (setup=1508µs) |
|---|---|---|---|---|---|---|
| 1e-3 | 13 | 53.846 | 2 | 49.017 | 237.4 | 312.3 |
| 1e-4 | 30 | 124.260 | 4 | 98.034 | **43.7** | **57.5** |
| 1e-6 | 66 | 273.372 | 9 | 220.577 | **21.7** | **28.6** |

Exp031 の setup 1508µs を使うと、同一作用素で RHS を **1e-4 で 58 回以上、1e-6 で 29 回以上、1e-3 で 313 回以上**変えると MG が Jacobi を上回る（本実行の V-cycle 比 5.917。タイミング変動に注意）。

### 2.3 MC（32×32, S=5 × H=20k = pooled 100k）

| method | mean | SE | z(pooled) | z per-seed [min,max] | coll/root | us/root | FOM | check |
|---|---|---|---|---|---|---|---|---|
| ImplicitCapture | 7.8258e-6 | 7.8627e-7 | -0.336 | [-2.061, 0.549] | 319.35 | 5.545 | 1.787e2 | OK |
| DirBias-yavg | 8.0805e-6 | 8.1632e-9 | -1.141 | [-1.980, 1.738] | 51.38 | 1.258 | 7.787e6 | OK |
| DirBias-MG-naive | 8.0331e-6 | 6.2067e-9 | **-9.136** | [-7.709, -1.741] | 50.29 | 1.163 | 1.440e7 | **CHECK FAILED** |
| DirBias-MG-floor0.1% | 8.0070e-6 | 8.7695e-8 | -0.945 | [-0.654, 0.051] | 554.47 | 13.660 | 6.103e3 | OK |
| DirBias-MG-damped | 8.0848e-6 | 8.1226e-9 | -0.622 | [-2.008, 2.024] | 51.38 | 1.160 | 8.544e6 | OK |
| DirBias-MG-cpos | 8.0952e-6 | 2.8260e-8 | 0.189 | [-0.956, 1.297] | 76.20 | 1.781 | 4.607e5 | OK |
| **DirBias-MG-mix η=0.001** | 8.0269e-6 | 6.4133e-9 | **-9.808** | [-9.432, -2.407] | 50.35 | 1.379 | 1.136e7 | **CHECK FAILED** |
| **DirBias-MG-mix η=0.01** | 8.0531e-6 | 9.9497e-9 | **-3.697** | [-5.825, -0.571] | 50.78 | 1.375 | 4.763e6 | **CHECK FAILED** |
| **DirBias-MG-mix η=0.05** | 8.0641e-6 | 1.2894e-8 | -1.995 | **[-4.301, 0.419]** | 52.84 | 1.314 | 2.977e6 | OK (marginal) |
| DirBias-Jacobi(1e-4) | 8.0904e-6 | 6.9901e-10 | 0.800 | [-0.588, 1.570] | 50.64 | 1.130 | **1.185e9** | OK |
| DirBias-exact | 8.0898e-6 | 0 | 0.000 | [0, 0] | 50.86 | 1.171 | **inf** | OK(zero-var) |
| **制御: exact-mix η=0.001** | 8.0898e-6 | 9.5499e-11 | -0.238 | [-0.821, 0.852] | 50.91 | 1.276 | 5.622e10 | OK |
| **制御: exact-mix η=0.01** | 8.0894e-6 | 9.4858e-10 | -0.421 | [-0.763, 0.642] | 51.38 | 1.314 | 5.537e8 | OK |
| **制御: exact-mix η=0.05** | 8.0896e-6 | 4.6238e-9 | -0.044 | [-0.953, 1.120] | 53.48 | 1.342 | 2.281e7 | OK |
| **制御: Jacobi-mix η=0.001** | 8.0904e-6 | 6.4341e-10 | 0.942 | [-0.550, 2.074] | 50.69 | 1.265 | 1.250e9 | OK |

- **実装の正しさ（制御）**: exact T への mixture は全 η で |z|≤0.42、Jacobi 正値場への mixture η=0.001 も z=0.942。重みの分母に実際の q を使う限り混合物は不偏（B）で、コード上のバグはない。
- **MG 場への mixture**: η=0.001/0.01 は pooled |z|>3 で検証失敗（負方向）。η=0.05 は pooled z=-1.995 で辛うじて通るが per-seed に -4.301 があり、FOM 2.98e6 は yavg 7.79e6 より悪化。
- **MG-naive** は z=-9.14（支持条件違反のバイアス）。
- 最良の正値実用場は **Jacobi(1e-4)**（FOM 1.19e9、z=0.800）。

### 2.4 経路重みの上位分位点・最大値（pooled 100k）

| method | q50 | q90 | q99 | q99.9 | max | top0.1% share |
|---|---|---|---|---|---|---|
| DirBias-yavg | 8.5356e-6 | 1.0962e-5 | 1.2361e-5 | 1.3722e-5 | 1.6133e-5 | 0.0018 |
| DirBias-MG-naive | 7.8325e-6 | 8.7260e-6 | 1.0598e-5 | 2.4309e-5 | 2.2148e-4 | 0.0064 |
| **MG-mix η=0.001** | 7.8386e-6 | 8.7145e-6 | 1.0526e-5 | 2.3289e-5 | **3.5649e-4** | 0.0059 |
| **MG-mix η=0.01** | 7.9221e-6 | 8.6785e-6 | 1.0277e-5 | 2.3113e-5 | **5.6943e-4** | 0.0081 |
| **MG-mix η=0.05** | 8.0962e-6 | 9.7222e-6 | 1.0909e-5 | 2.4318e-5 | **8.7407e-4** | 0.0079 |
| DirBias-Jacobi(1e-4) | 8.0572e-6 | 8.3676e-6 | 8.7530e-6 | 9.1343e-6 | 1.0217e-5 | 0.0011 |
| DirBias-exact | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 8.0898e-6 | 0.0010 |
| exact-mix η=0.001 (制御) | 8.0947e-6 | 8.1239e-6 | 8.1381e-6 | 8.1443e-6 | 8.1491e-6 | 0.0010 |
| exact-mix η=0.01 (制御) | 8.1340e-6 | 8.4345e-6 | 8.5848e-6 | 8.6460e-6 | 8.7030e-6 | 0.0011 |
| exact-mix η=0.05 (制御) | 8.2149e-6 | 9.9117e-6 | 1.0874e-5 | 1.1311e-5 | 1.1632e-5 | 0.0014 |
| Jacobi-mix η=0.001 (制御) | 8.0633e-6 | 8.3397e-6 | 8.6832e-6 | 9.0413e-6 | 9.9725e-6 | 0.0011 |

- mixture の経路重みは yavg/exact 系より最大値・上位分位が大きい（例: η=0.05 max 8.74e-4 vs yavg 1.61e-5, ~54 倍）。しかし **η が小さくても max が 1/η まで大きく現れない**（η=0.001 の max は 3.56e-4、q50 の ~45 倍）→ 観測された 100k サンプルでは支持回復遷移の超高重み裾が十分にサンプルされておらず、平均が負方向にずれる（z=−9.8）と解釈できる。制御（exact/Jacobi 正値場）では qg が全内部遷移に正の確率を持つため q の下限が η/4 よりずっと大きく、裾が軽い。

### 2.5 前処理込み同一精度総時間 T（µs; T=setup+H_needed·us/root）

| method | setup µs | T(rel 1e-2) | T(rel 1e-3) | T(rel 1e-4) | H_needed(1e-4) |
|---|---|---|---|---|---|
| ImplicitCapture | 0 | 5.597e7 | 5.597e9 | 5.597e11 | 1.009e11 |
| DirBias-yavg | 1280.07 | 2.565e3 | 1.297e5 | 1.284e7 | 1.021e7 |
| DirBias-MG-naive | 1244.63 | 1.939e3 | 7.068e4 | 6.945e6 | 5.970e6 |
| DirBias-MG-floor0.1% | 1244.63 | 1.640e6 | 1.639e8 | 1.639e10 | 1.200e9 |
| DirBias-MG-damped | 1244.63 | 2.416e3 | 1.183e5 | 1.171e7 | 1.009e7 |
| DirBias-MG-cpos | 1171.11 | 2.288e4 | 2.172e6 | 2.171e8 | 1.219e8 |
| DirBias-MG-mix η=0.001 | 1244.63 | 2.126e3 | 8.926e4 | 8.803e6 | 6.383e6 |
| DirBias-MG-mix η=0.01 | 1244.63 | 3.345e3 | 2.112e5 | 2.100e7 | 1.527e7 |
| DirBias-MG-mix η=0.05 | 1244.63 | 4.604e3 | 3.372e5 | 3.360e7 | 2.557e7 |
| **DirBias-Jacobi(1e-4)** | 124.26 | 1.333e2 | 9.685e2 | **8.449e4** | 7.465e4 |
| **DirBias-exact** | 18681.55 | 1.868e4 | 1.868e4 | **1.868e4** | 1 |
| 制御 exact-mix η=0.001 | 18681.55 | 1.868e4 | 1.870e4 | 2.046e4 | 1394 |
| 制御 exact-mix η=0.01 | 18681.55 | 1.870e4 | 2.049e4 | 1.993e5 | 137503 |
| 制御 exact-mix η=0.05 | 18681.55 | 1.912e4 | 6.252e4 | 4.402e6 | 3266981 |

- 実用場では **Jacobi(1e-4) が最良**（rel 1e-4 で 8.45e4 µs、exact はゼロ分散 1 サンプルで 1.87e4 µs、yavg は 1.28e7 µs）。mixture は η を上げるほど T が悪化（η=0.05 で 3.36e7 µs、η=0.001 でも 8.80e6 µs と yavg より良いが統計検証に失敗）。IC は 5.6e11 µs と圧倒的に遅い。

## 3. 解釈

- **Issue #1 の提案は数式通り実装でき、局所支持 `q≥ηq0` は保証される**（min q=η/4 を確認）。重み分母に実際の q を使うため、**exact/Jacobi の正値場では mixture は不偏（B）**（制御 |z|≤0.94）。
- **しかし MG(1e-4) 場に適用すると、η=0.001/0.01 は pooled |z|>3 で検証失敗**（z=−9.81/−3.70）。η=0.05 は辛うじて pooled で通るが per-seed に −4.30、FOM 2.98e6 で yavg 以下。**支持の局所保証は長経路の有限分散・有限サンプル収束を保証しない**という Issue の注意が、この負の結果として数値実証された。
- **原因の切り分け**: 制御（exact T、Jacobi 正値場）は全 η で不偏なので実装バグではない。MG 場は正の部分を取ると qg が 0 になる遷移が 384 ノード周辺に存在し、混合がそれらに η/4 の確率と ~1/η の重みを与える。低 η ではこの支持回復遷移が稀・高重みで heavy-tail になり、100k サンプルでは平均が負方向にずれ、サンプル SE も真の不確かさを過小評価する。
- **実用的には**: 支持を直すより **正値の Jacobi 補正場を使う方が圧倒的に良い**（FOM 1.19e9、T(1e-4)=8.45e4 µs）。mixture は η を大きくすると FOM/T が yavg 程度まで悪化し、小さくすると統計検証に失敗する。
- **setup 償却**: measured setup 1146.6µs（Exp031 は 1508µs）で、MG が同一作用素の RHS 変更で Jacobi を総時間で上回るのは **1e-4 で 44–58 回、1e-6 で 22–29 回、1e-3 で 237–313 回**。多数の RHS/ソース/エネルギー群を同じ作用素で解く場合のみ MG の setup は償却される。

## 4. 失敗・限界・未解決

- **MG 場への mixture は低 η (0.001, 0.01) で pooled |z|≤3 を満たさず**、η=0.05 も per-seed に |z|>3 と FOM 劣化。heavy-tail のため 100k サンプルでは収束判定できない。より大規模な H や分散低減（重みクリップはバイアス導入なので不可、多段分割/ロシアンルーレット等）が必要だが未検証。
- **η の最適値は存在しない**（小さいと heavy-tail、大きいと分散/FOM 崩壊）。mixture は「支持は保証するが実用的な分散低減はしない」という負の結果。
- 経路重みの真の裾（未観測の max や分散有限性）は判定できていない。max はサンプル依存。
- **2D・単一バリア・source center 固定のみ**。源バイアスへの混合拡張は未実装（Issue の「源の抽選を変える場合」は該当なし）。
- タイミング変動が大きい（V-cycle 比 5.9–7.3、setup 1124–1741µs など）。crossover K・T は実行ごとに変動する。
- 3D・64×64、非負制約付き MG、双一次 prolongation/W-cycle は未検証。

## 5. 次のアクション

- 非負制約付き MG（monotone V-cycle / 非負 prolongation / log-domain 補正）で、支持回復遷移の重み爆発を避けつつ MG の精度を保持できるか。
- 正値 Jacobi 場の高精度化（m=30→66→128）と FOM/T の追跡（Exp032 の続き）。
- MG setup 償却の実測（多数ソース/エネルギー群/フレームでの総時間、Exp026 と接続）。
- mixture の heavy-tail を分散低減する安全な方法（重みクリップは C バイアスになるため不可、分割/RR/層化など）の検討。
- 64×64・3D 非分離 scaling、V-cycle 比低減（双一次 prolongation/W-cycle/ω·ν tuning）。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\033-mixture-support-control\src\main.cpp" -o "build\exp033.exe"
& "build\exp033.exe"
```

トップレベル CMakeLists に `exp033` を追加済み。seed `baseSeed=20261223` + 101×(seed index+1)、S=5, H=20,000（pooled 100,000）。

## 7. 出典

- **GitHub Issue #1**（本実験の提案元）: <https://github.com/lagmajin/nuclear-transport-research/issues/1>
- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp031 [../031-optimized-multigrid-scaling/README.md]、Exp032 [../032-positivity-mg-amortization/README.md]、Exp030 [../030-positivity-preserving-residual/README.md]、Exp027（支持条件の実証）。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error`（新規引用の追加なし）。
