# Exp028 — 前処理込み同一精度総実行時間の比較（既存手法 vs 分離モード・残差補正）

- 日付: 2026-12-23
- 状態: 完了（3 ケース、H=50,000、8×8 / 8×8×8）。各手法の setup 時間・us/root・SE を実測し、相対精度目標 `rel ∈ {1e-2, 1e-3, 1e-4}` に到達する総実行時間を比較。
- 分類ラベル: 方向バイアス推定量は **B（不偏推定）**（`0.25/q` 補正、support floor 使用）。exact / 分離 exact は **B かつ実質ゼロ分散**。セットアップ込みの性能比較（統計推定量のクラス分けではない）。

---

## 1. 目的と方法

Exp014/018/023/024/026/027 で個別に測った setup コスト・FOM・モデル誤差を、**同一精度に到達する総実行時間**の観点で統一比較する。

- 各手法について `setup (us)`、`us/root`、`SE`（H=50,000 で測定）を実測。
- 相対精度目標 `rel` に対し `H_needed = max(1, H·(SE/(rel·T_ref))²)`、`T_total = setup + H_needed·us/root`。
- `SE=0`（完全ゼロ分散）は `H_needed=1`（1 サンプル）として扱う。
- 3 ケース:
  - Case 1: 2D 層状 8×8（分離）T_ref=0.024451
  - Case 2: 2D 非分離バリア x=5 b=0.15 T_ref=0.016034
  - Case 3: 3D 層状 8×8×8 T_ref=0.011411

（タイミングはマシン/負荷依存。SE は決定的で再現可能。）

## 2. 結果（生データ `results/exp028-totaltime.txt`）

### Case 1: 2D 層状 8×8（分離）

| method | setup (us) | us/root | SE | z | Hn(1e-3) | Ttot(1e-2) s | Ttot(1e-3) s | Ttot(1e-4) s |
|---|---|---|---|---|---|---|---|---|
| Analog | 0 | 0.1550 | 6.977e-04 | 0.729 | 4.071e7 | 0.063 | 6.309 | 630.9 |
| ImplicitCapture | 0 | 0.3255 | 3.502e-04 | 1.352 | 1.026e7 | 0.033 | 3.339 | 333.9 |
| DirBias-const-3to1 | 0 | 0.1908 | 1.328e-04 | -1.379 | 1.475e6 | 0.003 | 0.281 | 28.14 |
| DirBias-expMid | 0 | 0.3357 | 6.151e-05 | 0.675 | 3.164e5 | 0.001 | 0.106 | 10.62 |
| DirBias-sep-K5 | 12.121 | 0.2759 | 2.512e-06 | -0.029 | 527.6 | 0.000 | 0.000 | 0.015 |
| DirBias-sep-K7 | 13.818 | 0.3401 | 1.715e-10 | -0.000 | 1.000 | 0.000 | 0.000 | 0.000 |
| DirBias-dense-exact | 14.920 | 0.3068 | 1.882e-10 | -0.000 | 1.000 | 0.000 | 0.000 | 0.000 |

### Case 2: 2D 非分離バリア x=5 b=0.15

| method | setup (us) | us/root | SE | z | Hn(1e-3) | Ttot(1e-2) s | Ttot(1e-3) s | Ttot(1e-4) s |
|---|---|---|---|---|---|---|---|---|
| Analog | 0 | 0.1673 | 5.663e-04 | 0.470 | 6.237e7 | 0.104 | 10.437 | 1043.7 |
| ImplicitCapture | 0 | 0.4083 | 2.577e-04 | 1.488 | 1.291e7 | 0.053 | 5.273 | 527.3 |
| DirBias-const-3to1 | 0 | 0.2409 | 8.517e-05 | -0.460 | 1.411e6 | 0.003 | 0.340 | 33.99 |
| DirBias-expMid | 0 | 0.3915 | 4.882e-05 | 0.375 | 4.636e5 | 0.002 | 0.181 | 18.15 |
| DirBias-yavg-K5 | 14.629 | 0.3119 | 1.734e-05 | 0.267 | 5.848e4 | 0.000 | 0.018 | 1.824 |
| DirBias-residual-full16 | 18.950 | 0.3010 | 2.501e-07 | 0.223 | 12.16 | 0.000 | 0.000 | 0.000 |
| DirBias-residual-wave4k99 | 22.860 | 0.3230 | 6.240e-06 | -0.013 | 7573 | 0.000 | 0.002 | 0.245 |
| DirBias-dense-exact | 21.230 | 0.3200 | 0.000e+00 | inf | 1.000 | 0.000 | 0.000 | 0.000 |

### Case 3: 3D 層状 8×8×8

| method | setup (us) | us/root | SE | z | Hn(1e-3) | Ttot(1e-2) s | Ttot(1e-3) s | Ttot(1e-4) s |
|---|---|---|---|---|---|---|---|---|
| Analog | 0 | 0.2142 | 4.793e-04 | 0.437 | 8.821e7 | 0.189 | 18.898 | 1889.8 |
| ImplicitCapture | 0 | 0.4350 | 2.229e-04 | 0.594 | 1.908e7 | 0.083 | 8.299 | 829.9 |
| DirBias-mode-K4 | 12.914 | 0.3208 | 1.031e-05 | 0.848 | 4.080e4 | 0.000 | 0.013 | 1.309 |
| DirBias-mode-K8 | 12.988 | 0.3287 | 2.093e-06 | -0.011 | 1682 | 0.000 | 0.001 | 0.055 |
| DirBias-mode-K16 | 15.378 | 0.3741 | 0.000e+00 | inf | 1.000 | 0.000 | 0.000 | 0.000 |
| DirBias-dense-exact | 5365.600 | 0.4048 | 0.000e+00 | inf | 1.000 | 0.005 | 0.005 | 0.005 |

（`Ttot` は秒。0.000 は 1e-3 秒未満。完全な精度は生データ参照。）

## 3. 解釈

- **小規模では exact/separable-exact が総時間で勝つ**: 2D 8×8 では dense setup ~15–21 us、分離 exact setup ~14–15 us と安価で、非負場に floor を適用しないためゼロ分散（Hn=1）となり、総時間は setup+1 サンプル ≈ **1.4–2.2e-5 s** で全精度目標を満たす。
  - Case1 rel 1e-4: sep-K7/dense-exact **1.4–1.5e-5 s** vs sep-K5 0.015 s、expMid 10.6 s、const 28.1 s、Analog 631 s。
  - Case2 rel 1e-4: dense-exact **2.2e-5 s**、residual-full16 3.9e-4 s（~18×）、wave4k99 0.245 s、yavgK5 1.82 s、expMid 18.1 s、Analog 1044 s。
- **3D では分離 exact の setup 優位が決定的**: 3D 8×8×8 で dense setup **5366 us (5.4 ms)** vs 分離 exact (K16) setup **15.4 us**（350×）。分離 exact は `T_tot = 15.4us + 1·0.374us = 15.8 us` で**任意の精度目標**を満たす。dense-exact は 5.37 ms（~340× 遅い）。K8 は rel 1e-3 で 0.00057 s・1e-4 で 0.055 s、K4 は 0.013 s / 1.31 s、IC 8.3 s / 830 s、Analog 18.9 s / 1890 s。
- **近似が total time で勝つ領域**: 本実験の小格子（2D 8×8、3D 8×8×8）では setup が安価なので exact/separable-exact が勝つ。近似（expMid/const/K5/yavg/残差）が総時間で有利になるのは、(a) dense solve が非現実的/非分離で大規模、(b) オンライン/低レイテンシで setup を払えない、(c) 分離等のモデルが使えず solve 自体ができない、場合。3D で dense 5.4ms vs 分離 15.4us の差は、そのまま大規模非分離での solve コストが近似を必要とする根拠。
- **残差補正の位置付け**: Case2 で residual-full16 は setup 19us ≈ dense 21us、SE 2.50e-7 で rel 1e-4 総時間 3.9e-4 s（dense-exact 2.2e-5 s の ~18×）。2D 8×8 では dense が安いので残差補正の setup 優位はない。しかし残差補正は **dense solve を避けたい大規模・非分離**で重要性場を改善する手段（full16 は近 exact 分散、wave4k99 は圧縮で yavgK5 より ~7.4× 少ない総時間 @rel1e-4）。wave4k99 は full16 の ~25× の SE（6.24e-6 vs 2.50e-7）だが setup は同程度で、圧縮による計算削減は大規模でのみ効く。
- **同一精度比較の教訓**: FOM（per-root）だけでなく setup を含めると、ゼロ分散の exact/separable-exact は setup が償却されない低履歴・高精度領域で圧倒的。一方、setup が高次元で急増（dense O(N^3)）するため、分離 exact（O(GY^3+...)）や近似 K モード・残差補正の価値は「solve の次元スケーリング」にある（Exp018/024）。
- 全手法/全ケースで |z|≤3（ALL OK）。

## 4. 失敗・限界・未解決

- **タイミングは単実行・負荷依存**。dense setup は reps 小（Case3 は 2 回）。絶対値は変動するが順位・桁は頑健。
- **H_needed は H=50,000 の分散推定から外挿**。**floor は非正値がある場のみに適用**するよう修正し、非負場・exact/separable-exact は真のゼロ分散（Hn=1, 3D K16/dense-exact は SE=0）を保持した（初版は exact にも floor を適用し微小 SE を導入していたため results/README を修正）。
- **精度目標は T_ref に対する相対値**で固定。応答の絶対許容誤差や重み付き相対誤差は未検証。
- **3 ケース（8×8、8×8×8）のみ**。大規模 3D・非分離大規模での実測は未実施（Exp024 の setup scaling から外挿）。
- 残差補正の加速（マルチグリッド/ウェーブレット粗空間）、正則化非負補正は未実装。

## 5. 次のアクション

- 大規模 3D（例 16×16×16/32×8×8）で dense が非現実的な領域の total time を実測し、近似・分離 exact・残差補正の crossover を確認。
- マルチグリッド/ウェーブレット粗空間補正で残差補正の収束を加速し、total time を改善。
- 非負性を保証する残差補正（保守的圧縮・クリップ・正則化）の設計。
- 3D 非分離媒質・動的媒質（基底再利用）の統合。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\028-total-time-same-accuracy\src\main.cpp" -o "build\exp028.exe"
& "build\exp028.exe"
```

トップレベル CMakeLists に `exp028` を追加済み。seed `baseSeed=20261223` + 手法オフセット、H=50,000。

## 7. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp023/024 [../023-3d-separable-mode-adjoint/README.md]・[../024-3d-scaling/README.md]（3D 分離・scaling）、Exp025（モデル誤差の床）、Exp026（基底再利用）、Exp027（残差補正）。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error` で阻塞（新規引用の追加なし）。
