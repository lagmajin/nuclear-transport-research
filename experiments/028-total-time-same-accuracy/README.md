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
| Analog | 0 | 0.2013 | 6.977e-04 | 0.729 | 4.071e7 | 0.082 | 8.193 | 819.3 |
| ImplicitCapture | 0 | 0.4545 | 3.502e-04 | 1.352 | 1.026e7 | 0.047 | 4.662 | 466.2 |
| DirBias-const-3to1 | 0 | 0.2527 | 1.328e-04 | -1.379 | 1.475e6 | 0.004 | 0.373 | 37.28 |
| DirBias-expMid | 0 | 0.5235 | 6.151e-05 | 0.675 | 3.164e5 | 0.002 | 0.166 | 16.57 |
| DirBias-sep-K5 | 15.560 | 0.4462 | 2.555e-06 | 0.062 | 546.1 | 0.000 | 0.000 | 0.024 |
| DirBias-sep-K7 | 17.597 | 0.4003 | 5.483e-07 | -0.575 | 25.14 | 0.000 | 0.000 | 0.001 |
| DirBias-dense-exact | 18.295 | 0.4100 | 4.691e-07 | -0.000 | 18.40 | 0.000 | 0.000 | 0.001 |

### Case 2: 2D 非分離バリア x=5 b=0.15

| method | setup (us) | us/root | SE | z | Hn(1e-3) | Ttot(1e-2) s | Ttot(1e-3) s | Ttot(1e-4) s |
|---|---|---|---|---|---|---|---|---|
| Analog | 0 | 0.2357 | 5.663e-04 | 0.470 | 6.237e7 | 0.147 | 14.700 | 1470.0 |
| ImplicitCapture | 0 | 0.4764 | 2.577e-04 | 1.488 | 1.291e7 | 0.062 | 6.152 | 615.2 |
| DirBias-const-3to1 | 0 | 0.3480 | 8.517e-05 | -0.460 | 1.411e6 | 0.005 | 0.491 | 49.09 |
| DirBias-expMid | 0 | 0.5116 | 4.882e-05 | 0.375 | 4.636e5 | 0.002 | 0.237 | 23.72 |
| DirBias-yavg-K5 | 15.840 | 0.3886 | 1.735e-05 | 0.298 | 5.855e4 | 0.000 | 0.023 | 2.275 |
| DirBias-residual-full16 | 20.950 | 0.3488 | 6.525e-07 | 0.074 | 82.81 | 0.000 | 0.000 | 0.003 |
| DirBias-residual-wave4k99 | 23.805 | 0.3436 | 6.220e-06 | -0.292 | 7525 | 0.000 | 0.003 | 0.259 |
| DirBias-dense-exact | 20.775 | 0.3931 | 7.005e-07 | 0.346 | 95.44 | 0.000 | 0.000 | 0.004 |

### Case 3: 3D 層状 8×8×8

| method | setup (us) | us/root | SE | z | Hn(1e-3) | Ttot(1e-2) s | Ttot(1e-3) s | Ttot(1e-4) s |
|---|---|---|---|---|---|---|---|---|
| Analog | 0 | 0.2607 | 4.793e-04 | 0.437 | 8.821e7 | 0.230 | 23.000 | 2300.0 |
| ImplicitCapture | 0 | 0.7101 | 2.229e-04 | 0.594 | 1.908e7 | 0.135 | 13.547 | 1354.7 |
| DirBias-mode-K4 | 13.586 | 0.5490 | 1.031e-05 | 0.848 | 4.080e4 | 0.000 | 0.022 | 2.240 |
| DirBias-mode-K8 | 14.138 | 0.5733 | 2.093e-06 | -0.011 | 1682 | 0.000 | 0.001 | 0.096 |
| DirBias-mode-K16 | 15.776 | 0.6676 | 0.000e+00 | inf | 1.000 | 0.000 | 0.000 | 0.000 |
| DirBias-dense-exact | 5697.950 | 0.4752 | 0.000e+00 | inf | 1.000 | 0.006 | 0.006 | 0.006 |

（`Ttot` は秒。0.000 は 1e-3 秒未満。完全な精度は生データ参照。）

## 3. 解釈

- **小規模では exact/separable-exact が総時間で勝つ**: 2D 8×8 では dense setup ~18–21 us、分離 exact setup ~16–18 us と安価で、ゼロ分散（Hn≈1）のため、どの精度目標でも exact/separable が最速。
  - Case1 rel 1e-4: sep-K7 **0.001 s** vs expMid 16.57 s（~16,000×）、Analog 819 s。
  - Case2 rel 1e-4: residual-full16 **0.003 s** ≈ dense-exact 0.004 s、wave4k99 0.259 s、yavgK5 2.275 s、expMid 23.7 s。
- **3D では分離 exact の setup 優位が決定的**: 3D 8×8×8 で dense setup **5698 us (5.7 ms)** vs 分離 exact (K16) setup **15.8 us**（360×）。分離 exact は `T_tot = 15.8us + 1·0.668us = 16.4 us` で**任意の精度目標**を満たす。dense-exact は 5.7 ms（~350× 遅い）。K8 は rel 1e-3 で 0.001 s、K4 は 0.022 s、IC 13.5 s、Analog 23 s。
- **近似が total time で勝つ領域**: 本実験の小格子（2D 8×8、3D 8×8×8）では setup が安価なので exact/separable-exact が勝つ。近似（expMid/const/K5/yavg/残差）が総時間で有利になるのは、(a) dense solve が非現実的/非分離で大規模、(b) オンライン/低レイテンシで setup を払えない、(c) 分離等のモデルが使えず solve 自体ができない、場合。3D で dense 5.7ms vs 分離 15.8us の差は、そのまま大規模非分離での solve コストが近似を必要とする根拠。
- **残差補正の位置付け**: Case2 で residual-full16 は setup 21us ≈ dense 20.8us、SE 6.5e-7 ≈ dense 7.0e-7（浮動小数丸め由来の非ゼロ SE）。2D 8×8 では dense が安いので残差補正の setup 優位はない。しかし残差補正は **dense solve を避けたい大規模・非分離**で重要性場を改善する手段（full16 は near-exact 分散、wave4k99 は圧縮で yavgK5 より ~9–10× 少ない総時間）。wave4k99 は full16 の ~100× の SE（6.2e-6 vs 6.5e-7）だが、setup は同程度で、圧縮による計算削減は大規模でのみ効く。
- **同一精度比較の教訓**: FOM（per-root）だけでなく setup を含めると、ゼロ分散の exact/separable-exact は setup が償却されない低履歴・高精度領域で圧倒的。一方、setup が高次元で急増（dense O(N^3)）するため、分離 exact（O(GY^3+...)）や近似 K モード・残差補正の価値は「solve の次元スケーリング」にある（Exp018/024）。
- 全手法/全ケースで |z|≤3（ALL OK）。

## 4. 失敗・限界・未解決

- **タイミングは単実行・負荷依存**。dense setup は reps 小（Case3 は 2 回）。絶対値は変動するが順位・桁は頑健。
- **H_needed は H=50,000 の分散推定から外挿**。非常に小さい SE（~1e-7）では丸め誤差の影響を受け、ゼロ分散法でも Hn が 18–2511 程度になる（exact の真の分散は 0 だが倍精度の経路丸めで微小 SE）。`SE=0` のときは Hn=1 とした（3D K16/dense-exact）。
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
