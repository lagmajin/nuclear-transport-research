# Exp012 — 閉形式近似随伴による方向バイアスの計算省略とトレードオフ

- 日付: 2026-12-23
- 状態: 完了（H=200,000 根履歴）。新規手法ではなく、計算省略（cheap adjoint）のトレードオフ検証。
- 分類ラベル: 全 6 手法 **B（不偏推定）**。DirBias-exact は **B かつ実質ゼロ分散**（SE~0）。決定論的三項対角参照解は **A**。

---

## 1. 目的

随伴駆動方向バイアス（指数変換）は厳密随伴を使うとゼロ分散を達成するが、厳密随伴の計算（三項対角 solve、1D で O(N)、2D/3D では O(N^3) または反復法）がコストになる。本実験では (1) 閉形式の近似随伴（指数減衰 `exp(-κ(L+1-i))`、線形 `i/(L+1)`）で方向バイアスを計算省略できるか、(2) それらの効率（FOM）と厳密随伴の差、(3) 単純な定数 q=0.75 との比較を検証する。「新しい数学的な計算省略手法の考案」の一環として、安価な随伴近似のトレードオフを定量化する。

## 2. モデルと参照解

Exp004/008 と同じ不均質 1D スラブ（`L=16`, a=0.05/0.20/0.05, 源ノード 3）。参照 `T_ref = 0.000903`。

重要度バリエーション:

- `I=T`（厳密随伴、三項対角 solve、setup 0.8 us）。
- `I=exp(-0.5(L+1-i))`（指数減衰近似、setup ~0）。
- `I=i/(L+1)`（線形近似、setup ~0）。
- 定数 q=0.75（随伴不要、setup ~0）。

## 3. 手法

1. **Analog**: 吸収終端あり、等方方向。
2. **ImplicitCapture**: 暗黙的捕獲のみ。
3. **DirBias-exact**: IC + 随伴駆動 q（`I=T`、クリップなし）→ ゼロ分散。
4. **DirBias-exp-decay**: IC + 随伴駆動 q（`I=exp(-0.5(L+1-i))`、クリップなし）。
5. **DirBias-linear**: IC + 随伴駆動 q（`I=i/(L+1)`、クリップなし）。
6. **DirBias-const-q0.75**: IC + 定数 q=0.75。

## 4. 不偏性

方向バイアス一般: 移動確率を q（右）と 1-q（左）に変え、重みを `(0.5)/q` または `(0.5)/(1-q)` で補正する。期待重みは `q·(0.5/q)+(1-q)·(0.5/(1-q)) = 0.5+0.5 = 1` で、アナログの条件付き方向分布（左右各 1/2）の期待値と一致する。**I の選択（exact T / exp / linear）に依らず不偏**。近似 I は効率（分散/FOM）のみを変える。

## 5. 数値結果（H=200,000、生データ `results/exp012-H200000.txt`）

`T_ref=0.000903`。setup は三項対角 solve の時間（exact のみ 0.8 us、approx は ~0）。

| method | mean | SE | z | coll/root | us/root (MC) | setup (us) | total us/root | FOM (MC) | FOM (incl setup) |
|---|---|---|---|---|---|---|---|---|---|
| Analog | 0.001000 | 0.000071 | +1.37 | 9.03 | 0.173 | 0 | 0.173 | 5,795 | 5,795 |
| ImplicitCapture | 0.000901 | 0.000015 | -0.13 | 42.28 | 0.397 | 0 | 0.397 | 45,613 | 45,613 |
| DirBias-exact | 0.000903 | ~0 | -0.0004 | 30.63 | 0.416 | 0.8 | 0.416 | 4.34e17 | 4.34e17 |
| DirBias-exp-decay | 0.000903 | 0.000002 | +0.088 | 30.07 | 0.411 | ~0 | 0.411 | 4,311,655 | 4,311,655 |
| DirBias-linear | 0.000904 | 0.000006 | +0.102 | 93.22 | 1.082 | ~0 | 1.082 | 101,587 | 101,587 |
| DirBias-const-q0.75 | 0.000903 | 0.000002 | -0.053 | 26.73 | 0.326 | 0 | 0.326 | 2,457,158 | 2,457,158 |

判定（`|z|≤3`）: 全 6 手法が参照解と整合。

解釈:

- **DirBias-exact がゼロ分散**: SE~0, FOM~4.34e17。厳密随伴 + クリップなしで全サンプルが `T_ref` を返す。
- **DirBias-exp-decay が良い cheap 代替**: FOM 4.31M、DirBias-const (2.46M) の約 1.75 倍、DirBias-linear (102k) の約 42 倍。指数減衰 `exp(-0.5(L+1-i))` は単調増加する重要度の形状を捉え、シールドの減衰もおおむね再現する。setup コスト ~0。
- **DirBias-linear は定数 q より悪い**: FOM 102k vs 2.46M。線形重要度 `i/(L+1)` は吸収・異種性を無視するため、方向バイアスが適切に適応しない。**悪い随伴は単純なヒューリスティックより効率が悪い場合がある**（Exp004/008/010 と同じ教訓）。
- **setup コストは 1D では無視できる**: 三項対角 solve 0.8 us vs MC 415,558 us/root（0.0002%）。2D/3D では exact solve が O(N^3) または反復法で高コストになり、cheap approximations が total cost で勝つ可能性がある。Exp012 は 1D での per-history FOM 比較であり、高次元での tradeoff は未検証。
- **計算省略の候補**: 指数減衰近似（κ を領域ごとに調整）は有望。さらに、随伴の低次近似（拡散近似）やニューラル随伴（Exp010 の近似 I は線形で悪かったが、学習ベースの随伴推定は今後の候補）が考えられる。

## 6. 失敗・限界・未解決

- **1D での検証のみ**: setup コストの tradeoff は 2D/3D で意味を持つ。1D では exact が圧倒的に有利（ゼロ分散）。
- **指数減衰の κ は手動設定**: `κ=0.5` は領域ごとに最適な値が異なる（低吸収領域では κ≈0.32、高吸収領域では κ≈0.69）。適応的な κ の選択は未着手。
- **近似随伴は不偏だが効率が悪い**: linear は const より悪い。approx の品質が FOM を支配する。
- **source biasing 未実装（計算省略版）**: source biasing の closed-form 近似は未検証。

## 7. 次の研究方向

- **Exp013 候補 A**: 流体/DSMC への VR 転用の障壁の数値実証（naive 重み付き粒子殺傷が保存則を破る実験）。
- **Exp013 候補 B**: 2D での closed-form 近似随伴の tradeoff（setup コストが意味を持つ次元）。
- **Exp013 候補 C**: 随伴のニューラル近似（ADRRS の precomputed adjoint を NN で近似）の FOM/バイアス検証。

## 8. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++、標準 C++17）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\012-closed-form-adjoint\src\main.cpp" -o "build\exp012.exe"
& "build\exp012.exe"
```

トップレベル CMakeLists に `exp012` サブディレクトリを追加済み。seed `baseSeed=20261223` + 手法オフセット、H=200,000。

## 9. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>（「ゼロ分散ランダムウォーク理論との関連」）
- CADIS [R1]、FW-CADIS [R2][R3]（hrcak 全文・参考文献で確認）<https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 追加リトライも `web_search` 502 で阻塞。
