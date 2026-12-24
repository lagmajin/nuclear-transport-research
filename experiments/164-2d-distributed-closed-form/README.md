# Exp164 — 2D 分布源での閉形式近似随伴の計算省略トレードオフ（setup コスト計上）

- 日付: 2026-12-24
- 状態: 完了（H=50,000 根履歴）。Exp009（2D 分布源ゼロ分散）と Exp012/014（閉形式 adjoint tradeoff）を統合。
- 分類ラベル: 全 5 手法 **B（不偏推定）**。SourceBias+DirBias-exact は **B かつ実質ゼロ分散**（SE≈0）。決定論的密行列参照解は **A**。

---

## 1. 目的

Exp009 で 2D 分布源の SourceBias+DirBias がゼロ分散を達成した。Exp012/014 で 1D/2D の閉形式近似随伴の tradeoff を検証した。本実験では (1) 2D 分布源で exact adjoint（ゼロ分散）vs cheap approximations（exp-decay, linear）の FOM を比較し、(2) setup コスト（64×64 dense solve, 20.5 us）を含めた end-to-end FOM を検証する。「計算省略」の価値が 2D 分布源でも exact に及ばないかを確認する。

## 2. モデルと参照解

Exp009 と同じ 2D 格子（8×8、異種吸収、分布源 x=1, y=3..6）。参照 `T_src = (1/4) Σ_{y=3}^6 T_{1,y} = 0.001674`。

重要度バリエーション（source biasing と direction biasing の両方に同じ I を使用）:

- `I=T`（厳密随伴、64×64 密行列ガウス消去、setup 20.5 us）。
- `I=exp(-0.5(GX+1-x))`（指数減衰近似、setup ~0、O(N)）。
- `I=x/(GX+1)`（線形近似、setup ~0、O(N)）。

## 3. 手法

1. **Analog**: 一様源、吸収終端、等方 4 方向。
2. **ImplicitCapture**: 一様源、暗黙的捕獲、等方 4 方向。
3. **SourceBias+DirBias-exact**: バイアス源（`I=T`）+ 随伴駆動 4 方向バイアス（`I=T`）→ ゼロ分散。
4. **SourceBias+DirBias-exp**: バイアス源（`I=exp`）+ 随伴駆動 4 方向バイアス（`I=exp`）。
5. **SourceBias+DirBias-linear**: バイアス源（`I=linear`）+ 随伴駆動 4 方向バイアス（`I=linear`）。

## 4. 不偏性

源バイアス: `w0 = P_i/q_i` で `q_i ∝ I_i`。方向バイアス: 移動確率を `q_d = I[neighbor_d]/Σ I[neighbor]` に変え、重みを `(1/4)/q_d` で補正。期待重みは `Σ q_d (1/4)/q_d = 1` でアナログの方向期待値に一致。暗黙的捕獲 `w *= s` は吸収分枝を重み s に畳み込む。**I の選択（exact T / exp / linear）に依らず不偏**。近似 I は効率（分散/FOM）のみを変える。

**ゼロ分散（exact のみ）**: 源バイアス `w0 = T_src/T_i` と方向バイアスのテレスコープ `score = T_i` の組合せで `w0 × T_i = T_src`（定数）。全サンプルが `T_src` を返す → ゼロ分散。近似 I では `w0 = (1/n)/(I_i/ΣI)` と direction score `I_i` が一致せず、ゼロ分散は成立しない。

## 5. 数値結果（H=50,000、生データ `results/exp164-H50000.txt`）

`T_src=0.001674`。setup exact = 20.5 us（64×64 密行列ガウス消去）。

| method | mean | SE | z | coll/root | us/root (MC) | setup (us) | total us/root | FOM (MC) | FOM (incl setup) |
|---|---|---|---|---|---|---|---|---|---|
| Analog | 0.001440 | 0.000170 | -1.38 | 4.09 | 0.217 | 0 | 0.217 | 6,659 | 6,659 |
| ImplicitCapture | 0.001647 | 0.000066 | -0.41 | 9.84 | 0.303 | 0 | 0.303 | 41,566 | 41,566 |
| SourceBias+DirBias-exact | 0.001674 | ~0 | -0.0001 | 19.34 | 0.580 | 20.5 | 0.580 | 2.02e18 | 2.02e18 |
| SourceBias+DirBias-exp | 0.001674 | 0.000010 | +0.003 | 28.43 | 0.831 | ~0 | 0.831 | 625,478 | 625,478 |
| SourceBias+DirBias-linear | 0.001709 | 0.000021 | +1.68 | 50.17 | 1.332 | ~0 | 1.332 | 100,433 | 100,433 |

判定（`|z|≤3`）: 全 5 手法が `T_src` と整合。exact は SE≈0（ゼロ分散）。

解釈:

- **SourceBias+DirBias-exact がゼロ分散**: SE≈0, FOM~2.02e18。setup 20.5 us は total 580,410 us の 0.0035% で、setup コストは per-history FOM をほとんど変えない（FOM incl setup 2.019e18 vs MC 2.021e18）。
- **SourceBias+DirBias-exp が良い cheap 代替**: FOM 625k、IC (41.6k) の約 15 倍、Analog (6.66k) の約 94 倍。SE 1.0e-5。指数減衰近似 `exp(-0.5(GX+1-x))` は 2D 分布源でも単調な重要度勾配を捉え、setup ~0。coll/root 28.43、us/root 0.831。
- **SourceBias+DirBias-linear は IC より良いが exp より悪い**: FOM 100k、SE 2.1e-5。線形重要度 `x/(GX+1)` は吸収・異種性を無視するため、効率が exp (625k) の 1/6。**悪い随伴は単純な窓より効率が悪い場合がある**（Exp004/008/010/012/014 と同じ教訓、5 回目の確認）。
- **setup コストの tradeoff は 2D でも per-history FOM が支配**: 64×64 密行列 solve 20.5 us は 50,000 histories の MC コスト（29.0 秒）の 0.000035%。ゼロ分散の価値が圧倒的。実用的な 3D（millions of nodes）では exact solve が infeasible になり、cheap approximations（exp, diffusion, neural）が total cost で勝つ。本実験は 2D での per-history FOM 比較であり、高次元での tradeoff は外挿。

## 6. 失敗・限界・未解決

- **1D/2D のみ**: setup コストの tradeoff は 3D で意味を持つ。2D 64×64 solve 20.5 us は MC コストの 0.0035% で無視できる。実用的な 3D（millions of nodes）では exact solve が infeasible。
- **指数減衰の κ は手動設定**: `κ=0.5` は領域ごとに最適な値が異なる。適応的な κ の選択は未着手。
- **近似随伴は不偏だが効率が悪い**: linear は exp の 1/6。approx の品質が FOM を支配する。
- **source biasing 未実装（計算省略版）**: source biasing の closed-form 近似は未検証（本実験では source biasing に exact T を使用）。

## 7. 次の研究方向

- **Exp165 候補 A**: 近似随伴（粗い S_N / 拡散）+ クリップの組合せで、ゼロ分散からの乖離を定量化。ADRRS が近似随伴を使う実装での振る舞いに対応。
- **Exp165 候補 B**: 2D source biasing の効果が大きい条件（不均質・深部分布源）での検証。
- **Exp165 候補 C**: 流体/DSMC（長期・高リスク）。

## 8. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++、標準 C++17）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\164-2d-distributed-closed-form\src\main.cpp" -o "build\exp164.exe"
& "build\exp164.exe"
```

トップレベル CMakeLists に `exp164` サブディレクトリを追加済み。seed `baseSeed=20261223` + 手法オフセット、H=50,000。

## 9. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>（「ゼロ分散ランダムウォーク理論との関連」）
- CADIS [R1]、FW-CADIS [R2][R3]（hrcak 全文・参考文献で確認）<https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 追加リトライも `web_search` 502 で阻塞。
- 先行実験: Exp009（2D 分布源ゼロ分散）、Exp012（1D closed-form tradeoff）、Exp014（2D point source closed-form tradeoff）、Exp010（2D approx adjoint + clip）。
