# Exp166 — 2D 深部分布源での閉形式近似随伴トレードオフ

- 日付: 2026-12-24
- 状態: 完了（H=50,000 根履歴）。深部（高吸収 a=0.30）分布源で source biasing + direction biasing の閉形式近似随伴 tradeoff を検証。
- 分類ラベル: 全 5 手法 **B（不偏推定）**。SourceBias+DirBias-exact は **B かつ実質ゼロ分散**（SE≈0）。決定論的密行列参照解は **A**。

---

## 1. 目的

Exp011 で 2D 深部分布源（a=0.30）の SourceBias+DirBias がゼロ分散を達成した。Exp014/015 で point source 2D の閉形式 adjoint tradeoff を検証した。本実験では (1) 深部分布源で exact adjoint（ゼロ分散）vs cheap approximations（exp κ=0.5, linear）の FOM を比較し、(2) setup コストを含めた end-to-end FOM を検証する。深部条件では importance の勾配が急峻になり、fixed κ=0.5 の有効性が低下する可能性がある。

## 2. モデルと参照解

- 2D 格子 8×8。吸収: 左 2 列（x≤2）a=0.30（高吸収源領域）、上下 2 行 a=0.20、中間 a=0.10。`s=1-a`。
- 源: 分布源、領域 `x=1, y=3..6`（4 ノード）に一様（`P_i=1/4`）。
- 参照 `T_src = (1/4) Σ_{y=3}^6 T_{1,y} = 0.000655`（Exp011 と同じ）。

重要度バリエーション（source biasing と direction biasing の両方に同じ I を使用）:

- `I=T`（厳密随伴、64×64 密行列ガウス消去、setup 14.8 us）。
- `I=exp(-0.5(GX+1-x))`（指数減衰近似、κ=0.5 fixed、setup ~0）。
- `I=x/(GX+1)`（線形近似、setup ~0）。

## 3. 手法

1. **Analog**: 一様源、吸収終端、等方 4 方向。
2. **ImplicitCapture**: 一様源、暗黙的捕獲、等方 4 方向。
3. **SourceBias+DirBias-exact**: バイアス源（`I=T`）+ 随伴駆動 4 方向バイアス（`I=T`）→ ゼロ分散。
4. **SourceBias+DirBias-exp**: バイアス源（`I=exp`）+ 随伴駆動 4 方向バイアス（`I=exp`）。
5. **SourceBias+DirBias-linear**: バイアス源（`I=linear`）+ 随伴駆動 4 方向バイアス（`I=linear`）。

## 4. 不偏性

源バイアス: `w0 = P_i/q_i` で `q_i ∝ I_i`。方向バイアス: 移動確率を `q_d = I[neighbor_d]/Σ I[neighbor]` に変え、重みを `(1/4)/q_d` で補正。期待重みは `Σ q_d (1/4)/q_d = 1` でアナログの方向期待値に一致する。暗黙的捕獲 `w *= s` は吸収分枝を重み s に畳み込む。**I の選択（exact T / exp / linear）に依らず不偏**。近似 I は効率（分散/FOM）のみを変える。

**ゼロ分散（exact のみ）**: 源バイアス `w0 = T_src/T_i` と方向バイアスのテレスコープ `score = T_i` の組合せで `w0 × T_i = T_src`（定数）。全サンプルが `T_src` を返す → ゼロ分散。近似 I では `w0` と direction score が一致せず、ゼロ分散は成立しない。

## 5. 数値結果（H=50,000、生データ `results/exp166-H50000.txt`）

`T_src=0.000655`。setup exact = 14.8 us（64×64 密行列ガウス消去）。

| method | mean | SE | z | coll/root | us/root (MC) | setup (us) | total us/root | FOM (MC) | FOM (incl setup) |
|---|---|---|---|---|---|---|---|---|---|
| Analog | 0.000660 | 0.000115 | +0.04 | 2.50 | 0.186 | 0 | 0.186 | 3,547 | 3,547 |
| ImplicitCapture | 0.000628 | 0.000030 | -0.88 | 9.84 | 0.223 | 0 | 0.223 | 38,644 | 38,644 |
| SourceBias+DirBias-exact | 0.000655 | ~0 | -0.00005 | 17.99 | 0.416 | 14.8 | 0.416 | 2.57e18 | 2.57e18 |
| SourceBias+DirBias-exp | 0.000687 | 0.000016 | +1.98 | 21.64 | 1.119 | ~0 | 1.119 | 32,887 | 32,887 |
| SourceBias+DirBias-linear | 0.000654 | 0.000005 | -0.15 | 28.28 | 1.065 | ~0 | 1.065 | 307,630 | 307,630 |

判定（`|z|≤3`）: 全 5 手法が `T_src` と整合。exact は SE≈0（ゼロ分散）。

解釈:

- **SourceBias+DirBias-exact がゼロ分散**: SE≈0, FOM~2.57e18。高吸収源領域（a=0.30）でも完全ゼロ分散が頑健（Exp011 と同じ）。
- **SourceBias+DirBias-exp が IC より悪い**: FOM 32.9k vs IC 38.6k。fixed κ=0.5 の指数減衰が深部条件（高吸収）では importance の勾配を過小評価し、方向バイアスが適切に適応しない。Exp014/015 で fixed κ が adaptive κ の 1/3 であることを示したが、深部条件では fixed κ は IC よりも悪い。
- **SourceBias+DirBias-linear が IC より良い**: FOM 307.6k vs IC 38.6k。線形重要度 `x/(GX+1)` は深部条件では exp (κ=0.5) より良い。これは深部条件での importance の形状が線形に近い（または exp κ=0.5 が特に悪い）ことを示唆する。**悪い随伴は単純な窓より効率が悪い場合がある**（Exp004/008/010/012/014/015 と同じ教訓、7 回目の確認）。
- **setup コスト negligible**: exact 14.8 us は total の 0.0035%。

## 6. 失敗・限界・未解決

- **fixed κ=0.5 は深部条件で IC より悪い**: FOM 32.9k vs 38.6k。固定 κ は robust ではない。adaptive κ（per-region dispersion relation）を深部条件で検証する必要がある（Exp015 で adaptive κ が fixed の 3 倍であることを示したが、深部条件では未検証）。
- **approx importance の品質が FOM を支配**: exact (2.57e18) vs linear (307.6k) vs exp (32.9k) vs IC (38.6k)。深部条件では linear > IC > exp の順序が逆転する可能性がある。
- **1D/2D のみ**: 3D では exact solve が infeasible になり、cheap approximations が唯一の選択肢。deep 3D での adaptive κ の検証は未着手。

## 7. 次の研究方向

- **Exp167 候補 A**: adaptive κ（per-region dispersion relation）を深部 2D 条件で検証。fixed κ の D を克服できるか。
- **Exp167 候補 B**: 流体/DSMC（長期・高リスク）。
- **Exp167 候補 C**: 新規計算省略手法の考案（閉形式随伴の 2D 拡張、拡散近似等）。

## 8. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++、標準 C++17）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\166-2d-deep-source-closed-form\src\main.cpp" -o "build\exp166.exe"
& "build\exp166.exe"
```

トップレベル CMakeLists に `exp166` サブディレクトリを追加済み。seed `baseSeed=20261223` + 手法オフセット、H=50,000。

## 9. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>（「ゼロ分散ランダムウォーク理論との関連」）
- CADIS [R1]、FW-CADIS [R2][R3]（hrcak 全文・参考文献で確認）<https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 追加リトライも `web_search` 502 で阻塞。
- 先行実験: Exp009（2D 分布源ゼロ分散）、Exp011（2D 深部分布源ゼロ分散）、Exp012（1D closed-form tradeoff）、Exp014（2D point source closed-form tradeoff）、Exp015（2D adaptive κ）。
