# Exp165 — 2D 領域別 κ 閉形式随伴（分散関係）による計算省略

- 日付: 2026-12-24
- 状態: 完了（H=50,000 根履歴）。Exp014 の fixed κ=0.5 を領域別適応 κ に置き換え、FOM が 3.81M → 11.40M に改善。
- 分類ラベル: 全 6 手法 **B（不偏推定）**。DirBias-exact は **B かつ実質ゼロ分散**（SE≈0）。決定論的密行列参照解は **A**。

---

## 1. 目的

Exp014 で 2D の fixed κ=0.5 指数減衰近似（FOM 3.80M）が IC (169k) の 22 倍・linear (179k) の 21 倍の効率を示した。しかし κ=0.5 は一様バルク分散関係の κ≈0.655（中吸収 s=0.9）/0.962（高吸収 s=0.8）より浅い compromise。本実験では (1) 各行の生存確率 s から分散関係 `cosh κ = 2/s - 1` で κ を適応的に選び、(2) その FOM が fixed κ と exact の間のどこに位置するかを検証する。「新しい数学的な計算省略手法の考案」の一環として、安価な閉形式随伴の品質向上を試みる。

## 2. モデルと参照解

Exp014/010 と同じ 2D 格子（8×8、異種吸収、源 (4,4)、右境界検出器）。参照 `T_ref = 0.024451`。

重要度バリエーション:

- `I=T`（厳密随伴、64×64 密行列ガウス消去、setup 14.2 us）。
- `I=exp(-0.5·(GX+1-x))`（fixed κ=0.5、setup ~0）。
- `I=exp(-κ(y)·(GX+1-x))`、`κ(y)=acosh(2/s(y)-1)`（adaptive、setup ~0）。中吸収行（s=0.9）κ=0.6549、高吸収行（s=0.8）κ=0.9624。
- `I=x/(GX+1)`（線形近似、setup ~0）。

## 3. 不偏性

方向バイアス一般: 移動確率を q_d に変え、重みを `(1/4)/q_d` で補正する。期待重みは `Σ q_d (1/4)/q_d = 1` でアナログの方向期待値に一致する。**I の選択（exact T / exp fixed / exp adaptive / linear）に依らず不偏**。近似 I は効率（分散/FOM）のみを変える。

## 4. 数値結果（H=50,000、生データ `results/exp165-H50000.txt`）

`T_ref=0.024451`。setup exact = 14.2 us（64×64 密行列ガウス消去）。

| method | mean | SE | z | coll/root | us/root (MC) | setup (us) | total us/root | FOM (MC) | FOM (incl setup) |
|---|---|---|---|---|---|---|---|---|---|
| Analog | 0.024960 | 0.000698 | +0.73 | 7.48 | 0.153 | 0 | 0.153 | 167,457 | 167,457 |
| ImplicitCapture | 0.024925 | 0.000350 | +1.35 | 23.35 | 0.304 | 0 | 0.304 | 333,600 | 333,600 |
| DirBias-exact | 0.024451 | ~0 | -0.0001 | 13.04 | 0.221 | 14.2 | 0.221 | 1.53e18 | 1.53e18 |
| DirBias-exp-fixed0.5 | 0.024353 | 0.000092 | -1.06 | 19.65 | 0.365 | ~0 | 0.365 | 3,808,996 | 3,808,996 |
| DirBias-exp-adaptive | 0.024327 | 0.000063 | -1.98 | 14.59 | 0.264 | ~0 | 0.264 | 11,400,354 | 11,400,354 |
| DirBias-linear | 0.024728 | 0.000215 | +1.29 | 41.29 | 0.691 | ~0 | 0.691 | 382,769 | 382,769 |

判定（`|z|≤3`）: 全 6 手法が T_ref と整合。exact は SE≈0（ゼロ分散）。

解釈:

- **DirBias-exp-adaptive が fixed κ の 3.0 倍の FOM**: FOM 11.40M vs fixed 3.81M。領域別 κ（分散関係 `cosh κ = 2/s - 1`）が各吸収領域の減衰を適切に捉え、coll/root も 19.65 → 14.59 に減少。SE 9.2e-5 → 6.3e-5。
- **DirBias-exp-adaptive は IC の 34 倍、Analog の 68 倍**: FOM 11.40M vs IC 333,600 vs Analog 167,457。cheap な閉形式随伴でも substantial な VR 効果。
- **DirBias-linear は IC と同程度**: FOM 382,769 vs IC 333,600。線形重要度 `x/(GX+1)` は吸収・異種性を無視するため、効率が低い。**悪い随伴は単純な窓より効率が悪い場合がある**（Exp004/008/010/012/014 と同じ教訓、6 回目の確認）。
- **exact はゼロ分散**: FOM~1.53e18。setup 14.2 us は total 220,918 us の 0.006% で negligible。approx は exact の 1.3e-10 倍の FOM（ゼロ分散の圧倒的優位）。
- **計算省略の価値**: adaptive κ は O(N) の閉形式で setup ~0 であり、exact と比べて FOM は 1.35e-10 倍だが、2D/3D では exact solve が infeasible なため、cheap approximations が唯一の選択肢。adaptive κ は fixed κ の 3 倍の改善を示し、領域別 κ の価値を実証。

## 6. 失敗・限界・未解決

- **κ は手動設定（領域別）**: `κ(y)=acosh(2/s(y)-1)` は行ごとに一定。x 方向の異種性（バリア等）は捉えない。Exp015 で層別 κ が exp-kMid より 9.7% 悪かった（横混合の平滑化）。適応的な κ の選択（per-node または per-region）は未着手。
- **近似随伴は不偏だが効率が悪い**: linear は IC と同程度。approx の品質が FOM を支配する。
- **source biasing 未実装（計算省略版）**: source biasing の closed-form 近似は未検証。
- **2D のみ**: 3D では exact solve が infeasible になり、cheap approximations の価値が高まる。3D での adaptive κ の検証は未着手。

## 7. 次の研究方向

- **Exp166 候補 A**: 近似随伴（粗い S_N / 拡散）+ クリップの組合せで、ゼロ分散からの乖離を定量化。ADRRS が近似随伴を使う実装での振る舞いに対応。
- **Exp166 候補 B**: 2D source biasing の効果が大きい条件（不均質・深部分布源）での検証。
- **Exp166 候補 C**: 流体/DSMC（長期・高リスク）。

## 8. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++、標準 C++17）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\165-2d-adaptive-kappa-adjoint\src\main.cpp" -o "build\exp165.exe"
& "build\exp165.exe"
```

トップレベル CMakeLists に `exp165` サブディレクトリを追加済み。seed `baseSeed=20261223` + 手法オフセット、H=50,000。

## 9. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>（「ゼロ分散ランダムウォーク理論との関連」）
- CADIS [R1]、FW-CADIS [R2][R3]（hrcak 全文・参考文献で確認）<https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 追加リトライも `web_search` 502 で阻塞。
- 先行実験: Exp014（2D closed-form tradeoff）、Exp010（2D approx adjoint + clip）、Exp008（1D zero-variance）、Exp015（層別 κ）。
