# Exp064 — RR/分割の重み窓を近似場 f で（厳密随伴 T との比較）

- 日付: 2026-12-23
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、6 variant、各 50,000 履歴）。
- 分類ラベル: 方向バイアス推定量は **B（不偏推定）**。RR/分割は平均保存（`E[w']=w`）。ρ の判定は A 相当。

---

## 1. 目的と手法

Exp063 では重み窓の重要度場に**厳密な随伴 T** を使って var×cost を 1/2.25 にしたが、実運用では T は密解なしには得られず、近似場 f（零初期化 Jacobi の場）を使うことになる。本実験は **同じ 3D xyz 周期 m_cert=24 の場**で窓の重要度場を f に置き換え、Exp063 の T 版と比較する。

- 予測スコア `pred = w·W(pos)/W(src)`（W=T または f。f の場合もスケール不変）。`pred>β` で `ceil(pred/β)` 分割、`pred<α` で確率 `pred/α` の RR（どちらも平均保存）。
- variant: analog（窓なし）/ W=T [0.1,2]（Exp063 の最良）/ W=f [0.1,2] / W=f [0.1,1] / W=f [0.1,4] / W=f [0.1,10]。
- 指標: mean/T_ref、sd、sd/sd_th、z、maxW/T_ref、平均コスト（重み付き粒子 step/履歴）、var×cost。
- 参考値: T_ref=9.9488e-04、var_th=8.2265e-07、sd_th=9.0700e-04、f(src)=2.9658e-04。

## 2. 結果（生データ `results/exp064-rr-window-approximate.txt`）

| variant | mean/T_ref | sd | sd/sd_th | z | maxW/T_ref | mean cost | var×cost |
|---|---|---|---|---|---|---|---|
| analog（窓なし） | 1.0035 | 1.083e-03 | 1.194 | 0.72 | 1.534e+02 | 27.4 | 3.209e-05 |
| W=T [0.1,2] | 0.9994 | 6.553e-04 | 0.722 | −0.21 | 1.826e+01 | 33.3 | **1.428e-05** |
| W=f [0.1,2] | 0.9962 | 5.829e-04 | 0.643 | −1.46 | 8.548e+00 | 55.4 | 1.883e-05 |
| W=f [0.1,1] | 1.0029 | 4.330e-04 | 0.477 | 1.51 | 5.839e+00 | 110.7 | 2.075e-05 |
| **W=f [0.1,4]** | 0.9954 | 6.995e-04 | 0.771 | −1.45 | 1.424e+01 | 33.1 | **1.618e-05** |
| W=f [0.1,10] | 0.9986 | 7.942e-04 | 0.875 | −0.41 | 4.298e+01 | 27.9 | 1.762e-05 |

- **近似場 f でも分散低減は保たれる**: var×cost は analog 3.209e-05 → W=f [0.1,4] で **1.618e-05（−50%、1.98 倍改善）**、W=T [0.1,2] の 1.428e-05 と比べて 13% 劣るだけ。コストは同等（33.1 vs 33.3）。
- **最大重みは f の方がよく抑えられる**: maxW/T_ref は W=f [0.1,2] で 8.55、[0.1,4] で 14.2（T 版は 18.3）。
- **f の窓は少し広めが良い**: f では [0.1,4] が var×cost 最良。[0.1,1] は sd を最も下げる（4.33e-04）がコストが 110.7 に増えて効率は悪化。
- mean/T_ref は 0.9954–1.0029（|z|≤1.51）で、平均保存と整合。
- f(src)=2.97e-04 は T_ref の 0.30 倍だが、窓は `W(pos)/W(src)` で正規化するためスケールのずれは影響しない。

## 3. 解釈

- 窓の重要度場は **近似場 f で十分実用**（T の 88% の効率、同等コスト）。f は T のスケールを 3 分の 1 程度に過小評価するが、窓がスケール不変なので問題にならない。
- f は T より滑らかで裾の重みをよく抑えるため、窓をやや広めに取るのが良い。
- 差は 50k 履歴の標本 sd の不確かさ（重い裾）と同程度で、厳密な順位付けには大 H が必要。

## 4. 失敗・限界・未解決

- **W=f [0.1,1] は sd 最小だが効率は悪化**（コスト 110.7）。
- 1 つの場（3D xyz 周期 m_cert）のみ。2D・1D・分布源への一般性は未検証。
- 標本 sd は重い裾のため不確かさが大きく、variant 間の 10–20% の差は有意とは限らない。
- 窓の効果は f の質に依存し、f が悪い（m が小さい）場では別の結果になり得る。
- 実時間の総コスト（分割による粒子数増加を含む）は var×cost で近似しており、実際の壁時計は測っていない。

## 5. 次のアクション

- 他の場（2D 大格子、1D、分布源）での f 窓の検証。
- 窓の適応化（f の局所品質に応じて α/β を変える）。
- 証明付き停止則と組み合わせ、m_stop 後の分散低減としての総時間評価。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\064-rr-window-approximate\src\main.cpp" -o "build\exp064.exe"
& "build\exp064.exe"
```

トップレベル CMakeLists に `exp064` を追加済み。実行時間は約 8 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp046 [../046-integrated-stopping-rule/README.md]、Exp059 [../059-3d-multibarrier-heavytail/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp063 [../063-rr-splitting/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: https://github.com/lagmajin/nuclear-transport-research/pull/3。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
