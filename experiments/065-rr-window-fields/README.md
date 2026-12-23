# Exp065 — f ベースの RR/分割窓を他の場で検証（2D 64×64、分布源）

- 日付: 2026-12-23
- 状態: 完了（2 場 × 4 variant、各 50,000 履歴）。
- 分類ラベル: 方向バイアス推定量は **B（不偏推定）**。RR/分割は平均保存。ρ の判定は A 相当。

---

## 1. 目的と手法

Exp063/064 では **3D xyz 周期の m_cert 場**（maxW/T_ref=153）で、予測スコア `w·W(pos)/W(start)` に窓を置く RR/分割が var×cost を半減させることを確認した（W=T で 2.25 倍、W=f で 1.98 倍）。本実験はこれを **別の場**で試す。

- Case 1: 2D 64×64 点源、m_cert=157 の場（ρ=0.917、Exp053/057）。
- Case 2: 2D 32×32 線源（x=1, y=8..24）・aScale=2、m_cert=63 の場（Exp058 で ρ=0.822、maxW/T_ref=10.45）。
- variant: analog（窓なし）/ W=f [0.1,2] / W=f [0.1,4] / W=T [0.1,2]。
- 指標: mean/T_src、sd、sd/sd_th、z、maxW/T_src、平均コスト、var×cost。

## 2. 結果（生データ `results/exp065-rr-window-fields.txt`）

### Case 1: 2D 64×64 点源（T_src=2.4631e-10、var_th=4.2076e-24）

| variant | mean/T_src | sd | sd/sd_th | z | maxW/T_src | mean cost | var×cost |
|---|---|---|---|---|---|---|---|
| analog | 1.0001 | 2.119e-12 | 1.033 | 1.474 | 1.376 | 102.2 | 4.588e-22 |
| W=f [0.1,2] | 1.0001 | 2.119e-12 | 1.033 | 1.474 | 1.376 | 102.2 | 4.588e-22 |
| W=f [0.1,4] | 1.0001 | 2.119e-12 | 1.033 | 1.474 | 1.376 | 102.2 | 4.588e-22 |
| W=T [0.1,2] | 1.0001 | 2.119e-12 | 1.033 | 1.474 | 1.376 | 102.2 | 4.588e-22 |

- **窓が一度も発動しない**（maxW/T_ref=1.376 < β=2）。この停止場は元々裾が軽く、RR/分割の余地がない。全 variant が完全に同一。

### Case 2: 2D 32×32 線源 aScale=2（T_src=1.3252e-14、var_th=5.7512e-29）

| variant | mean/T_src | sd | sd/sd_th | z | maxW/T_src | mean cost | var×cost |
|---|---|---|---|---|---|---|---|
| analog | 0.9930 | 7.446e-15 | 0.982 | −2.800 | 1.045e+01 | 67.2 | 3.728e-27 |
| W=f [0.1,2] | 0.9980 | 7.196e-15 | 0.949 | −0.835 | 6.358e+00 | 132.3 | 6.848e-27 |
| W=f [0.1,4] | 0.9968 | 7.453e-15 | 0.983 | −1.266 | 1.024e+01 | 73.5 | 4.081e-27 |
| W=T [0.1,2] | 0.9978 | 7.406e-15 | 0.977 | −0.886 | 6.774e+00 | 70.3 | 3.854e-27 |

- **窓は効率を改善しない（負の結果）**: var×cost は analog 3.728e-27 が最小で、W=f [0.1,2] は 6.848e-27（1.8 倍悪い）、W=f [0.1,4] 4.081e-27、W=T [0.1,2] 3.854e-27。
- maxW/T_ref は窓で 10.45 → 6.36–6.77 に下がる（[0.1,4] は 10.2 のまま）が、コスト増（67.2 → 70.3–132.3）が上回る。
- analog の z=−2.80 は 3σ 以内だが境界的。

## 3. 解釈

- **窓の効果は裾の重さに強く依存する**: maxW/T_ref が 150 級の 3D 周期場（Exp063/064）では var×cost 半減、maxW 10 級の場（本実験）では効果なし〜悪化、1.4 級では窓が発動しない。
- f と T の差はこの程度の裾では小さく、どちらでも結論は同じ（窓をかけるなら裾が重い場に限る）。
- 実用的には、**パイロット実行の maxW/T_ref などの安い指標で窓を有効化する**のが良さそう（次アクション）。

## 4. 失敗・限界・未解決

- **Case 2 で窓は効率を悪化**（最大 1.8 倍）。Case 1 では窓が不発。
- var×cost は重い裾のため標本不確かさが大きい（10–20%）。
- 2 場のみ。中間の重さの場（maxW 30–100）での系統的な閾値は未検証。
- 実時間の総コストは var×cost で近似しており、壁時計は測っていない。

## 5. 次のアクション

- 窓を有効化する安い判定（パイロットの maxW/T_ref、ρ の余裕）の設計と検証。
- 中間の重さの場での系統的スキャン。
- 証明付き停止則と組み合わせ、窓の有無で総時間を比較。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\065-rr-window-fields\src\main.cpp" -o "build\exp065.exe"
& "build\exp065.exe"
```

トップレベル CMakeLists に `exp065` を追加済み。実行時間は約 3 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp058 [../058-distributed-source-absorption/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp064 [../064-rr-window-approximate/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: https://github.com/lagmajin/nuclear-transport-research/pull/3。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
