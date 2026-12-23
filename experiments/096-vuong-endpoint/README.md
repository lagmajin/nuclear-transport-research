# Exp096 — Weibull vs Pareto の Vuong 検定と上端の CI

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期、m_cert=24 の場、3 源 × 200,000 履歴、k=n/100）。
- 分類ラベル: 尾の統計は経験的（C 相当）。ρ は A 相当。

---

## 1. 目的と手法

Exp095 では R² で Weibull 型と Pareto 型の尾の族を比べ、分布源では Pareto が優勢と分かった。本実験はそれを **Vuong 検定**（非入れ子モデルの尤度比検定）で置き換え、あわせて **上端の信頼区間**（有限の上端には GPD 形状 ξ<0 が必要）を出す。

- 場: 3D 16³ xyz 周期、m_cert=24。源は点源・面源（x=1）・体積一様。各 200k 履歴。
- 閾値 u = k 番目の重み（k=n/100）を両モデルで共通に使う。
- モデル A（Pareto 型）: GPD(ξ, σ) を超過分に MLE（プロファイル尤度）。CI は `ξ±1.96(1+ξ)/√k`。
- モデル B（Weibull 型）: `S(t)=exp(−c t^β)`。β は上位 1% の log-log 傾き、c は `S(u)=k/n` で校正。
- Vuong 統計量: 各超過分の対数尤度差 `d_i = log f_A − log f_B` に対し `z = √k·mean(d)/sd(d)`。z>1.96 で Pareto、z<−1.96 で Weibull が有意に優勢。
- 上端: ξ≥0 なら上端なし（裾がべき乗）。ξ の 95% CI が負の側を含むかで判定。

## 2. 結果（生データ `results/exp096-vuong-endpoint.txt`）

| source | k | GPD ξ | ξ 95% CI | 上端? | Weibull β | Vuong z | 優勢 |
|---|---|---|---|---|---|---|---|
| point (8,8,8) | 2000 | 0.330 | [0.271, 0.388] | なし（ξ>0） | 0.432 | 4.140 | Pareto |
| plane x=1 | 2000 | 0.421 | [0.359, 0.483] | なし（ξ>0） | 1.632 | **11.615** | Pareto |
| volume uniform | 2000 | 0.365 | [0.305, 0.425] | なし（ξ>0） | 9.090 | 3.964 | Pareto |

- **Vuong 検定は 3 源すべてで Pareto 型を有意に支持**（z=4.1, 11.6, 4.0 > 1.96）。Exp095 の R² の観察は正式な検定でも確認された。
- **ξ の CI が全て正** → 95% で上端なし（有界尾の証拠はない）。Exp095 の「上端が安定しない」と整合。
- **GPD の ξ（0.33–0.42）は Hill の値（点源 0.40、面源 0.02、体積源 0.007）と分布源で大きく食い違う**。どちらも 0.5 未満で有限性の判定は同じだが、尾指数の定量値は手法依存。
- 点源だけは GPD 0.330 [0.271,0.388] と Hill 0.397 が近い。

## 3. 解釈

- 尾の族としては Pareto（GPD）が統計的に選ばれる。Weibull 型（β>1）は局所的な曲率の記述で、族としては棄却される。
- 上端の証拠はない（ξ の CI が正）。分布源の「軽い」性質は ξ が小さいというより、k=2000 付近では肩を、大きい k ではほぼ凝集的で平均の近くに質量がある、という形で現れる。Hill（大 k）と GPD（小 k）の食い違いは閾値依存の典型。
- 有限性の厳密判定は停止則の ρ(M2)<1 が担い（m_cert=24 で ρ=0.9465）、尾の推定は補助的な診断であるという位置付けが変わらない。

## 4. 失敗・限界・未解決

- **尾指数の定量値は手法（Hill vs GPD）で 1 桁以上食い違う**（面源・体積源）。どちらが真の漸近値に近いかは決められない。
- Weibull モデルの c 校正と β 回帰は ad-hoc（MLE ではない）。
- 200k 履歴・1 媒質のみ。Vuong 検定は model misspecification の下では解釈が弱い。
- 上端の CI は GPD の漸近 CI に依存する。

## 5. 次のアクション

- 尾指数の閾値安定性プロット（k を広範囲に振る）で Hill と GPD の食い違いを追う。
- より大きい H での ξ の安定性。
- 他の媒質・次元での確認。
- y 周期の境界条件。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\096-vuong-endpoint\src\main.cpp" -o "build\exp096.exe"
& "build\exp096.exe"
```

トップレベル CMakeLists に `exp096` を追加済み。実行時間は 1 秒未満。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp077 [../077-hill-tail-index/README.md]、Exp092 [../092-source-tail-gpd/README.md]、Exp094 [../094-weibull-bootstrap-window-tails/README.md]、Exp095 [../095-endpoint-shapefree/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
