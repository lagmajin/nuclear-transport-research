# Exp041 — 実モデルでの二次モーメント方程式の照合（Issue #2 残タスク）

- 日付: 2026-12-23
- 状態: 完了（32×32 非分離バリア、3 配置 × 9 場、S=5 seeds × H=10,000 = pooled 50,000/場）。
- 分類ラベル: 推定量は **B（不偏推定）**（重み補正 `0.25/q`, q>0 支持）。exact は B かつゼロ分散。**二次モーメント方程式の解析（M2 の spectral radius による有限性判定）は A 相当の厳密計算**。MC 検証は全 27 場 pooled |z|≤3 (ALL OK)。

---

## 1. 目的と数学的設定

Issue #2 の残タスク「小格子で吸収・終端を含む実際の遷移確率と重みから推定量の二次モーメント方程式を組み、有限性と MC 分散を照合する」を実行する。

方向バイアス + 暗黙的捕獲サンプラ（`dirClampSample`）に対し、ノード i で方向 d を選ぶ確率を `q_d(i)`（`imp_d = max(I_dest,0)`、右退出は 1、`q_d = imp_d/Σimp`、Σimp=0 なら 1/4）、重み乗数を `m_{i,d} = s_i·(1/4)/q_d(i)` とする。スコアの二次モーメント `u_i = E_i[score²]` は

```
u_i = Σ_d q_d(i) m_{i,d}² · (interior ? u_j : payoff_d)
    = Σ_{d→j interior} [(s_i/4)² / q_d(i)] u_j + [ (s_i/4)² / q_exit(i) ]·1_{x=gx}
```

すなわち `u = M2 u + rhs`, `M2[i][j] = Σ_{d→j} (s_i/4)²/q_d(i) ≥ 0`, `rhs_i = (s_i/4)²/q_exit(i)`。**`ρ(M2) < 1` なら二次モーメント有限で `E[score²] = u_src`, `Var = u_src − T_ref²`。`ρ(M2) ≥ 1` なら（全内部ノードが正規化可能で右退出へ到達可能な本モデルでは）二次モーメント発散（真の分散無限）**。

- 配置・場・MC は Exp039/040 と同じ（A: x=20,b=0.15 / B: x=12,b=0.20 / C: x=24,b=0.10、const, linear, zero m=32,49,66,91,139,165, exact、S=5×H=10k=50k）。
- ρ(M2) はべき乗法 (5000 反復) で計算。ρ<1 の場は `(I−M2)u=rhs` を dense 解法で解き、`sd_theory=sqrt(u_src−T_ref²)` を MC の `sd_MC` と比較。

## 2. 結果（生データ `results/exp041-second-moment.txt`）

### 2.1 config A（代表; B/C も同傾向）

| field | minQ | ρ(M2) | var_theory | sd_theory | sd_MC | sd_MC/sd_th | relvar_MC | z | check |
|---|---|---|---|---|---|---|---|---|---|
| const(1) | 2.50e-1 | 0.7990 | 5.999e-8 | 2.449e-4 | 2.116e-4 | 0.864 | 749 | -0.380 | OK |
| linear | 1.25e-1 | 0.7993 | 2.905e-8 | 1.704e-4 | 1.343e-4 | 0.788 | 329.6 | -1.151 | OK |
| **zero(m=32)** | 6.71e-5 | **12.51** | **inf** | inf | 2.386e-5 | n/a | 8.68 | 0.050 | **DIVERGENT (ρ≥1) OK** |
| **zero(m=49)** | 2.63e-2 | **1.205** | **inf** | inf | 3.412e-6 | n/a | 0.177 | 1.031 | **DIVERGENT (ρ≥1) OK** |
| zero(m=66) | 5.07e-2 | 0.9777 | 5.917e-13 | 7.692e-7 | 7.684e-7 | **0.999** | 9.017e-3 | 0.640 | OK |
| zero(m=91) | 5.31e-2 | 0.9020 | 6.093e-15 | 7.806e-8 | 7.774e-8 | **0.996** | 9.235e-5 | 0.409 | OK |
| zero(m=139) | 5.31e-2 | 0.8892 | 2.958e-19 | 5.438e-10 | 5.224e-10 | 0.961 | 4.170e-9 | 0.522 | OK |
| zero(m=165) | 5.31e-2 | 0.8890 | 9.739e-22 | 3.121e-11 | 2.915e-11 | 0.934 | 1.298e-11 | 0.324 | OK |
| exact | 5.31e-2 | 0.8890 | 3.10e-25 | ~0 | 0 | — | ~0 | 0.000 | OK(zero-var) |

config B/C の要点:
- zero(m=32): ρ=12.46 / 12.56（発散）
- zero(m=49): ρ=1.204 / 1.207（発散）
- zero(m=66): ρ=0.9767 / 0.9788, sd_MC/sd_th=1.015 / 0.979
- zero(m=139): ρ=0.8893 / 0.8907, ratio=1.000 / 0.970
- exact: ρ=0.8893 / 0.8905, var_theory ~3e-25（丸め）

### 2.2 集計

- 全 27 場: **ρ(M2)<1 が 21 場、ρ(M2)≥1（発散）が 6 場**（zero m=32,49 × 3 配置）。
- 有限分散（ρ<1, 非ゼロ）場の `max |sd_MC/sd_theory − 1| = 0.225`（const/linear の重い裾による 50k サンプル分散推定の揺らぎ）。**m=66 は 0.979–1.015、m=91 は 0.981–0.996 と高精度で一致**。高精度 m=139/165 は 0.93–1.00（重み裾が軽く分散推定は安定なはずだが、Welford/有限 H で数 % の差）。
- **MC pooled |z|≤3: ALL OK（全 27 場）**（発散場も平均は不偏）。

## 3. 解釈

- **二次モーメント方程式が実モデルで機能する**: ρ(M2)<1 の場では `(I−M2)u=rhs` の解析 sd が MC の sd と一致（m=66 で比 0.999–1.015）。exact では var_theory ~3e-25（実質 0）で整合。理論の実装（q, m, M2, rhs）は正しい。
- **最も重要な結果: 局所支持 q>0 は有限分散を保証しない**。`zero(m=32)`（minQ 6.7e-5, ρ=12.5）と `zero(m=49)`（minQ 2.6e-2, ρ=1.20）は**支持OK・MC の |z|≤3 を満たすが、真の二次モーメントは無限**（ρ(M2)≥1）。50k サンプルの標本分散は有限に見える（relvar 0.18–11.8）が、稀な高重み経路により分散は発散している。**PR #3 の抽象二択過程の警告を実輸送モデルで数値実証**した。
- **停止基準への含意**: 低反復 zero-start 場（m=32,49）は使ってはいけない。m=66 は ρ=0.978 で有限だが 1 に近く重い裾、m≥91 は ρ≈0.90 で安全。**Exp036/037 の低 m 場の FOM は有限サンプルの見かけの値**であり、m≥91 相当の高精度場の値と区別すべき（高精度場は ρ<1 で理論分散と MC が一致）。
- const/linear は ρ≈0.8 で有限分散だが重い裾のため 50k の MC 標本分散は理論値の 75–90% しか捉えない（それでも |z|≤3）。理論分散は 50k では正確に推定しにくい。
- 残差指標（Exp039/040）は「分散の大きさ」を予測するが、**ρ(M2)<1 の有限性判定は別途必要**（残差が小さいだけでは不十分；m=49 は残差 m1=2.77 と小さいのに ρ>1）。

## 4. 失敗・限界・未解決

- **ρ(M2) ≥ 1 の場（6/27）**は真の分散無限。FOM は意味を持たない（有限サンプル値のみ）。本実験の他実験（Exp036/037 等）の低 m 場も同様の可能性があり、高精度場の評価と区別が必要。
- M2 は sampler の raw q（clamp なし）で構築。本実験の場は minQ≥6.7e-5 で clamp 非発動だが、clamp や mixture の η/4 下限を使う場合は実際の抽選 q で M2 を作る必要がある（未検証）。
- べき乗法 5000 反復（非負行列; 収束は良好と判断）。ρ が 1 に極めて近い場では推定誤差が有限性判定を左右し得る。
- **32×32・3 配置・9 場（const/linear/zero 列/exact）のみ**。3D・分布源・複数バリア・MG/mixture 場では未検証。
- const/linear の sd_MC/sd_th の 10–25% ずれは 50k の重い裾による分散推定揺らぎ。より大 H での照合は未実施。
- 発散場の「実用上の影響」（どの程度の H で破綻が見えるか）の定量化は未実施。
- 既存手法との前処理込み同一精度総時間の比較は主目的でない。

## 5. 次のアクション

- **停止基準**: 残差指標 (m1/m2/m3K) に ρ(M2)<1（余裕込み、例 ρ≤0.95）を併用した実用的な停止・選択規則の設計と検証。
- ρ(M2) を O(N·iter) で近似計算する方法（M2 のべき乗法は疎なので O(N) だが 5000 反復が必要; より安価な推定）。
- 3D・分布源・mixture 場（q が η/4 下限）での有限性判定。
- 発散場での H 依存の数値的破綻（mean は収束するが variance が発散）の実証。
- PR #3（Exp034 二択過程補助検証）のリベース後レビュー。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\041-second-moment-equation\src\main.cpp" -o "build\exp041.exe"
& "build\exp041.exe"
```

トップレベル CMakeLists に `exp041` を追加済み。seed `baseSeed=20261223` + 101×(seed index+1)、S=5, H=10,000（pooled 50,000/場）。

## 7. 出典

- **GitHub Issue #2**（本実験の提案元）: <https://github.com/lagmajin/nuclear-transport-research/issues/2>
- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp039 [../039-residual-variance-predictor/README.md]、Exp040 [../040-visit-frequency-approximation/README.md]、Exp033 [../033-mixture-support-control/README.md]、Exp036 [../036-zero-start-jacobi/README.md]。
- GitHub PR: PR #3（抽象二択過程で支持と二次モーメントの違い）: <https://github.com/lagmajin/nuclear-transport-research/pull/3>。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error`（新規引用の追加なし）。
