# Exp159 — lognormal 外挿 E[W²] の H=10M 収束（Exp123 の 1M→10M）

- 日付: 2026-12-24
- 状態: 完了（3D 16³ xyz 周期・m_cert=24 の点源、analog / 窓 W=f [0.1,4]、S=5 親 seed × H=2,000,000 = 総履歴 10,000,000/variant）。
- ベース: `experiments/123-lognormal-h1m/`（Exp123、H=1M）の単一 main.cpp。`const long long H = 200000 → 2000000`（S=5 で 10M）と表示ラベルのみ変更。重要度場 f（24 Jacobi）・dense な随伴 T と二次モーメント uDense の求解・M2・tail MLE・Vuong・E[W²] 外挿は Exp123 と同一決定論（H 非依存）。argv `0`=analog、`1`=window。
- 分類: MC の重みサンプリング・RR/分割は平均保存の不偏推定量 **B**（ただし tail 超過分を lognormal MLE で外挿する E[W²] はモデル依存 **C**）、dense 求解の厳密 E_actual/T²=1.8311 と ρ(M2)=0.9465 は **A 相当**。z/親 SE は再計算していない（Vuong z は tail fit の尤度差検定）。

---

## 1. 目的

Exp123（H=1M）で lognormal 型 tail 外挿が厳密二次モーメントを analog で ~10%（1.6458 vs 1.8311、ratio 0.899）、窓ありで ~17%（1.5155、0.828）過小予測し、「収束が遅い・重い尾 ξ≈0.4 の有限 H バイアス」と解釈された。本 Exp159 は履歴数を 10 倍（総 10M）にして、この系統差が H とともに縮むか、窓効果の外挿が H に対し安定かを確認する（roadmap Exp159）。

## 2. 結果（生データ `results/exp159-analog.txt` / `exp159-window.txt`）

点源 (8,8,8)、T_src=9.9488e-04、厳密 E_actual/T²=**1.8311**、ρ=0.9465（証明済み <1、H 非依存で Exp123 と同一）。tail 閾値 k=n/100、上位 exceedances に GPD/Weibull/lognormal を MLE。

| variant | H | μ / σ (lognormal) | logLik | Vuong z vs GPD / Weibull | E_implied/T² | ratio (implied/actual) |
|---|---|---|---|---|---|---|
| analog | 1M (Exp123) | — | — | — | 1.6458 | 0.899 |
| **analog** | **10M (Exp159)** | -7.771 / 1.080 | 6.0042e+05 | 849.27 / 3753.18 | **1.6360** | **0.8934** |
| window W=f [0.1,4] | 1M (Exp123) | — | — | — | 1.5155 | 0.828 |
| **window** | **10M (Exp159)** | -8.272 / 0.968 | 6.4103e+05 | 598.61 / 46005.21 | **1.5173** | **0.8286** |

## 3. 解釈（負/境界の収束結果）

- **H を 10 倍にしても lognormal 外挿の系統過小はほぼ変わらない**: analog ratio 0.899→0.893、window 0.828→0.829。Exp123 の「収束が遅い」という見方を強め、重い尾（点源 Hill ξ≈0.4、Exp091/093）では有限 H=10M でも tail 超過分の MLE 外挿が真の二次モーメントを ~10–17% 過小に保つ。Exp082/083 が GPD/Hill の境界場で H=1M→100M でも ξ が 0.44 前後で undecided/誤判定だったのと同じ、観測外の尾の質量が支配的な領域と整合する。
- **窓ありの外挿は H 非依存に ~0.83 で安定**: μ=-8.272・σ=0.968（analog -7.771・1.080）と窓が tail を軽くし（Exp093: Hill 0.397→0.168、Exp122: E[W²] 1.6153→1.5003）、その効果は H=10M でも揺らがない。ただし窓ありの絶対 E[W²] 外挿は analog より低く、厳密値 1.8311 との差は ~17% と analog より大きい。これは窓の RR/分割が重い裾を抑えて MLE の tail パラメータを変えるためで、分散低減の方向とは整合するが、外挿の絶対精度が上がるわけではない。
- **Vuong は lognormal 型の圧勝を H=10M でも再確認**（analog z=849/3753、window 599/46005、Exp118–123 と一貫）。Pareto/GPD の ξ は閾値・H で不安定だが、事前漸近の重み分布が lognormal 型でよく記述される結論は H に頑健。
- 厳密 E_actual/T²=1.8311 と ρ=0.9465 は f/M2/dense solve が H 非依存なので Exp123 から不変。MC の RNG 列は seedBase=20261223・親 si ごと `+101(si+1)` で Exp123 と同じ先頭列を共有し、H 増加は追加履歴と k=n/100 の拡張による exceedances/MLE の更新に対応する（入れ子に近い比較）。

## 4. 失敗・限界・次

- S=5 親 seed の Welford/親間 SE・複数 seedBase 反復・H 依存 CI は未計算（tail MLE の Vuong z のみ）。Exp154b/159b で親 SE と反復ばらつきを入れると総費用・外挿不確かさが詰められる。
- 点源・1 媒質・m_cert=24 のみ。閾値 k=n/100 固定の安定性は Exp160、y/z 周期・非立方・他媒質は Exp161、窓パラメータ総合は Exp162 の計画。
- 10M でも収束しきらないため、さらに大 H（100M 級、Exp083 で ~20 分）か、tail 質量の解析的/モデル側の補正が必要。MC だけで系統バイアスを消すのは非効率という負の結果。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\159-lognormal-h10m\src\main.cpp" -o "$root\build\exp159.exe"
& "$root\build\exp159.exe" 0 > "$root\experiments\159-lognormal-h10m\results\exp159-analog.txt" 2>&1
& "$root\build\exp159.exe" 1 > "$root\experiments\159-lognormal-h10m\results\exp159-window.txt" 2>&1
```

argv なし/`0`=analog、`1`=window。seed base 20261223、S=5、H=2,000,000/ variant、3D 16×16×16 xyz 周期、点源 (8,8,8)、24 Jacobi 場 f、ρ 証明閾値 0.95（ρ=0.9465）。トップレベル CMake に `add_subdirectory(experiments/159-lognormal-h10m)` 追加済み（ターゲット `exp159-lognormal-h10m`）。g++ 16.2.0 UCRT64 warning-free。

## 6. 出典

- **GitHub Issue #2**（残差・二次モーメント・尾/lognormal 方針の本家）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- ベース Exp123 `experiments/123-lognormal-h1m/`（H=1M、analog 1.6458/0.899、window 1.5155/0.828）。
- Exp118–122（lognormal 型 tail の Vuong 圧勝・閾値安定・E[W²] 予測・窓）、Exp093（窓 Hill 0.397→0.168）、Exp082/083（境界場 GPD/Hill の H=1M→100M での undecided/誤判定）、Exp091/092（源依存の尾）。
