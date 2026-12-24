# Exp171 — 窓分割閾値 beta=2.0 感度（Issue #4 窓パラメータ系統掃引 第1点）

- 日付: 2026-12-24
- 状態: 窓パラメータ感度 完了（Exp169 chrono/3D 16³ xyz 完全周期・中心源・b=0.15・H=100k・S=5・窓 W=f・複合判定はそのままに、RR/分割の上限閾値 `beta` を 4.0→**2.0** に変更。alpha=0.1 は固定）。
- ベース: `experiments/169-timing-h100k/`（Exp163 chrono 計時・Exp168/169 の H 計時ハーネス）。変更は `const double alpha = 0.1, beta = 4.0;` の beta 値とラベルのみ。MC ロジック・ρ 証明・場・seed・H は Exp169 と同一。
- 番号注記: 実ディレクトリ `171-window-beta2` は Issue #4 が計画する窓パラメータ・RR/分割系統掃引の第1実測点に Exp171 番号を使用。roadmap 計画 Exp162（窓パラメータと判定の総合）はラベルで、複数 beta/alpha・連続窓・誤発動/見逃し総合は Exp162-analytics/後続として分離する（Exp160–163/168–170 の番号注記運用、履歴リネームなし）。
- 分類: 窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、chrono/FOM/maxW/cost は実測。beta は MC サンプリングの RR/分割閾値のみで certScan/ρ には非依存（証明値は Exp153–170 と同一）。

---

## 1. 目的と窓 RR/分割ロジック

Issue #4 の中心テーマ（窓 RR/分割の効率上限・パラメータ頑健性・誤発動/見逃し）に対し、固定 [0.1,4] の閾値感度を H=100k・Exp169 と同じ場・seed で制御実測する。exp070/Exp169 の runHistory（L277–292）の窓機構は:

- `pred = w * W[next] / wRef`（現在の重み w・次ノードの窓場 W・源基準 wRef による予測重み比）。
- `alpha > 0` のときのみ作動（never/analog は alpha=0.0 で機構ごとスキップ）。
- **分割**: `pred > beta`（既定 4.0）なら `nsplit = ceil(pred/beta)`（最大64）に分割し、スタックへ `w/nsplit` の粒子を nsplit−1 個追加、現在粒子も `w/=nsplit`。重い予測重みを ~beta 以下に分散する。
- **ロシアンルーレット**: `pred < alpha`（既定 0.1）なら `ps = pred/alpha` の確率で生存、`U>=ps` ならその経路を打ち切り、生存時は `w /= ps` で不偏補正。軽い重みを間引く。

alpha=0.1/beta=4.0 は窓 W=f [0.1,4] の動作帯域・RR/分割閾値に対応する。beta を下げると分割が高頻度・高 nsplit で発動し、maxW を強く抑える方向だが、粒子数・追跡 step と RR/分割補正が増える。本 Exp171 は beta=2.0 でそのトレードオフを Exp169（beta=4.0, H=100k）と直接比較する。

## 2. 結果（生データ `results/exp171-window-beta2.txt`、g++16.2.0 UCRT64 `-O2`、S=5×H=100,000=500k root/variant、seed 20261223）

証明・停止（alpha/beta 非依存、Exp153–170 と同一）:

| m_pos | m_cert | ρ 区間 | tighten/scan | activate |
|---|---|---|---|---|
| 9 | 24 | [9.4168e-01, 9.4987e-01] | 1 / 178 | yes |

FOM・計時（T_ref=analog 平均で正規化）:

| policy | mean/T | maxW/T | cost(step) | var×cost | regret | gain | us/root | MC ms |
|---|---|---|---|---|---|---|---|---|
| never analog | 1.0000 | 153.5 | 27.4 | 2.2e-5 | 1.129 | 1.000 | 1.090 | 545.2 |
| window beta=2.0 | 1.0008 | 10.95 | 55.6 | 1.9e-5 | 1.000 | 1.129 | 2.395 | 1197.3 |
| criterion（activate=yes→window） | 1.0008 | 10.95 | 55.6 | 1.9e-5 | 1.000 | 1.129 | - | - |

setup（場+ρ証明）= 17.9ms（H 非依存固定、wall 負荷で Exp169 25.7 とはばらつく）。setup 込み単独総時間 analog 563.1ms / window 1215.2ms。

## 3. Exp169（beta=4.0, H=100k）との対照・解釈

| 指標（window 法, H=100k） | beta=4.0 Exp169 | beta=2.0 Exp171 | 方向 |
|---|---|---|---|
| maxW/T | 22.26 | 10.95 | 強く抑制（半分） |
| mean cost (step) | 33.2 | 55.6 | +67%（過剰分割で粒子・追跡増） |
| var×cost | 1.6e-5 | 1.9e-5 | わずかに悪化 |
| gain vs never | 1.327 | 1.129 | 低下（それでも窓有利 regret1.000） |
| us/root window | 1.992 | 2.395 | +20%（分割 OH） |
| MC window ms | 996.1 | 1197.3 | 増加 |

- 分割閾値を半分にすると予測どおり maxW は 22.3→11.0 に単調に抑えられた。一方で `pred>2` で splitting が多発し、nsplit 増・スタック粒子・追跡 step が cost を 33.2→55.6（+67%）に押し上げ、計時 OH も us/root 1.99→2.40 に増えた。分散 vc は 1.6e-5→1.9e-5 とむしろわずかに悪化し、var×cost ベースの総費用 gain は 1.327→1.129 に下がった。
- これは「窓 RR/分割を強めれば maxW・分散が単調に良くなる」わけではなく、**過剰分割（over-splitting）では粒子数・RR/分割補正・追跡 cost が分散低減を上回り、総費用効率が落ちる**という窓パラメータ頑健性・効率上限の境界データ。この重い裾の 3D 周期場・H=100k では、既定の緩い閾値 [alpha=0.1, beta=4.0] が beta=2.0 より var×cost で優れる方向の実測である。Exp155（b=0, gain0.994）/Exp160（x=4 源, 0.940）の「裾が軽い場では窓 OH が分散低減を上回る」負の境界とも機構的に整合し、Issue #4 の中心的限界（ρ/mCert 証明は有限性ゲートで窓効率・最適パラメータの予測器ではない）をパラメータ軸で補強する。
- 注意: 1 seed（20261223）・S=5 pooled・H=100k・1 反復の結果で、vc 1.6 vs 1.9e-5・gain 1.327 vs 1.129 の微差には親 seed 間 SE・反復 CV・複数 seedBase による CI が未計算（Exp154c）。maxW 半減と cost +67%・us/root +20% は方向性が明確だが、vc/gain の有意性は Exp154c の親 seed 集計後に確定する。mean/T=1.0008 は平均保存のサンプル変動でバイアスではない。

## 4. 失敗・限界・次

- beta=2.0 の1制御点のみ。alpha 感度（RR 閾値）、複数 beta（1.0/3.0/4.0/8.0）、連続窓・W 範囲 [0.1,4] の掃引、複合判定 `ρLow>0.90 かつ mCert≥1.25·mPos` の誤発動/見逃し総合は Exp162-analytics/後続。親 seed SE/反復 CV・厳密 W=Tref・chrono 複数 H の精密化は Exp154c。2D κ ハーネス（Exp165/並行 Exp167）への chrono 接続・setup 損益は Issue #4 κ 提案項目3で並行 Exp167 後に共通化。ρ≥1 別表・aScale/2D/1D・certScan ガード Exp155b/161b、Roofline Exp156b、クロス項は長期ブロック。
- 並行セッションが Exp166/167 と `docs/02-roadmap.md`/`docs/references.md` を未コミットで保持しているため、本増分の git add は `experiments/171-window-beta2` と `CMakeLists.txt` のみに限定し（`git commit --only -- <paths>`）、並行 docs/166/167 はステージしない。roadmap 後追いは並行コミット/プッシュと docs M クリア後のクリーンな窓で行う。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free・exit 0。main.cpp・CMakeLists・results は UTF-8/LF 保存。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\171-window-beta2\src\main.cpp" -o "$root\build\exp171.exe"
& "$root\build\exp171.exe"
```

seed base `20261223`、S=5、H=100,000、alpha=0.1、**beta=2.0**（Exp169 は 4.0）、ρ 証明閾値 0.95、b=0.15、gx=gy=gz=16、中心源。トップレベル CMake に `add_subdirectory(experiments/171-window-beta2)` 追加（ターゲット `exp171-window-beta2`）。

## 6. 出典

- **GitHub Issue #4**（窓パラメータ・RR/分割系統掃引、効率上限・誤発動/見逃し、同一精度総費用、最新 κ 一般化提案）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp169 `experiments/169-timing-h100k/`（beta=4.0, H=100k, gain1.327）・Exp163 chrono ハーネス・exp070 `experiments/070-end-to-end-3d/`（runHistory L277–292 の RR/分割）。
- 制御 Exp153（gain1.983）・Exp155（b=0 0.994）・Exp156（b=0.30 1.213）・Exp160（x=4 0.940）・Exp161（1.332）・Exp162（z=4 1.983）・Exp168/170（H 計時・gain H 収束）。
- 窓 RR/分割・複合ガード Exp065/067/068/070、源掃引と予測不能な源側指標 Exp071/072/073、償却 Exp074/075/076。
