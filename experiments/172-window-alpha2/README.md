# Exp172 — 窓 RR 閾値 alpha=0.2 感度（Issue #4 窓パラメータ系統掃引 第2点・RR 不活性の負結果）

- 日付: 2026-12-24
- 状態: 窓パラメータ感度 完了（Exp169 chrono/3D 16³ xyz 完全周期・中心源・b=0.15・H=100k・S=5・窓 W=f・複合判定はそのままに、RR 下限閾値 `alpha` を 0.1→**0.2** に変更。beta=4.0 は固定）。
- ベース: `experiments/169-timing-h100k/`（alpha=0.1/beta=4.0, H=100k, gain1.327）。変更は `const double alpha = 0.1, beta = 4.0;` の alpha 値とラベルのみ。MC ロジック・ρ 証明・場・seed・H・beta は Exp169 と同一。
- 番号注記: 実ディレクトリ `172-window-alpha2` は Issue #4 窓パラメータ・RR/分割系統掃引の第2実測点に Exp172 番号を使用（第1点 Exp171 は分割閾値 beta=2.0）。roadmap 計画 Exp162（窓パラメータと判定の総合）はラベルで、複数 alpha/beta・連続窓・誤発動/見逃し総合は Exp162-analytics/後続（Exp160–163/168–171 の番号注記運用、履歴リネームなし）。
- 分類: 窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、FOM/maxW/cost は実測。alpha/beta は MC サンプリングの RR/分割閾値のみで certScan/ρ には非依存。本結果は **C 区分の限定的負結果**（1 seed・1 場で RR が不活性だったという観察で、RR 一般不要の証明ではない）。

---

## 1. 目的と RR ロジック

Issue #4 窓パラメータ系統掃引の第2点。Exp171 が分割上限 beta を 4.0→2.0 に下げて「過剰分割で cost が増え gain が 1.327→1.129 に低下、maxW は半減」という splitting 側の強い感度を出したのに対し、本 Exp172 は RR（ロシアンルーレット）側の下限閾値 alpha を 0.1→0.2 に上げ、RR の発火頻度・間引き強さの感度を Exp169 と同じ H=100k・場・seed で制御する。

exp070/Exp169 の runHistory（L277–292）の窓機構:

- `pred = w * W[next] / wRef`。
- `pred > beta`（4.0）: `nsplit=ceil(pred/beta)`（最大64）に分割（Exp171 で beta=2.0 を検証）。
- `pred < alpha`: `ps = pred / alpha` の確率で生存、`U(rng) >= ps` ならその経路を打ち切り（RR）、生存時は `w /= ps` で不偏補正。alpha を上げると RR が発火する pred 範囲が広がり（0.1 未満→0.2 未満）、かつ ps=pred/alpha が小さくなって殺されやすく・補正が大きくなる。
- never/analog は alpha=0.0 で機構ごとスキップ。

## 2. 結果（生データ `results/exp172-window-alpha2.txt`、g++16.2.0 UCRT64 `-O2`、S=5×H=100,000=500k root/variant、seed 20261223）

証明・停止（alpha/beta 非依存、Exp153–171 と同一）:

| m_pos | m_cert | ρ 区間 | tighten/scan | activate |
|---|---|---|---|---|
| 9 | 24 | [9.4168e-01, 9.4987e-01] | 1 / 178 | yes |

FOM（T_ref=analog 平均で正規化）:

| policy | mean/T | maxW/T | cost(step) | var×cost | regret | gain |
|---|---|---|---|---|---|---|
| never analog | 1.0000 | 153.5 | 27.4 | 2.2e-5 | 1.327 | 1.000 |
| window alpha=0.2 beta=4.0 | 1.0008 | 22.26 | 33.2 | 1.6e-5 | 1.000 | 1.327 |
| criterion（activate=yes→window） | 1.0008 | 22.26 | 33.2 | 1.6e-5 | 1.000 | 1.327 |

chrono 計時（参考、wall ms は負荷ノイズ）: setup 19.3ms、MC analog 563.3 / window 812.5ms、us/root 1.127 / 1.625、total 582.6 / 831.8ms。

**決定論的 MC の経路・maxW・cost・vc・mean・gain が Exp169（alpha=0.1, beta=4.0）と完全に同一**（Exp169: window 22.26 / 33.2 / 1.6e-5 / 1.327 / 1.0008）。never 側も Exp169/171 と同一（153.5 / 27.4 / 2.2e-5）。計時 wall ms だけが Exp169（setup25.7, MC 727.8/996.1, us-root1.456/1.992）と異なるが、step cost=33.2・経路・RNG 消費が同一なので、この差はマシン負荷・キャッシュによる測定ノイズであり、alpha 感度による性能差ではない。

## 3. 解釈 — RR 閾値の不活性（non-binding）と窓ノブの非対称性

- alpha を 0.1→0.2 に倍増しても MC 経路と全 FOM が変わらなかったことは、この中心源・重い裾の 3D xyz 完全周期場・b=0.15・窓 W=f [0.1,4]・H=100k・決定論 seed 20261223 の条件では、予測重み比 pred が RR 領域（alpha=0.1 なら <0.1、0.2 なら <0.2）に入る軽重み経路が発生しないか、RR が一度も発火しなかったことを強く示唆する。窓の分散制御は主に `pred>beta` の **splitting** が担い、RR は動作帯域下限の安全弁としてこの重い裾の場ではほぼ使われない、という機構的描像。
- Exp171 で beta 分割閾値を 4.0→2.0 に下げると splitting が多発し cost +67%・gain 1.327→1.129・maxW 半減と強い感度が出たのと対照的で、**窓パラメータは非対称・場依存**である: この場では分割ノブは効くが RR ノブは binding でない。Issue #4 の中心的限界（ρ/mCert 証明は有限性ゲートで窓効率・最適パラメータの予測器ではない）を、b/源/位置/H の制御に続きパラメータ軸でも補強する負/境界データ。
- **一般化への注意（C 区分の限定）**: 「RR が不要」という主張ではない。1 seed・S=5 pooled・決定論 RNG・1 場・窓 [0.1,4] の結果であり、裾の軽い場（Exp155 b=0、Exp160 x=4 源）、別 seedBase、alpha を更に広く（0.05/0.5/1.0）または W 範囲を変えた条件、非周期・吸収の強い媒質では RR が発火し alpha 感度・間引きの cost/vc 効果が出る可能性が残る。Exp159 の lognormal 尾が H=10M でも過小だったように、観測外の稀な軽/重経路が有限 H で出ていないだけの可能性もある。

## 4. 失敗・限界・次

- alpha=0.2 の1制御点・1 seed・H=100k。RR 発火回数の計数・alpha 広域スイープ（0.05/0.1/0.2/0.5/1.0）・複数 seedBase・裾の軽い場（Exp155/160 系）での RR 感度・親 seed SE/反復 CV は Exp154c/Exp162-analytics/後続。beta 複数点（Exp171 は 2.0 の1点）・連続窓・W 範囲・複合判定の誤発動/見逃し総合も Exp162-analytics。厳密 W=Tref は Exp154c。2D κ ハーネス（Exp165/並行 Exp167）への chrono 接続・setup 損益は Issue #4 κ 提案項目3で並行 Exp167 後に共通化。ρ≥1 別表・aScale/2D/1D・certScan ガード Exp155b/161b、Roofline Exp156b、クロス項は長期ブロック。
- 並行セッションが Exp166/167 と `docs/02-roadmap.md`/`docs/references.md` を未コミットで保持しているため、本増分の git add は `experiments/172-window-alpha2` と `CMakeLists.txt` のみに限定し（`git commit --only -- <paths>`）、並行 docs/166/167 はステージしない。roadmap 後追いは並行コミット/プッシュと docs M クリア後のクリーンな窓で行う。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free・exit 0。main.cpp・CMakeLists・results は UTF-8/LF 保存。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\172-window-alpha2\src\main.cpp" -o "$root\build\exp172.exe"
& "$root\build\exp172.exe"
```

seed base `20261223`、S=5、H=100,000、**alpha=0.2**（Exp169 は 0.1）、beta=4.0、ρ 証明閾値 0.95、b=0.15、gx=gy=gz=16、中心源。トップレベル CMake に `add_subdirectory(experiments/172-window-alpha2)` 追加（ターゲット `exp172-window-alpha2`）。

## 6. 出典

- **GitHub Issue #4**（窓パラメータ・RR/分割系統掃引、効率上限・誤発動/見逃し、最新 κ 一般化提案）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp169 `experiments/169-timing-h100k/`（alpha0.1/beta4.0, H=100k, gain1.327）、第1点 Exp171 `experiments/171-window-beta2/`（beta2.0, gain1.129, 過剰分割）、Exp163 chrono ハーネス、exp070 `experiments/070-end-to-end-3d/`（runHistory L277–292 の RR/分割）。
- 制御 Exp153（gain1.983）・Exp155（b=0 0.994）・Exp156（b=0.30 1.213）・Exp160（x=4 0.940）・Exp161（1.332）・Exp162（z=4 1.983）・Exp168/170（H 計時・gain H 収束）。
- 窓 RR/分割・複合ガード Exp065/067/068/070、源掃引 Exp071/072/073、尾/lognormal Exp159（Issue #2）。
