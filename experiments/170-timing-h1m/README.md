# Exp170 — H=1M chrono 複数 H 計時・4点 gain 収束/Amdahl（Issue #4-1/#4-2・Exp154c）

- 日付: 2026-12-24
- 状態: 計測ハーネス拡張 完了（Exp169 chrono ハーネスの H=100,000→**1,000,000** 版。3D 16³ xyz 完全周期・中心源・b=0.15・S=5・窓 W=f [0.1,4]・複合判定・chrono 個別計時は Exp163/168/169 と同一。H・ラベル・ディレクトリ名のみ変更）。
- ベース: `experiments/169-timing-h100k/`（Exp163 chrono 計時・us/root・setup 込み総時間を継承）。MC ロジック・ρ 証明・窓 RR/分割・Welford は無変更。
- 番号注記: 実ディレクトリ `170-timing-h1m` は Exp154b/c 複数 H 計時の H=1M 実 MC を Exp163+ 自主枠番号で実施（H=10k Exp163、40k Exp168、100k Exp169、1M 本 Exp170）。計画 Exp154c（厳密 W=Tref・親 seed SE/反復 CV・Amdahl K 精密化・H_needed 外挿）との対応は、並行セッションの Exp166/167・`docs/02-roadmap.md`/`docs/references.md` 未コミット変更との混入を避けるため roadmap 後追いとし、本 README・Issue #4・コミットメッセージに記録する（Exp160–163/168/169 の番号注記運用、履歴リネームなし）。
- 分類: chrono wall time・us/root・cost・vc・gain・maxW は**実測**。同一精度総時間 T=setup+H_needed×us/root への外挿・Amdahl 償却 K・H_needed 推定は **C 区分（モデル）**。窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**。

---

## 1. 目的

Issue #4-2 の「前処理込み同一精度総実行時間 T=setup+H_needed×us/root」と Amdahl/償却・gain の H 依存を、Exp163（10k）・Exp168（40k）・Exp169（100k）に続く H=1M・S=5（5M root/variant）で取得し、窓 FOM と setup 固定費の H 収束を4点で確認する。Exp154c が積み残す親 seed SE/反復 CV・厳密 W=Tref・H_needed の精密外挿は後続。

## 2. 結果（生データ `results/exp170-timing-h1m.txt`、g++16.2.0 UCRT64 `-O2`、PATH に `C:\msys64\ucrt64\bin`、UTF-8/LF 保存）

証明・停止（H/源非依存、Exp153–169 と同一）:

| m_pos | m_cert | ρ 区間 | tighten/scan | activate |
|---|---|---|---|---|
| 9 | 24 | [9.4168e-01, 9.4987e-01] | 1 / 178 | yes |

FOM（T_ref=analog 平均で正規化、H=1M S=5）:

| policy | mean/T | maxW/T | cost(step) | var×cost | regret | gain |
|---|---|---|---|---|---|---|
| never analog | 1.0000 | 473.1 | 27.4 | 2.2e-05 | 1.318 | 1.000 |
| window W=f [0.1,4] | 1.0000 | 26.85 | 33.2 | 1.6e-05 | 1.000 | 1.318 |

計時（steady_clock wall ms、5M root/variant）:

| stage | setup | MC analog | MC window | us/root an/win | setup/MC an/win |
|---|---|---|---|---|---|
| H=1M | 22.6 | 6645.2 | 8870.1 | 1.329 / 1.774 | 0.34% / 0.25% |

setup 込み単独総時間 H=1M: analog 6667.8ms、window 8892.7ms（比較用。ハーネスは FOM 参照のため両法を実行。実運用は activate された法＝この場は window のみ）。

## 3. 4点比較と解釈

| H | setup ms | MC an/win ms | us/root an/win | setup/MC an/win | gain | vc an/win | maxW an/win |
|---|---|---|---|---|---|---|---|
| 10k Exp163 | 26.4 | 81.3 / 102.0 | 1.625 / 2.039 | 32% / 26% | 1.983 | 3.2e-5 / 1.6e-5 | 152.8 / 14.2 |
| 40k Exp168 | 25.1 | 262.3 / 367.5 | 1.311 / 1.838 | 9.6% / 6.8% | 1.490 | 2.4e-5 / 1.6e-5 | 153.4 / 20.4 |
| 100k Exp169 | 25.7 | 727.8 / 996.1 | 1.456 / 1.992 | 3.5% / 2.6% | 1.327 | 2.2e-5 / 1.6e-5 | 153.5 / 22.3 |
| 1M Exp170 | 22.6 | 6645 / 8870 | 1.329 / 1.774 | 0.34% / 0.25% | 1.318 | 2.2e-5 / 1.6e-5 | 473.1 / 26.9 |

- **gain の H 収束プラトー**: gain は 1.983→1.490→1.327→1.318 と H=100k→1M でほぼ横ばい。analog の var×cost が 3.2e-5（10k）→2.4e-5（40k）→2.2e-5（100k/1M）と H≥100k で頭打ちになり、window は全 H で 1.6e-5 と安定する。小 H の gain 1.98 は analog 側の有限 H 分散過大（pooled される稀な重み・Welford 収束前）に由来し、H が十分大きくなると窓 RR/分割の真の総費用改善は var×cost 比で ~1.32 に落ち着く、と読める。それでも窓は全 H で regret 1.000・gain>1（重い裾の周期場で RR/分割が maxW と vc を抑える）。窓の root あたり輸送 OH は +25–36%（wall/負荷・キャッシュノイズ、us/root 1.31–1.63 / 1.77–2.04）だが、重い裾では分散低減がこれを相殺する。裾が軽い Exp155（0.994）/Exp160（0.940）では同じ OH が分散低減を上回り、ρ/mCert 証明値が源/b/H でほぼ同一なのに窓価値が gain 0.94–1.98 にばらつく Issue #4 の中心的限界は、H 収束後も裾・媒質依存として残る。
- **setup 償却の H 依存**: setup（場構築+ρ証明+Jacobi）は 22.6–26.4ms の H 非依存固定費。MC は H にほぼ比例し（100k→1M で 728→6645ms =9.1倍、window 996→8870 =8.9倍、H 10倍に対し亜比例〜ほぼ比例）、setup/MC 比は 32/26%→9.6/6.8%→3.5/2.6%→0.34/0.25% と単調低下。大 H の周期場では certScan/Jacobi 固定費は償却上ほぼ無視でき、Exp074/075 の償却 K（x=4 源 ~1,579 クエリ等）は「裾が軽く窓 MC 追加自体が無駄な小 H・源 x=4 の場（Exp160）」に限定される、という Exp168/169 の対比を4点が支持する。
- **maxW の極値性**: analog maxW/T は H=10k/40k/100k で ~153 だったのが H=1M で 473.1 に跳ねた。履歴数 H が増えるほど観測される稀な大重み（尾）が現れる極値統計的挙動で、Issue #2 の尾/lognormal・有限 H バイアス（Exp159 で H=10M でも lognormal 外挿が analog ~10%/window ~17% 過小）と接続する。window は maxW/T を 14–27 に強く抑え、H=1M でも 26.9。FOM は vc ベースなので maxW は参考指標だが、窓が極端な尾の発生確率と影響を抑える効果は大 H でも持続する。
- C 区分（未実測の外挿）: H_needed と T=setup+H_needed×us/root の analog/window 厳密比較、Amdahl K の一般化、親 seed ごとの SE・反復 CV、厳密随伴 W=Tref は Exp154c。wall ms/us は各 S=5・1 反復でマシン負荷・ビルド・static link に依存。H=10M の窓 FOM 計時は本実験では未実施（lognormal 尾の Exp159 H=10M とは別系統）。頑健なのは setup 固定・setup/MC 比の単調低下・窓 OH 正・gain の H 収束 ~1.32 と裾/媒質依存・window vc の H 安定、という傾向と FOM 実測。

## 4. 失敗・限界・次

- H=10k/40k/100k/1M の4点・各 S=5・1 反復。wall ms/us の絶対値と OH 比率は測定ノイズを含み、複数 seedBase 反復・親 SE/反復 CV・H=10M 級の窓計時は Exp154c/後続。厳密随伴 W=Tref・T_ref 自己無整合チェックも Exp154c で未実装。2D κ ハーネス（Exp165/並行 Exp167）への chrono 接続と setup 損益は Issue #4 最新 κ 提案の項目3で、並行 Exp167（深部 adaptive κ）のコミット/プッシュ後に共通化。Roofline 実ベンチマーク Exp156-analytics/156b、窓パラメータ sweep Exp162-analytics/後続、ρ≥1 別表・aScale/2D/1D・certScan ガード Exp155b/161b、クロス項は長期ブロック。
- 並行セッションが Exp166/167 と `docs/02-roadmap.md`/`docs/references.md` を未コミットで保持しているため、本増分の git add は `experiments/170-timing-h1m` と `CMakeLists.txt` のみに限定し（`git commit --only -- <paths>`）、並行の docs/166/167 はステージしない。roadmap の Exp168/169/170・Exp154b-c 対応注記は並行コミット/プッシュと docs M クリア後のクリーンな窓で後追いする。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free・exit 0。main.cpp・CMakeLists・results は UTF-8/LF 保存。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\170-timing-h1m\src\main.cpp" -o "$root\build\exp170.exe"
& "$root\build\exp170.exe"
```

seed base `20261223`、S=5、H=1,000,000、窓 W=f [0.1,4]、ρ 証明閾値 0.95、b=0.15、gx=gy=gz=16、中心源。トップレベル CMake に `add_subdirectory(experiments/170-timing-h1m)` 追加（ターゲット `exp170-timing-h1m`）。

## 6. 出典

- **GitHub Issue #4**（#4-1 個別計時、#4-2 同一精度総費用・Amdahl/償却・効率上限、#4-3 係数場・源、最新 κ 一般化提案）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp169 `experiments/169-timing-h100k/`（H=100k）・Exp168（H=40k）・Exp163（H=10k chrono）、FOM Exp153（gain1.983）・Exp154（H=40k gain1.490）・Exp155（0.994）・Exp156（1.213）・Exp157-analytics（効率上限 C 区分）・Exp160（0.940）・Exp161（1.332）・Exp162（1.983）。
- 尾/lognormal・極値 Exp159（H=10M lognormal 外挿 ratio 0.893/0.829、Issue #2）、Exp082/083（GPD/Hill 境界 undecided）、償却・総時間 Exp074/075/076（源位置・setup K・3D setup スケーリング）、Exp065/067/070（裾依存・複合ガード）、Exp071/072/073（源掃引と予測不能な源側指標）。
