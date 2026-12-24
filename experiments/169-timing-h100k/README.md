# Exp169 — H=100k chrono 複数 H 計時・3点 Amdahl/償却（Issue #4-1/#4-2・Exp154b/c）

- 日付: 2026-12-24
- 状態: 計測ハーネス拡張 完了（Exp168 chrono ハーネスの H=40,000→**100,000** 版。3D 16³ xyz 完全周期・中心源・b=0.15・S=5・窓 W=f [0.1,4]・複合判定・chrono 個別計時は Exp163/168 と同一。H・ラベル・ディレクトリ名のみ変更）。
- ベース: `experiments/168-timing-h40k/`（Exp163 chrono 計時・us/root・setup 込み総時間を継承）。MC ロジック・ρ 証明・窓 RR/分割・Welford は無変更。
- 番号注記: 実ディレクトリ `169-timing-h100k` は Exp154b/c 複数 H 計時分解の H=100k 実 MC を Exp163+ 自主枠番号で実施（H=10k Exp163、H=40k Exp168、H=100k 本 Exp169）。計画 Exp154b/c（厳密 W=Tref・親 seed SE/反復 CV・Amdahl K 精密化）との対応は、並行セッションの Exp166/167・`docs/02-roadmap.md`/`docs/references.md` 未コミット変更との混入を避けるため roadmap 後追いとし、本 README・Issue #4・コミットメッセージに記録する（Exp160–163/168 の番号注記運用、履歴リネームなし）。
- 分類: chrono wall time・us/root・cost・vc・gain は**実測**。同一精度総時間 T=setup+H_needed×us/root への外挿・Amdahl 償却 K・H_needed 推定は **C 区分（モデル）**。窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**。

---

## 1. 目的

Issue #4-2 の「前処理込み同一精度総実行時間 T=setup+H_needed×us/root」と Amdahl/償却の H 依存を、Exp163（H=10k）・Exp168（H=40k）に続く第3の H=100k・S=5（500k root/variant）で取得し、setup 固定費の比率低下と gain の H 依存傾向を3点で確認する。Exp154c が積み残す親 seed SE/反復 CV・厳密 W=Tref・H_needed 外挿の精密化は後続。

## 2. 結果（生データ `results/exp169-timing-h100k.txt`、g++16.2.0 UCRT64 `-O2`、PATH に `C:\msys64\ucrt64\bin`、UTF-8/LF 保存）

証明・停止（H/源非依存、Exp153–168 と同一）:

| m_pos | m_cert | ρ 区間 | tighten/scan | activate |
|---|---|---|---|---|
| 9 | 24 | [9.4168e-01, 9.4987e-01] | 1 / 178 | yes |

FOM（T_ref=analog 平均で正規化、H=100k S=5）:

| policy | mean/T | maxW/T | cost(step) | var×cost | regret | gain |
|---|---|---|---|---|---|---|
| never analog | 1.0000 | 153.5 | 27.4 | 2.2e-05 | 1.327 | 1.000 |
| window W=f [0.1,4] | 1.0008 | 22.26 | 33.2 | 1.6e-05 | 1.000 | 1.327 |

計時（steady_clock wall ms、500k root/variant）:

| stage | setup | MC analog | MC window | us/root an/win | setup/MC an/win |
|---|---|---|---|---|---|
| H=100k | 25.7 | 727.8 | 996.1 | 1.456 / 1.992 | 3.5% / 2.6% |

setup 込み単独総時間 H=100k: analog 753.5ms、window 1021.8ms（比較用。ハーネスは FOM 参照のため両法を実行。実運用は activate された法＝この場は window のみ）。

## 3. 3点比較と解釈

| H | setup ms | MC an/win ms | us/root an/win | setup/MC an/win | gain | vc an/win |
|---|---|---|---|---|---|---|
| 10k Exp163 | 26.4 | 81.3 / 102.0 | 1.625 / 2.039 | 32% / 26% | 1.983 | 3.2e-5 / 1.6e-5 |
| 40k Exp168 | 25.1 | 262.3 / 367.5 | 1.311 / 1.838 | 9.6% / 6.8% | 1.490 | 2.4e-5 / 1.6e-5 |
| 100k Exp169 | 25.7 | 727.8 / 996.1 | 1.456 / 1.992 | 3.5% / 2.6% | 1.327 | 2.2e-5 / 1.6e-5 |

- **setup 固定・Amdahl 的低下**: 場構築+ρ証明+Jacobi の setup は H=10k/40k/100k で 26.4/25.1/25.7ms と一定。MC は H にほぼ比例して伸び（analog 81.3→262.3→727.8ms、window 102.0→367.5→996.1ms）、setup/MC 比は 32/26%→9.6/6.8%→3.5/2.6% と単調低下。大 H では certScan/Jacobi 固定費が相対的に無視でき、Exp074/075 の償却 K 議論は「裾が軽く窓 MC 追加が無駄な場（Exp160 gain0.940）」に限定される、という Exp168 の対比を3点が支持する。
- **gain の H 依存と窓 OH**: 窓の root あたり輸送 OH は全 H で +25–40%（wall/負荷・キャッシュノイズ、us/root は 1.31–1.63 / 1.84–2.04 で変動）。window の var×cost は H=10k/40k/100k で 1.6e-5 に安定する一方、analog は 3.2e-5→2.4e-5→2.2e-5 と H 増で低下し、gain は 1.983→1.490→1.327 と緩やかに収束方向へ下がる。それでも H=100k・500k root で窓は regret 1.000・gain1.327 と明確に有利（maxW/T 153.5→22.3、裾の重い周期場で RR/分割が効く）。裾が軽い Exp155（0.994）/Exp160（0.940）では同じ正の OH が分散低減を上回り得、ρ/mCert 証明値が源/b/H でほぼ同一なのに窓価値が gain 0.94–1.98 にばらつく Issue #4 の中心的限界を、計時と H スケーリングの両面で補強する。
- C 区分（未実測の外挿）: 同一精度に必要な H_needed と T=setup+H_needed×us/root の analog/window 比較、Amdahl 償却 K の一般化、親 seed ごとの SE・反復 CV、厳密随伴 W=Tref は Exp154c。本実験の ms/us は各 S=5・1 反復の wall time でマシン負荷・ビルド・static link に依存。頑健なのは setup が H 非依存の固定費、setup/MC 比の単調低下、窓 OH が正、window vc の H 安定と gain の H/裾依存、という傾向と FOM 実測。

## 4. 失敗・限界・次

- H=10k/40k/100k の3点・各 S=5・1 反復。wall ms/us の絶対値と OH 比率（+25.5%/+40.2%/+36.8%）は測定ノイズを含み、複数 seedBase 反復・親 SE/反復 CV・H=1M/10M 級の計時は Exp154c/後続。厳密随伴 W=Tref・T_ref 自己無整合チェックも Exp154c で未実装。2D κ ハーネス（Exp165/167）への chrono 接続と setup 損益は Issue #4 最新 κ 提案の項目3で、並行 Exp167（深部 adaptive κ）のコミット/プッシュ後に共通化。Roofline 実ベンチマーク Exp156-analytics/156b、窓パラメータ総合 Exp162-analytics/後続、ρ≥1 別表・aScale/2D/1D・certScan ガード Exp155b/161b、クロス項は長期ブロック。
- 並行セッションが Exp166/167 と `docs/02-roadmap.md`/`docs/references.md` を未コミットで保持しているため、本増分の git add は `experiments/169-timing-h100k` と `CMakeLists.txt` のみに限定し（`git commit --only -- <paths>`）、並行の docs/166/167 はステージしない。roadmap の Exp168/169・Exp154b-c 対応注記は並行コミット/プッシュと docs M クリア後のクリーンな窓で後追いする。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free・exit 0。main.cpp・CMakeLists・results は UTF-8/LF 保存。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\169-timing-h100k\src\main.cpp" -o "$root\build\exp169.exe"
& "$root\build\exp169.exe"
```

seed base `20261223`、S=5、H=100,000、窓 W=f [0.1,4]、ρ 証明閾値 0.95、b=0.15、gx=gy=gz=16、中心源。トップレベル CMake に `add_subdirectory(experiments/169-timing-h100k)` 追加（ターゲット `exp169-timing-h100k`）。

## 6. 出典

- **GitHub Issue #4**（#4-1 個別計時、#4-2 同一精度総費用・Amdahl/償却・効率上限、#4-3 係数場・源、最新 κ 一般化提案）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp168 `experiments/168-timing-h40k/`（H=40k）・Exp163 `experiments/163-timing-harness/`（H=10k chrono）、FOM Exp153（gain1.983）・Exp154（H=40k gain1.490）・Exp155（0.994）・Exp156（1.213）・Exp157-analytics（効率上限 C 区分）・Exp160（0.940）・Exp161（1.332）・Exp162（1.983）。
- 償却・総時間の先行 Exp074/075/076（源位置・setup 償却 K・3D setup スケーリング L=16/20/24）、Exp065/067/070（裾依存・複合ガード）、Exp071/072/073（源掃引と予測不能な源側指標）。
