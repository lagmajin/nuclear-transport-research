# Exp168 — H=40k chrono 複数 H 計時（Issue #4-1/#4-2・Exp154b/c Amdahl/償却）

- 日付: 2026-12-24
- 状態: 計測ハーネス拡張 完了（Exp163 chrono ハーネスの H=10,000→**40,000** 版。3D 16³ xyz 完全周期・中心源・b=0.15・S=5・窓 W=f [0.1,4]・複合判定・chrono 個別計時は Exp163/exp070 と同一。H とラベル・ディレクトリ名のみ変更）。
- ベース: `experiments/163-timing-harness/`（chrono setup/MC 計時・us/root・setup 込み総時間の出力をそのまま継承）。MC ロジック・ρ 証明・窓 RR/分割・Welford は無変更。
- 番号注記: 実ディレクトリ `168-timing-h40k` は Exp154b/c が積み残した**複数 H 計時分解**の H=40k 実 MC を Exp163+ 自主枠の番号で実施（H=10k は Exp163）。計画 Exp154b（chrono/Tref/親SE）・Exp154c（厳密 W=Tref・親 SE/反復 CV・複数 H・Amdahl K 精密化）との対応は、並行セッションの Exp166/167・`docs/02-roadmap.md`/`docs/references.md` 未コミット変更との混入を避けるため roadmap 後追いとし、本 README と Issue #4・コミットメッセージに記録する（Exp160/161/162/163 の番号注記運用、履歴リネームなし）。
- 分類: chrono wall time・us/root・cost・vc・gain は**実測**。同一精度総時間 T=setup+H_needed×us/root への外挿・Amdahl 償却 K・H_needed 推定は **C 区分（モデル）**。窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**。

---

## 1. 目的

Exp163 で最新 exp070 統合ハーネスの chrono 個別計時を H=10k・S=5（50k root/variant）で取得した。Issue #4-2 が要求する「前処理込み同一精度総実行時間 T=setup+H_needed×us/root」と Amdahl/償却の H 依存を見るには、複数 H の計時点が必要。本 Exp168 は Exp154 が H=40k で gain 1.490 を既報の場面と同じ H=40k・S=5（200k root/variant）で chrono を回し、Exp163 の H=10k と対比する。

## 2. 結果（生データ `results/exp168-timing-h40k.txt`、g++16.2.0 UCRT64 `-O2`、PATH に `C:\msys64\ucrt64\bin`）

証明・停止（H/源非依存、Exp153–163 と同一）:

| m_pos | m_cert | ρ 区間 | tighten/scan | activate |
|---|---|---|---|---|
| 9 | 24 | [9.4168e-01, 9.4987e-01] | 1 / 178 | yes |

FOM（T_ref=analog 平均で正規化、H=40k S=5）:

| policy | mean/T | maxW/T | cost(step) | var×cost | regret | gain |
|---|---|---|---|---|---|---|
| never analog | 1.0000 | 153.4 | 27.4 | 2.4e-05 | 1.490 | 1.000 |
| window W=f [0.1,4] | 0.9987 | 20.39 | 33.1 | 1.6e-05 | 1.000 | 1.490 |

計時（steady_clock wall ms、200k root/variant）:

| stage | setup(場+ρ証明) | MC analog | MC window | us/root analog | us/root window |
|---|---|---|---|---|---|
| H=40k | 25.1 | 262.3 | 367.5 | 1.311 | 1.838 |
| H=10k（Exp163） | 26.4 | 81.3 | 102.0 | 1.625 | 2.039 |

setup 込み単独総時間 H=40k: analog 287.4ms、window 392.7ms（比較用。ハーネスは FOM 参照のため両法を実行し、全 MC は setup 1回 +262.3+367.5=654.9ms。実運用は activate された法＝この場は window のみ）。

## 3. 解釈

- **setup 固定費の Amdahl 的低下**: 場構築+ρ証明+Jacobi の setup は H=10k 26.4ms → H=40k 25.1ms と H によらずほぼ一定。MC は H に比例して 81.3→262.3ms（analog、3.23×）、102.0→367.5ms（window、3.60×）に伸び、setup/MC 比は analog 32%→9.6%、window 26%→6.8% に低下した。H が大きいほど certScan/Jacobi の固定費は相対的に無視でき、Exp074/075 の償却 K 議論（x=4 源 ~1,579 クエリ、単発では setup 負）は「裾が軽く窓 MC 追加自体が無駄な場（Exp160 gain0.940）」に限定され、重い裾の中心/周期場では H=10k でも setup 26ms が窓 MC 追加 20.7ms と同程度ながら gain1.98 で相殺、H=40k では setup 比率低下でさらに償却が容易、という対比が計時で裏打ちされる。
- **窓 OH と分散低減の H 依存**: 窓の root あたり輸送コストは analog 比 +25.5%（H=10k: 2.039/1.625）〜 +40.2%（H=40k: 1.838/1.311、wall ノイズ・キャッシュ・負荷で絶対 us/root は変動）。var×cost は window が H=10k/40k とも 1.6e-5 で安定する一方、analog は 3.2e-5（H=10k）→2.4e-5（H=40k）に低下し、gain は 1.983→1.490 に縮んだ。それでも H=40k で窓は regret 1.000・gain1.490 と明確に有利。裾が軽く窓非効率な Exp155（b=0, 0.994）・Exp160（x=4, 0.940）では、この +25–40% の root OH が分散低減を上回り得る。ρ/mCert 証明値は源・b・形状・H によらずほぼ同一（ρ≈0.94–0.95, m_cert=24/35）なのに窓価値が gain 0.94–1.98 にばらつく Issue #4 の中心的限界を、計時コストと H 依存の両面で補強する。
- C 区分（未実測の外挿）: 同一精度に必要な H_needed と T=setup+H_needed×us/root の analog/window 比較、Amdahl 償却 K の一般化、親 seed ごとの SE・反復 CV、厳密随伴 W=Tref 参照は Exp154c。本実験の ms/us は H=10k/40k・各 S=5 の wall time でマシン負荷・ビルド・static link に依存する。頑健なのは setup が H 非依存の固定費であること、setup/MC 比が H で下がること、窓 root OH が正で var×cost を半減〜安定化すること、gain が H とともに緩やかに下がるが重い裾では >1 を保つこと、という傾向と FOM 実測値。

## 4. 失敗・限界・次

- H=10k/40k の2点・各1反復。wall ms の絶対値・us/root 比率（+25.5% vs +40.2%）は測定ノイズを含み、複数 H（100k 等）・複数 seedBase 反復・親 SE/反復 CV で Exp154c。厳密随伴 W=Tref・T_ref 自己無整合チェックも Exp154c で未実装。Roofline 実ベンチマーク Exp156-analytics/156b、窓パラメータと判定の総合 Exp162-analytics/後続、ρ≥1 別表・aScale/2D/1D・certScan ガード Exp155b/161b、クロス項は長期ブロック。
- 並行セッションが Exp166/167 と `docs/02-roadmap.md`/`docs/references.md` を未コミットで保持していたため、本増分の git add は `experiments/168-timing-h40k` と `CMakeLists.txt` のみに限定し、roadmap/references はステージしていない。roadmap の Exp168 行・Exp154b/c 対応注記は並行コミット/プッシュ後のクリーンな窓で後追いする。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free・exit 0。main.cpp・CMakeLists は LF 正規化済み。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\168-timing-h40k\src\main.cpp" -o "$root\build\exp168.exe"
& "$root\build\exp168.exe" | Tee-Object "$root\experiments\168-timing-h40k\results\exp168-timing-h40k.txt"
```

seed base `20261223`、S=5、H=40,000、窓 W=f [0.1,4]、ρ 証明閾値 0.95、b=0.15、gx=gy=gz=16、中心源。トップレベル CMake に `add_subdirectory(experiments/168-timing-h40k)` 追加（ターゲット `exp168-timing-h40k`）。

## 6. 出典

- **GitHub Issue #4**（#4-1 個別計時、#4-2 同一精度総費用・Amdahl/償却・効率上限、#4-3 係数場・源）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp163 `experiments/163-timing-harness/`（H=10k chrono）、FOM 比較 Exp153（H=10k gain1.983）・Exp154（H=40k gain1.490・Amdahl/償却）・Exp155（b=0 0.994）・Exp156（b=0.30 1.213）・Exp157-analytics（効率上限 C 区分）・Exp160（x=4 0.940）・Exp161（y=4 1.332）・Exp162（z=4 1.983）。
- 償却・総時間の先行 Exp074/075/076（源位置・setup 償却 K）、Exp065/067/070（裾依存・複合ガード）、Exp071/072/073（源掃引と予測不能な源側指標）。
