# Exp163 — chrono 個別計時ハーネス（Issue #4-1/#4-2・Exp154b 計時部分）

- 日付: 2026-12-24
- 状態: 計測ハーネス拡張 完了（3D 16³ xyz 完全周期・中心源 (8,8,8)・b=0.15・H=10k・S=5・窓 W=f [0.1,4]・複合判定は exp070/Exp153/162 と同一。`std::chrono::steady_clock` で setup と MC を個別計時）。
- ベース: `experiments/070-end-to-end-3d/`。main.cpp に chrono を追加し、(A) `#include <chrono>`、(B) `t0/tSetup/tNever/tAlways` と setup/MC ms・us/root の集計、(C) 計時表 cout の3変更のみ。MC ロジック・ρ 証明・窓 RR/分割・Welford 集計は無変更で、MC 結果が Exp153/162 と同一であることをもって非侵襲を確認。
- 番号注記: 実ディレクトリ `163-timing-harness` は roadmap 計画 **Exp163+（有望方向の自主追加枠）** の第1弾として、Exp154b が積み残していた chrono 個別計時を実施。Exp154b の残り（厳密随伴 W=Tref 参照、親 seed ごとの SE・反復 CV、複数 H での setup/MC 分解、Amdahl/償却 K 精密化）は Exp154c/後続として分離する。Exp160/161/162 の計画ラベルずれ注記と同じ運用で、履歴リネームは行わない。
- 分類: chrono wall time・us/root・cost・vc・gain は**実測**。Amdahl/償却・同一精度総実行時間 T=setup+H_needed×us/root への外挿は **C 区分（近似・モデル）**で、Exp157-efficiency-ceiling-analysis / Exp154 の分析と突き合わせる。窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**。

---

## 1. 目的（Issue #4-1 個別計時 / #4-2 同一精度総費用・Amdahl・償却）

Exp153–162 は var×cost・regret・gain の FOM と ρ 証明・MC 裾を蓄積したが、最新 exp070 統合ハーネス（複合判定・tighten・Welford）での**場構築・ρ 証明 setup と MC 輸送の個別 wall time** が未計測だった（Exp074/076 に古い ms 計測があるのみ）。Issue #4 が最初に要求した「前処理込み同一精度総実行時間 T=setup+H_needed×us/root を既存手法と比較」するための生計時データを、H=10k・S=5（50,000 root histories/variant）の1点で取得する。

## 2. 結果（生データ `results/exp163-timing.txt`、g++16.2.0 UCRT64 `-O2`、PATH に `C:\msys64\ucrt64\bin`）

証明・停止（源・計時追加の影響なし、Exp153/162 と同一）:

| m_pos | m_cert | ρ 区間 | tighten/scan iters | activate |
|---|---|---|---|---|
| 9 | 24 | [9.4168e-01, 9.4987e-01] | 1 / 178 | yes |

FOM（T_ref=analog 平均で正規化）:

| policy | mean/T | maxW/T | cost(step) | var×cost | regret | gain |
|---|---|---|---|---|---|---|
| never analog | 1.0000 | 152.8 | 27.4 | 3.2e-5 | 1.983 | 1.000 |
| window W=f [0.1,4] | 0.9919 | 14.19 | 33.1 | 1.6e-5 | 1.000 | 1.983 |

**新規 個別計時（steady_clock wall ms、S=5×H=10k=50k root/variant）**:

| stage timing | setup(場+ρ証明) | MC analog | MC window |
|---|---|---|---|
| wall ms | 26.4 | 81.3 | 102.0 |
| us/root-history | - | 1.625 | 2.039 |
| setup 込み単独総時間 ms | 107.7 (analog) | 128.4 (window) | - |

## 3. 解釈（実測比率と C 区分の外挿を分離）

実測から直接言えること:
- 窓法の輸送コストは root あたり 2.039/1.625 = **+25.5%**（mean step 27.4→33.1 の +20.8% と、RR/分割のオーバーヘッドに概ね対応）。それでも var×cost が 3.2e-5→1.6e-5 と半減し gain 1.983・regret 1.000 で、この重い裾の場では追加輸送コストを分散低減が相殺する。
- setup 26.4ms は 50k root の analog MC 81.3ms の 32%、window MC 102.0ms の 26%。window-analog の MC 時間差 20.7ms は窓の追加輸送コスト全体だが、setup 26.4ms はそれと同程度（~1.28×）。ρ 証明・Jacobi 場構築の固定費は小さくないが、H が大きくなるほど MC が H に比例して支配的になり setup 比率は下がる（Amdahl 的）。
- 裾が軽く窓が非効率だった Exp155（b=0, gain 0.994）・Exp160（x=4 源, gain 0.940）では、この +25.5% の root 輸送コストが分散低減を上回り得る。逆に Exp153/162（gain 1.983）・Exp156（b=0.30, 1.213）・Exp161（y=4, 1.332）の重い/中程度の裾では分散低減がコストを上回る。**ρ/mCert 証明値は源・b・形状によらずほぼ同一（ρ≈0.94–0.95, m_cert=24/35）なのに、窓の総費用価値は MC の裾と root あたりオーバーヘッドの兼ね合いで gain 0.94–1.98 にばらつく**という Issue #4 の中心的限界を、計時コストの実測が裏打ちする。

C 区分（モデル外挿、未実測）:
- 同一精度総時間 T=setup+H_needed×us/root の analog vs window 比較、Amdahl 償却 K、H=10k→40k で Exp153 gain 1.983→Exp154 gain 1.490 と下がった H 依存の分解は、複数 H・複数 seed の計時と親 SE/反復 CV、厳密 W=Tref 参照を待つ Exp154b/154c の課題。本実験の ms は H=10k・S=5・1 反復の絶対値で、マシン負荷・ビルド・static link に依存する。頑健なのは比率（us/root 1.625 vs 2.039、setup/MC 比 ~0.26–0.32、MC 差 20.7ms）と FOM 側の gain/regret である。
- 「setup 込み単独総時間」表（107.7/128.4ms）は、その法だけを setup から実行した場合の比較用。ハーネスは FOM 参照のため analog と window を**両方**実行するので、このプロセスの全 MC 時間は setup 1回 + 81.3 + 102.0 = 209.7ms（+cout）。実運用では activate された法（この場は window）だけを実行し、analog のフル MC は FOM/参照のためだけに回している。複合判定 activate 自体は certScan の ρ/mCert で決まり、analog pilot MC は必須ではない（exp070 判定ロジック）。

## 4. 失敗・限界・次

- chrono wall time は 1 反復・H=10k の絶対値で、親 seed ごとの SE・反復 CV・複数 H（10k/40k/100k）での setup/MC 分解・Amdahl/償却 K 精密化は Exp154b/154c。厳密随伴 W=Tref 参照法・T_ref 自己無整合チェックも Exp154c で未実装。Roofline 実ベンチマークは Exp156-analytics/Exp156b、窓パラメータと判定の総合は計画 Exp162（Exp162-analytics/後続番号）、ρ≥1 別表・aScale/2D/1D・certScan ガードは Exp155b/Exp161b、クロス項は長期ブロック。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free・exit 0。main.cpp は LF 正規化済み。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\163-timing-harness\src\main.cpp" -o "$root\build\exp163.exe"
& "$root\build\exp163.exe" | Tee-Object "$root\experiments\163-timing-harness\results\exp163-timing.txt"
```

seed base `20261223`、S=5、H=10,000、窓 W=f [0.1,4]、ρ 証明閾値 0.95、b=0.15、gx=gy=gz=16、中心源。トップレベル CMake に `add_subdirectory(experiments/163-timing-harness)` 追加済み（ターゲット `exp163-timing-harness`）。

## 6. 出典

- **GitHub Issue #4**（#4-1 個別計時、#4-2 同一精度総費用・Amdahl/償却・効率上限、#4-3 係数場・源）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp070 `experiments/070-end-to-end-3d/`、FOM 比較 Exp153（gain 1.983）・Exp154（H=40k, gain 1.490, Amdahl/償却）・Exp155（b=0, 0.994）・Exp156（b=0.30, 1.213）・Exp157-analytics（効率上限/Amdahl/Roofline 統合 C 区分）・Exp158（bx=6, 1.026）・Exp160（x=4, 0.940）・Exp161（y=4, 1.332）・Exp162（z=4, 1.983）。
- 計時・償却の先行 Exp074/075/076（源位置・総時間・setup 償却 K、x=4 ~1,579 クエリ）、Exp065/067/070（裾依存・複合ガード）、Exp071/072/073（源掃引と予測不能な源側指標）。
