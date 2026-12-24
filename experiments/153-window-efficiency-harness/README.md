# Exp153 — 重み窓の効率上限計測ハーネス（Issue #4-1、end-to-end 初版）

- 日付: 2026-12-24
- 状態: 初版完了（3D 16³ xyz 周期・m_cert=24 の重い裾の停止場で、analog / 近似場窓 / 複合判定を同一 H で比較）。
- ベース: `experiments/070-end-to-end-3d/` の認証付き end-to-end ハーネスを統合・再実行。窓 RR/分割・ρ(M2) Collatz 証明・Welford 集計・複合有効化判定は Exp063–070 で検証済みの実装をそのまま使用。
- 分類ラベル: 窓（ロシアンルーレット/分割）は平均保存の不偏分散制御 **B**（重み補正 `w*=(1/6)/q`、RR は `ps=pred/alpha` で `w/=ps`、分割は `w/=nsplit`、いずれも平均保存）。ρ の Collatz–Wielandt 上界による有限性証明は **A 相当**。MC の平均・分散・`var*cost`・maxW は実測（統計的）。尾モデル等の C 相当の外挿は本実験では行わない。

---

## 1. 目的と Issue #4 上の位置づけ

Issue #4「分散判定・重み窓の効率上限を同一精度までの総費用で評価する」の最初の計測フェーズ。Exp063–076・Exp070・Exp074 で得られた RR/分割窓・近似重要度場 f・複合有効化判定・setup/償却の知見を、**効率が実測できる重い裾の 3D 周期停止場**で end-to-end に再統合し、生データを残す。

Issue #4 が要求する4法のうち、本 Exp153 初版では次の3法＋判定参照を同一条件で比較する（厳密随伴 W=T 参照法は Exp154 で追加）:

1. **通常法（never / analog）**: 窓なし（`alpha=0,beta=0`）。
2. **近似場窓（always / window W=f [0.1,4]）**: 予測スコア `pred = w·f(next)/f(src)` に窓を置き、`pred>beta` で分割、`pred<alpha` で RR。
3. **複合判定（criterion）**: `ρLow>0.90 かつ m_cert ≥ 1.25·m_pos` のときだけ窓を有効化。今回の場では `activate=yes` なので criterion 行は always と同一。

厳密な随伴解 T を窓場に使う参照法（性能上限の参照値）、chrono による場構築/M2/Collatz/MC の個別 ms、独立な親 seed ごとの SE と反復ばらつき、Amdahl `f/s` と償却点 K の精密化は **Exp154**、未使用の係数場（別バリア・aScale・非立方・2D/1D）での再検証と ρ≥1 の別表は **Exp155**、Roofline/演算数・帯域と総括は **Exp156** に分割した（roadmap Exp153–156 計画）。

## 2. 数学的な枠組み（既存実装の要約）

- 輸送: 3D 16×16×16、6 方向、xyz 完全周期（+x の x=gx 脱出が検出器）。層状吸収 `a(y)=0.20`（上下 1/4）/`0.10`（中央）、x=10 にバリア `b=0.15`、`s=1-a`。
- 重要度サンプリング: 隣接重要度 `I[d]`（exit は 1）に比例して方向を抽選し `q=I[d]/ΣI`、重みを `w *= (1/6)/q` で補正（平均保存）。
- 二次モーメント行列 `M2[i][j]=Σ_{d→j}(s_i/6)^2/q_d(i)`、有限分散 ⟺ `ρ(M2)<1`。Jacobi 場 f とべき乗/Collatz–Wielandt 両側上界で証明付き停止（`ρHigh≤0.95` で accept、accept 後に gap 1% まで締めて `[ρLow,ρHigh]` を出力）。
- 窓: 平均保存 RR/分割。`pred>4` で `nsplit=ceil(pred/4)`（上限64）に分割、`pred<0.1` で `ps=pred/0.1` の RR（生存時 `w/=ps`）。窓は平均を変えないので活性化がバイアスを導入しない（Exp063–070 で `|z|≤~2.6` を確認済み。本 Exp153 では z/親 SE は再計算していない）。
- 効率指標: `var*cost = sample variance × 平均粒子 step/履歴`（分散×単価）。`gain = (var*cost)_never/(var*cost)_window`、`regret = var*cost / min(never,always)`。`maxW/T_ref` は analog 平均を T_ref 推定にした最大スコア比。

## 3. 結果（生データ `results/exp153-harness.txt`、S=5 独立親 seed × H=10,000）

証明・停止:

| m_pos | m_cert | 締めた ρ 区間 | tighten iters | scan iters | activate |
|---|---|---|---|---|---|
| 9 | 24 | [9.4168e-01, 9.4987e-01] | 1 | 178 | yes |

比較表（T_ref は analog 平均で正規化）:

| policy | mean/T_ref | maxW/T_ref | mean cost (step/履歴) | var×cost | regret | gain vs never |
|---|---|---|---|---|---|---|
| never (analog) | 1.0000 | 1.528e+02 | 27.4 | 3.2e-05 | 1.983 | 1.000 |
| always (window W=f [0.1,4]) | 0.9919 | 1.419e+01 | 33.1 | 1.6e-05 | 1.000 | 1.983 |
| criterion（activate=yes → window と同一） | 0.9919 | 1.419e+01 | 33.1 | 1.6e-05 | 1.000 | 1.983 |

読み方:

- 重い裾の停止場（analog maxW/T≈153）で、窓は最大重みを **152.8→14.2（約1/11）** に抑え、`var*cost` を **3.2e-5→1.6e-5（約半分、gain 1.983）** にした。平均粒子 step は 27.4→33.1（**+21%**、分割/RR とその輸送）だが分散低減がそれを上回る（Exp063/Exp070 と同じ定性・定量）。
- `mean/T=0.9919`（窓）と analog 1.0000 の差は平均保存窓のサンプル変動であり、バイアスではない。親 SE・z の厳密な再計算は Exp154 で行う（本ハーネスは Welford の全履歴 sd/var と S=5 の独立 RNG 列 `seedBase+101(si+1)` を使うが、親ごとの vc 集計と反復間ばらつきは未出力）。
- 複合判定は `ρLow=0.9417>0.90` かつ `mCert=24 ≥ 1.25·mPos=11.25` を満たし activate=yes。この場では criterion は always と同じ窓を選び、regret=1.000（Exp068–070 の偽陽性/偽陰性ゼロの判定と整合）。

## 4. 失敗・限界・未解決（正直な記録）

- **chrono 個別計時は未追加**: 場構築(Jacobi f)・M2 構成・Collatz ρ 証明・MC 輸送/RR/分割の実時間 ms の分離は Exp153 初版では入れていない。コストは粒子 step（mean cost）と `var*cost`、scan/tighten 反復数で計測。Exp154 で `chrono` 区分計測と Amdahl `f/s`・償却点 K（Exp074/075 の 1,579/7,855 クエリ推定を精密化）を追加する。
- **厳密随伴 W=T 参照法は未実装**: 現状の窓場は証明停止した Jacobi 近似 f のみ。Issue #4 の「正確な随伴場参照（性能上限の参照値、一般の上限とは区別）」は Exp154 で高密度収束 T を追加して比較する。
- **親間 SE / 複数回反復のばらつき**: S=5 の独立親 seed と Welford 集計はあるが、親ごとの `var*cost`・複数 seedBase 反復の CV は Exp154。
- **未使用の係数場での再検証・ρ≥1 の別表・Roofline**: Exp155 / Exp156。本 Exp153 は 1 媒質・1 停止点（m_cert=24, ρ≈0.94–0.95）の end-to-end 初版。
- ビルド環境: 当初 PATH に `C:\msys64\ucrt64\bin` を入れないフルパス起動で g++ ドライバは動くが cc1plus/as/ld と UCRT64 DLL の探索でサブプロセスが診断なしに exit 1 した。Exp123 再現手順どおり PATH 先頭追加で解決。ソース・EOL（LF, BOM なし）は問題なかった。

## 5. 再現方法（Windows + MSYS2 UCRT64 g++ 16.2.0、C++17 標準のみ）

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\153-window-efficiency-harness\src\main.cpp" `
  -o "$root\build\exp153.exe"
New-Item -ItemType Directory -Force "$root\experiments\153-window-efficiency-harness\results" | Out-Null
& "$root\build\exp153.exe" | Tee-Object "$root\experiments\153-window-efficiency-harness\results\exp153-harness.txt"
```

- 実行時間: S=5×H=10,000 を never/always の2 MC（criterion は参照のみ）で、3D 16³・窓分割込みでも数秒〜30秒程度（マシン依存）。
- seed base `20261223`、親 si の RNG 列は `seedBase + 101·(si+1)`（Exp042 系と同じ規則）。3D 16×16×16 xyz 完全周期、点源 (8,8,8)、窓 W=f、`alpha=0.1, beta=4.0`、ρ 証明閾値 0.95。
- トップレベル `CMakeLists.txt` に `add_subdirectory(experiments/153-window-efficiency-harness)` を追加済み（ターゲット `exp153-window-efficiency-harness`）。

## 6. 出典

- **GitHub Issue #4**（分散判定・重み窓の効率上限を同一精度総費用で評価、ユーザー依頼の 7 リポジトリ横断性能上限分析）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース実験 Exp070 `experiments/070-end-to-end-3d/`（3D 周期・複合判定 end-to-end、roadmap Exp070）。
- 先行: Exp063–065（RR/分割・近似場 f・他場検証）、Exp066–068（有効化判定・ρ 余裕・複合ガード）、Exp074/075/076（総時間・setup 償却・計時）、Exp028（前処理込み同一精度総時間）、Exp089/109/114（窓付き ρ<1 の証明）。
- 関連 PR/ブランチ: 並行セッション `research/exp034-support-second-moment` の窓/計時スレッド（Issue #2 に Exp074–076 計時を報告済み、dev SHA `f3a05ad`/`54c694f`/`b23557e`）。master 側の統合・継続は Exp063–076 + Exp077–123、close-out マージ `2a95f4f`・記録 `321cb4a`。
