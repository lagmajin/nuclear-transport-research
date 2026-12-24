# Exp154 — 重み窓の総費用・H 依存・償却/Amdahl 統合計測（Issue #4-2）

- 日付: 2026-12-24
- 状態: 初版完了（標準 3D 16³ xyz 周期・m_cert=24 の重い裾の停止場で H=10k→40k の入れ子追加実行と、既存計時 Exp074/075/076/028/107 の統合分析）。
- ベース: `experiments/070-end-to-end-3d/`（認証付き end-to-end 複合判定ハーネス）。Exp153（H=10k）に続く Issue #4 の総費用・効率上限フェーズ。
- 分類: RR/分割窓は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、MC の mean/vc/cost/maxW は実測（B の分散制御の経験値）。Amdahl/償却点の外挿は単一タイミング・wall 変動・H 外挿を含む**仮定付きモデル予測（C 相当）**であり、実測と区別する。

---

## 1. 目的

Issue #4「分散判定・重み窓の効率上限を同一精度までの総費用で評価」のうち、総費用・H 依存・ばらつき・償却点・Amdahl 上限を、Exp153 の H=10k end-to-end 計測と Exp074/075/076/107 の H×4/計時データを使って定量整理する。厳密随伴 W=T 参照・chrono 個別 ms・親ごと SE の新規ハーネス拡張は Exp154b（次の増分）、未使用係数場と ρ≥1 別表は Exp155、Roofline 実測/総括は Exp156 に分割する（roadmap Exp153–156 計画）。

## 2. 実 MC 結果（生データ `results/exp154-h40k.txt`、S=5 独立親 seed × H=40,000、3D 16³ xyz 完全周期、点源 (8,8,8)、窓 W=f [0.1,4]）

証明・停止は Exp153/exp070 と同一の決定論的場: m_pos=9, m_cert=24, 締めた ρ=[0.9417,0.9499], scan 178 / tighten 1, activate=yes。

| H | policy | mean/T | maxW/T | mean cost (step/履歴) | var×cost | gain vs never |
|---|---|---|---|---|---|---|
| 10k (Exp153) | never | 1.0000 | 152.8 | 27.4 | 3.2e-5 | 1.000 |
| 10k (Exp153) | window | 0.9919 | 14.2 | 33.1 | 1.6e-5 | 1.983 |
| **40k (Exp154)** | never | 1.0000 | 153.4 | 27.4 | 2.4e-5 | 1.000 |
| **40k (Exp154)** | window | 0.9987 | 20.4 | 33.1 | 1.6e-5 | **1.490** |

criterion は activate=yes のため H=10k/40k とも window 行と同一（regret 1.000）。

読み方（Exp074/076/107 の既知結果と整合）:

- 窓側の `var*cost=1.6e-5` は H=10k→40k で不変。maxW/T は 14.2→20.4 と H で伸びた（Exp074: 10 源中 8 源で maxW/T が H と増加、固定閾値による pilot 判定が H で過小評価される失敗の再確認）。
- analog 側の `var*cost` は 3.2e-5→2.4e-5。重い裾の点源では analog 分散が H=40k でも真の二次モーメントに収束しきらず（Exp076: m=24 有限場でも analog relvar は H=160k で理論 1.831 の 0.44 倍、Exp083: H=100M でも GPD ξ は 0.44 付近）、H とともに推定 var が動く。このため実測 gain は 1.98→1.49 に変動した。**「窓の効果が H で消える」のではなく、analog の重い裾分散の有限 H 推定が不安定**であることによる（Exp075/076 の H 依存診断の限界と同じ注意）。
- mean/T は window 0.9919→0.9987、analog 1.0000 で、平均保存 RR/分割のバイアスではなくサンプル変動が H で緩和する方向（Exp063–070 で `|z|≤~2.6` を確認済み。本 Exp154 で z/親 SE は再計算していない）。
- 1 履歴平均 step は H に依存せず 27.4/33.1（窓は +21% の RR/分割・輸送コスト）。Exp107 は H=10k/40k で窓 sd/sd_th=0.815/0.813（H 不変、分散 ~0.66 倍）を報告しており、窓の分散低減自体は H に頑健な側面がある。実測 var*cost 比の変動は主に analog 裾の推定側に由来する。

## 3. 総費用・Amdahl・償却（既存実測 ms との統合、モデル予測は C 相当）

実測タイミング（Issue #2 コメント dev SHA `f3a05ad`/`54c694f`/`b23557e`、roadmap Exp074/075/076）:

- 3D 16³ xyz 周期・m≈24–26 の窓 setup（Jacobi 場 f + M2 + ρ 証明）: **19.8–23.9 ms**（Exp074）。setup-only scaling（Exp076、L=16/20/24, m=2L, 5 反復）: 31.5 / 85.0 / 155.3 ms、N 3.4× で setup 4.9×。
- Exp074 の MC 時間: no-window 0.188 / 3.88 / 0.121 ms、window 22.1 / 27.8 / 24.0 ms（源 x=4/8/12、H と単位の詳細は Exp074 results/Issue コメント。wall-clock 単一サンプルで H 外挿を含む）。
- 償却点（Exp075 算術外挿）: 同じ場・媒質で源/クエリを再利用するとして、窓 setup の break-even は **x=4 で ~1,579 クエリ、x=12 で ~7,855 クエリ**。x=8 は窓の per-query コストが高く break-even なし。

Amdahl モデル（仮定付き予測）: 1 クエリ総時間を `T = setup + H_needed·t_mc`、窓の MC 部分の実効高速化を `s ≈ gain`（var*cost 比。H=10k で 1.98、H=40k で 1.49。窓の +21% step は cost に既込み）、setup 比率 `f = setup/T` とすると、Amdahl 全体高速化は `1/((1−f)+f/s)`。単発・少数クエリでは Exp074 の setup 20–24ms に対し MC が 0.1–数 ms 規模なので f≈0.85–0.99 と setup 支配的で、`s` を大きくしても総時間は `~1/(1−f)` で頭打ち（窓を入れても単発では遅い、Exp074 の「window totals 22–28ms vs no-window 0.12–3.88ms」と整合）。K クエリで場・ρ 証明・setup を共有・再利用すると f が 1/K に下がり、MC の分散低減（必要 H を ~1/gain に削減）が効いて償却する。完全省略時の上限: ρ 証明をキャッシュ/源間共有し、場を高密度 Jacobi でなく近似 f で済ませ、M2/Collatz をウォームスタートすると setup 直列成分は削減できるが、**ρ(M2)<1 の有限性ゲートは省略すると Exp078–083 のように Hill/GPD が境界場を誤判定した経験的診断への格下げになる**（安全ゲートの省略は推奨しない）。

## 4. 失敗・限界・次（正直な記録）

- 本 Exp154 は H=40k の end-to-end MC と既存計時の統合分析で、chrono による場構築/M2/Collatz/MC の新規個別 ms 計測、厳密随伴 W=T 参照法、親ごと SE・複数 seedBase 反復の CV はハーネスに未追加（Exp154b）。Amdahl/償却 K は単一 wall サンプルと H 外挿を含む仮定付き C 予測で、実測の反復ばらつきは Exp154b/Exp156 で詰める。
- 単一媒質・単一停止点（3D 16³ xyz 周期 m_cert=24）。未使用の係数場（aScale=2、バリアなし/複数、非立方 24×12×12、2D/1D）と ρ≥1 の有限分散未確認設定の別表（固定 H の `|z|≤3` は有限性証拠でない）は Exp155。
- Roofline（Jacobi 5 点 stencil・M2・Collatz・MC 輸送の演算数/最小転送/演算強度と持続 GFLOP/s・帯域、Amdahl 完全省略上限、改善/見送り候補）は Exp156。
- ビルド: Exp153 と同じく `C:\msys64\ucrt64\bin` を PATH 先頭に追加（cc1plus/as/ld・UCRT64 DLL 探索）。g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\154-total-cost-h40k\src\main.cpp" -o "$root\build\exp154.exe"
& "$root\build\exp154.exe" | Tee-Object "$root\experiments\154-total-cost-h40k\results\exp154-h40k.txt"
```

seed base `20261223`（Exp070/Exp153 と同じ。H のみ 10000→40000 で入れ子追加比較）、S=5、3D 16³ xyz 完全周期、点源 (8,8,8)、窓 W=f [0.1,4]、ρ 証明閾値 0.95。トップレベル CMake に `add_subdirectory(experiments/154-total-cost-h40k)` 追加済み（ターゲット `exp154-total-cost-h40k`）。

## 6. 出典

- Issue #4（同一精度総費用・効率上限・Amdahl/Roofline）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp070 `experiments/070-end-to-end-3d/`、Exp153 `experiments/153-window-efficiency-harness/`（H=10k 生データ）。
- 計時・償却: Exp074/075/076（roadmap 338–348 行、Issue #2 コメント `f3a05ad`/`54c694f`/`b23557e`）、Exp028（同一精度総時間・3D 分離 exact Hn=1）、Exp107（窓 sd 比 H 不変 0.815/0.813）、Exp063–070（RR/分割・近似 f・複合判定）、Exp078–083（尾診断の境界場誤判定と ρ 証明の優位）。
