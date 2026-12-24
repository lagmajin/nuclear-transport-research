# 04 — 実験ディレクトリ命名規則と分野カテゴリ

- 制定: 2026-12-24（オーナーから「純粋な番号増分だと分かりにくい、分野ごとの接頭語があるとよい」との提案）
- 状態: 方針記録。新規実験に適用。既存ディレクトリは**大量リネームしない**（後述）。

## 1. 新規命名規則: `NNN-<cat>-<slug>`

- `NNN`: 従来どおりの3桁実験番号（履歴・Issue・roadmap・コミットメッセージとの主キー）。番号ソートが `NNN-` 始まりで保たれる。
- `<cat>`: 下記の固定カテゴリ語彙から1つ。ハイフン区切りの短い接頭タグ。
- `<slug>`: 内容を表す記述的な英小文字・ハイフン。従来の `NNN-<slug>` の slug 部の先頭に cat を入れる形。
- 例: `174-win-seedbase2`（3D 窓/FOM/親 seed 系）、将来の `175-adj-...`、`176-tail-...`。
- CMake ターゲット名・`add_subdirectory(experiments/NNN-<cat>-<slug>)`・results/README/Issue の Exp 番号参照は従来どおり番号で紐づける。ディレクトリ名の cat は人間の目視分類用で、機械的な主キーは Exp 番号のまま。

## 2. カテゴリ語彙

| cat | 分野 | 既存の代表的な範囲（番号・ディレクトリ名から） |
|---|---|---|
| `win` | 3D/周期場の窓 RR/分割、ρ(M2) Collatz 証明・認証、FOM/var×cost/計時、親 seed/CI、source/barrier/shape の窓制御 | 060–076 の window/periodic/rr/cert/source 系、153–163、168–174 |
| `adj` | 1D/2D/3D 閉形式/分離モード随伴、κ（fixed/adaptive/dispersion）、source/direction bias、CADIS/FW-CADIS、ゼロ分散、multigrid/Jacobi 随伴 | 001–032、164–167、009–015、164-2d-distributed / 165-2d-adaptive-kappa / 166-2d-deep-source |
| `tail` | Hill/GPD/Vuong/bootstrap、lognormal/Weibull、尾・M2/二次モーメント・cross-term、support/ρ の尾側検証 | 033–059 の support/M2/rho/cert の一部、077–099 の tail/gpd/bootstrap/vuong/lognormal、111–112 cross、121–123 lognormal、159 |
| `light` | CG 照明・solid angle・form factor・radiosity・MIS・area/parallel light・quadrature・Duffry/edge/sampling | 100–152（dev スレッドの CG/照明/放射・積分系） |
| `vr` | 制御変数・antithetic・層化/一様でない源サンプリング・pilot/batch means・paired/holdout・source stratification | 084–099 の pilot/strat/antithetic/control/batch、116 replication、123-unoccluded-control-variate |
| `ana` | 分析・合成・効率上限/Amdahl/Roofline・索引・調査（C++/MC ターゲットを持たない成果物） | 157-efficiency-ceiling-analysis、docs/01-survey、docs/03-second-moment-thread、本ドキュメント |

境界にまたがる実験は「主な問い」で1つに決める（例: 窓ハーネスに親 seed 集計を足した Exp173/174 は `win`、κ の 2D 検証 Exp164–167 は `adj`）。roadmap と Issue の Exp 番号・完全ディレクトリ名が常に正典で、cat タグは補助。

## 3. 既存ディレクトリを大量リネームしない方針

- 230個前後の既存 `NNN-<slug>` を `NNN-<cat>-<slug>` に一括 `git mv` しない。理由:
  - git の追跡・履歴（`git log --follow` を越えた rename 検出）、Issue/PR/コメント・README・results・CMake `add_subdirectory` に埋まったパス参照、roadmap の番号-名前対応を広く壊し、EOL/改行 diff と合わせてレビュー不能な巨大変更になる（Exp124–152 移植・Exp166 統合・Exp168–172 の LF/EOL 整理で同種のリスクを確認済み）。
  - 番号の重複・ずれ（`067`/`068`/... の dev 並行二重、`157-` 二重、計画ラベル Exp154b/155b/156b/160–163 と実ディレクトリのずれ、並行 `164-167` の `2d-` 混在）は、Exp103/104・Exp156/157/158・Exp160–173 で一貫して「履歴リネームせず、完全ディレクトリ名と roadmap/Issue の注記で対応」してきた。これを継続する。
- カテゴリは後付けでも引ける。完全な番号→ディレクトリ名の機械対応は `experiments/` のソート一覧と `docs/02-roadmap.md` が既に持つ。主要・最近の Exp153–175 の分類は Issue #4 コメント・各 README・コミットメッセージと本ドキュメントの語彙で参照できる。全番号の cat バックフィルが必要なら、git mv ではなく**索引表（番号・cat・ディレクトリ・状態・Issue）を機械生成して docs に追加**する形を別窓で行う（ファイル実体は動かさない）。

## 4. 主要 Exp153–175 の分類例

| Exp | ディレクトリ | cat | 主題 |
|---|---|---|---|
| 153–156,158,160–163,168–174 | `NNN-...`（window/barrier/source/timing/parent/seedbase） | `win` | 3D 窓 RR/分割・ρ 証明・FOM/計時・源/位置/H/パラメータ感度・親 seed CI |
| 157-efficiency-ceiling-analysis | 同 | `ana` | Amdahl/償却/Roofline/効率上限の C++ ターゲットなし分析 |
| 157-noncubic-periodic | 同 | `win` | 非立方 24×12×12 周期場（窓/FOM 制御） |
| 159 | `159-lognormal-h10m` | `tail` | lognormal 尾・E[W²] 有限 H バイアス（Issue #2） |
| 164,165,166 | `164-2d-distributed-closed-form`, `165-2d-adaptive-kappa-adjoint`, `166-2d-deep-source-closed-form` | `adj` | 2D 閉形式/source+dir bias・κ・深部源・ゼロ分散/負結果 |
| 167 | （未完成 WIP、`build/parallel-wip/` に退避、master 未コミット） | `adj` | 深部 adaptive κ 候補（Exp166 負結果を受けた途中 WIP、見切り） |

過去 Exp001–152 の正確な cat はディレクトリ名の slug（`2d-`/`3d-`/`window`/`tail`/`gpd`/`light`/`mis`/`quadrature`/`control`/`antithetic`/`pilot`/`cert`/`rho`/`second-moment` 等）から概ね判定できる。完全な索引表は必要に応じ機械生成する。
