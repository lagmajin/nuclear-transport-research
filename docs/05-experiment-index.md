# 05 — 実験索引・分類方針（主題束 × 技術タグ逆引き・非破壊 tag index）

- 制定: 2026-12-24
- 契機: オーナーからの提案「`lagmajin/computational-optimization-research` と同じタイプの研究の分類の仕方を導入したい」。参考リポジトリの `experiments/README.md`（主題フォルダ索引＋タグ/層 逆引き表＋移行メモ、コミット `57961ce` "reorganize research into experiments/ domain folders with tag index"、移行セットアップ `da22f25`、方法論 `docs/methodology.md`）を調査し、その利点を nuclear-transport-research に**非破壊な tag index 方式**で導入する。
- 関連: カテゴリ語彙・新規命名規則は [04-naming-and-categories.md](04-naming-and-categories.md)、全 Exp の正確な番号→物理ディレクトリ対応は機械生成の [05-exp-paths.md](05-exp-paths.md)、研究の時系列正典は [02-roadmap.md](02-roadmap.md)。

## 1. 参考リポジトリの分類方式（要約）

`computational-optimization-research`（[GitHub](https://github.com/lagmajin/computational-optimization-research)）は2層を持つ:

1. **技術層ディレクトリ**（`simd/ memory/ cache/ gpu/ compiler/ autotuning/ numerical/ algorithms/`）はタグ語彙と研究範囲の定義・README として残し、実メモ・コード・結果は `experiments/` 配下に集約する。
2. **主題ドメイン束** `experiments/01-solvers-preconditioning` … `07-cross-domain-and-methodology`。各束は自己完結した実験単位（note + コード + 結果、または note 直置き）を持つ。横断する技術軸は**タグ**と「タグ/層 逆引き表」で引き、実験束を複数フォルダへ分割しない（単一物理配置）。
3. 索引表の列は `フォルダ | 実験束 | 主なタグ | 物理パス/旧パス`。移行は `git mv` で履歴保持し、旧→新パスを移行メモに記録。外部共通入力を含む poisson3d のような例外は物理パスを維持し、索引とタグ表からリンクする。
4. 記録フォーマットは methodology の note テンプレート（日付・環境・入力・ベースライン・変更・仮説・結果・考察・次）と「計測が先・1変更・負の結果も資産・再検証」原則で、nuclear の AGENTS.md 研究厳密性（計測・再現・z/CI・不偏/近似区分・完全記録）と相性が良い。

## 2. nuclear への適用: 物理移動でなく tag index を先に導入

nuclear は ~258 個の `experiments/NNN-slug/` フラット配置で、dev 並行の二重番号（067–123）、`157-` 二重、`164-167` の `2d-` 混在、`157-efficiency-ceiling-analysis` の非番号的 slug、CMake の多数の `add_subdirectory`、Issue/PR/results/README に埋まったパス参照、EOL/改行と rename 検出の履歴感度がある。参考リポジトリのような全 `git mv` ドメイン再編を1回で行うと、巨大 diff・パス更新漏れ・履歴追跡の分断・帰属の問題が生じ、Exp103/104・Exp156/157/158・Exp160–173 で一貫して避けてきた「履歴リネームせず完全ディレクトリ名と索引注記で対応」方針とも緊張する。

そこで参考方式の検索性の核心——**主題束の索引・技術タグ逆引き・物理/旧パス対応・移行メモ**——を、物理ディレクトリを動かさずに導入する:

- 物理配置は現行 `experiments/NNN-slug/` を**全て維持**（= 参考リポジトリの poisson3d 例外方針を全実験に適用する形）。
- 主題・タグの分類は本ファイルと [04](04-naming-and-categories.md) の語彙、番号→物理パスの正確対応は機械生成 [05-exp-paths.md](05-exp-paths.md)、時系列の正典は [02-roadmap.md](02-roadmap.md)・各 README・Issue が担う。
- 新規実験は `NNN-<cat>-<slug>` 形式（番号ソート維持・固定 cat 語彙）。最初の適用は Exp174 `174-win-seedbase2`（2026-12-24、第2 seedBase 親 seed CI 反復）。2つ目は Exp175 `175-ana-window-efficiency-synthesis`（ana、C++/MC ターゲットなし統合分析）、3つ目は Exp176 `176-win-timing-h200k`（win、H=200k chrono 実測）、4つ目は Exp177 `177-win-sourcez3-h200k`（win、z-offset source control）。
- 将来、参考リポジトリと同じ `experiments/NN-domain/` への段階的 `git mv` を行う場合は、ドメイン単位・1コミット、`git mv` 履歴保持、CMake `add_subdirectory`・README/results 相対パス・Issue/PR リンク・roadmap を更新し、旧→新対応を本ファイルか移行メモに記録する。**全258の一括移動はオーナー確認と優先ドメイン指定が必要**で、このコミットでは物理移動しない。

## 3. 主題束・技術タグ語彙と参考リポジトリ層の対応

nuclear の6カテゴリ（[04](04-naming-and-categories.md)）を、参考リポジトリの技術層・主題ドメインに接続する。境界をまたぐ実験は「主な問い」で1つに決める（複数フォルダへ分割しない参考原則と同じ）。

| nuclear cat | 主題 | 参考リポジトリの近い層・ドメイン/タグ | nuclear の代表範囲（slug・番号帯、正典は roadmap/各 README） |
|---|---|---|---|
| `adj` | 1D/2D/3D 閉形式・分離モード随伴、κ（fixed/adaptive/dispersion）、source/direction bias、CADIS/FW-CADIS、ゼロ分散、MG/Jacobi 数値ソルバ・支持混合 | numerical, algorithms, linear-algebra, multigrid, preconditioning, cg-pcg, wavelets, sampling/estimation/bias；参考 01-solvers, 02-sampling, 05-fluids, 06-wavelets | 001–032（CADIS/随伴/分離モード/MG/Jacobi）、033–038 の支持・Jacobi 系、164-2d-distributed / 165-2d-adaptive-kappa / 166-2d-deep-source |
| `win` | 3D/周期場の窓 RR/分割、ρ(M2) Collatz 証明・認証、FOM/var×cost/chrono 計時、親 seed/CI、源/位置/H/パラメータ制御 | sampling, estimation, bias, variance, control-variate, window/rr-split, autotuning, algorithms；参考 02-sampling-and-estimation, 03-rendering-and-denoising, 07-cross-domain | 060–076 の periodic/rr/window/cert/source 系、153–156,158,160–163,168–174、157-noncubic-periodic |
| `tail` | Hill/GPD/Vuong/bootstrap、lognormal/Weibull、尾・M2/二次モーメント・cross-term、support/ρ の尾側検証 | sampling, estimation, statistics, bias, tail-fit；参考 02-sampling-and-estimation, 07-cross-domain-and-methodology | 033–059 の support/M2/rho/cert の一部、077–099 の hill/gpd/bootstrap/vuong/lognormal、111–112 cross、121–123 lognormal、159-lognormal-h10m |
| `light` | CG 照明・solid angle・form factor・radiosity・MIS・面/並列光源・quadrature・ray/幾何 | rendering, denoising, raytracing, bvh, geometry, simd, memory-layout, gpu；参考 03-rendering-and-denoising, 04-ray-tracing-and-simd-geometry | 100–152（dev/CG 照明・放射・積分・solid angle/form factor 系） |
| `vr` | 制御変数・antithetic・層化/非一様源サンプリング・pilot/batch-means・paired/holdout・source stratification | sampling, estimation, control-variate, stratification, pilot, batch-means；参考 02/03 | 084–099 の pilot/strat/antithetic/control/batch、116 replication、123-unoccluded-control-variate（win/tail と重なる帯は主な問いで決定） |
| `ana` | 分析・効率上限/Amdahl/Roofline・索引・調査・方法論（C++/MC ターゲットなし） | methodology, reproducibility, shared-benchmark, cross-repo；参考 07-cross-domain-and-methodology, docs/methodology.md | 157-efficiency-ceiling-analysis、docs/01-survey、03-second-moment-thread、04/05 索引・規則 |

## 4. 主要 Exp153–199 の分類（最近・並行スレッド）

| Exp | ディレクトリ | cat | 主題・状態 |
|---|---|---|---|
| 153–156, 158, 160–163, 168–174 | `NNN-...`（window/barrier/source/timing/parent/seedbase） | `win` | 3D 窓 RR/分割・ρ 証明・FOM/計時・源/位置/H/窓パラメータ感度・親 seed CI・複数 base |
| 157-efficiency-ceiling-analysis | 同 | `ana` | Amdahl/償却/Roofline/効率上限の C++ ターゲットなし統合分析 |
| 157-noncubic-periodic | 同 | `win` | 非立方 24×12×12 周期場（窓/FOM 制御、gain0.957） |
| 159 | `159-lognormal-h10m` | `tail` | lognormal 尾・E[W²] 有限 H 系統バイアス H=1M→10M（Issue #2） |
| 164, 165, 166 | `164-2d-distributed-closed-form`, `165-2d-adaptive-kappa-adjoint`, `166-2d-deep-source-closed-form` | `adj` | 2D 閉形式/source+dir bias・κ・深部源。Exp166 は exp fixed κ=0.5 が IC より悪い D-ish 負結果・linear 良好・exact ゼロ分散、`e917823` で並行成果を代理検証・統合 |
| 167 | （未完成 WIP、`build/parallel-wip/167-...` に退避、master 未コミット） | `adj` | Exp166 負結果を受けた深部 adaptive κ 候補。results/README/ビルド検証なしで見切り、Issue #4 に記録 |
| 175 | `175-ana-window-efficiency-synthesis` | `ana` | C++/MC ターゲットなし ana 統合分析（Exp153–174 の chrono/窓感度/親 seed/複数 base/統合）。C 区分・新規 MC なし |
| 176 | `176-win-timing-h200k` | `win` | H=200k chrono 実測（Exp169/170 間の補間点）。gain1.332、vc 2.2e-5/1.6e-5、maxW 153.2/22.2、setup 22.5ms。H>=100k プラトーを滑らかに支持（B 制御/C 実測） |
| 177 | `177-win-sourcez3-h200k` | `win` | z-offset source control (sz=3) at H=200k。Exp176 と同一出力（z 並進不変の対称確認、A）で gain1.332/maxW153.2->22.21/非負性維持。タイミングのみ差（壁時計ノイズ）。※fb37201 はラベルのみで座標未適用、e916822 で sz=3 修正・再実行し同一統計を確認 |
| 182 | `182-win-sourcex4-h200k` | `win` | x-offset source (sx=4) H=200k。Exp160 H=10k の窓非効率負制御（gain0.940）を現行ハーネスで再計測し負方向が持続: gain0.907/regret1.102/vc2.5e-4 vs 2.8e-4/cost17.1/maxW21.0→41.7。中心/y/z の ~1.33x は x=4 周期 wrap/脱出トポロジーに一般化しない源依存境界（C・単一 seed/S=5、CI は Exp154c 待ち） |
| 183 | `183-win-sourcey4-h200k` | `win` | y-offset source (sy=4, 高吸収層 y<=4) H=200k。Exp161 H=10k の窓有効制御（gain1.332）を現行ハーネスで再計測し有効が持続: gain1.296/vc1.3e-6→1.0e-6/maxW123.9→21.77/cost26.5→30.7。Exp182 x=4（0.907 非効率）と対で窓利益の源トポロジー/吸収層依存境界（C・単一 seed/S=5、CI は Exp154c 待ち） |
| 184 | `184-win-sourcexy-ci` | `win` | x=4/y=4 源制御の親 seed CI（Exp173/174 S=1 rerun, H=200k, 5親×never/window, runMc 無改造）。y=4: gain1.319・window vc 1.029e-6(CV0.89%) vs never 1.357e-6(CV7.28%) で有効頑健、x=4: gain0.926・window 2.777e-4(CV10.84%) vs never 2.570e-4(CV5.99%) で非効率方向（seed 差は混合で鋭い有害ではない）。全20 rerun nonPos0/meanCV<0.2%（C replicate CI、形式検定/複数 base は Exp154c 待ち） |
| 185 | `185-win-sourcexy-ci2` | `win` | x/y 親 seed CI の独立第2 base（20261224）複製。y=4: gain1.303・window vc 1.020e-6(CV2.31%) vs never 1.329e-6(CV11.67%) で有効頑健を複製、x=4: gain1.049（base A 0.926 から反転）で「再現性ある利益なし〜ほぼ中立・seed 集合依存」と洗練。全 rerun nonPos0/meanCV<0.22%（C replicate CI、形式検定 Exp154c 待ち） |
| 186 | `186-win-certscan-status` | `win` | Exp155b 監査 step(a) の診断 status 実装（制御フロー非変更）。CertScan に status（accepted/rejected_rho_ge/undecided_or_cap/no_positivity/pending）+rho 記録を追加、accept で accepted、reject は break せず記録のみ、事後分類。activation fail-closed 不変。Exp176 H=200k で警告なし・exit0・出力 Exp176 と完全一致の no-op 検証。reject/undecided 発火は aScale/2D/1D ハーネス（step b, 187+）待ち |
| 187 | `187-win-ascale-probe` | `win` | Exp155b step(b) 入口の吸収スケール観察プローブ（`Model.aScale` 乗数・観察専用、certScan 無変更）。強吸収側 {1.30,1.15,1.00} で rho 単調減少を実測: 1.30 [0.888,0.897]/1.15 [0.912,0.921]/1.00 [0.942,0.950] 全 accepted、Exp186 status フィールドを動作確認。弱吸収/ρ≥1 発火は bounded 専用ハーネス（188+）へ延期 |
| 188 | `188-win-ascale-weak` | `win` | Exp155b step(b) 弱吸収側 near-threshold プローブ（aScale {0.95,0.90}、観察専用）。非単調の負の発見: rho は aScale=1.0 で山 [0.942,0.950]、強吸収（1.15/1.30→0.92/0.89）でも弱吸収（0.95/0.90→0.91/0.92）でも低下し全 accepted（mCert30, nonPos0）。一様 a() スケールでは ρ≥1/reject/非認証に到達せず、発火には barrier/ジオメトリ/脱出トポロジー構造変更＋bounded ハーネス（189+）が必要 |
| 189 | `189-lognormal-tail-hybrid` | `tail` | Issue #2 lognormal 尾モデル補正のハイブリッド推定（Exp159 過小への対処）。観測超過和 [u,Wmax]＋未観測遠方尾のみモデル外挿、fudge 係数なし。厳密 E/T²=1.8311 検証: analog ratio 0.893→**0.983** と補正成功、window 0.829→0.821 は不変（窓 RR/split で尾圧縮・survL 不整合の別構造、窓専用処理は別課題）。C モデル補助・単一場 H=10M、窓 E[W²] は RR/split で意図的に下がり analog 厳密と同種 bias ではない可能性に注意 |
| 190 | `190-win-rr-tail-ref` | `win` | Exp189 窓負結果の原因切分（RR/零質量 vs 参照ミスマッチ）。runHistory RR/split 精読＋f_pos/M2 診断 H=10M: 零質量 bug は否定（f_pos=1.0000、sc=0 源履歴なし、hurdle 補正は恒等1）。窓 tail は窓自身の経験 M2 に正確（eHybrid 1.503/eImplied 1.517 vs M2_cond 1.502）で、analog dense 1.8311 との 0.82 差は RR/split が二次モーメントを下げる分散低減＝推定対象差（tail 過小 bias ではない）。Exp189 analog 改善は実測上位 k 保持によるもので beyond-max 外挿は ~0 と精緻化。B 実測＋A dense、単一場/seed、窓用 dense M2 参照は open |
| 191 | `191-tail-seedci` | `tail` | Exp189/190 尾/M2 推定の seed 間 replicate CI・不偏性 z（AGENTS.md `|z|≤3`、Exp154c 複数 base CI）。RNG/推定器不変の加算診断 H=10M: analog M2/T² mean1.8007 sd0.0888 CV4.93% z=-0.77 で dense1.8311 と統計的に一致（残1.7%は S=5 seed ノイズ、高精度証明ではなく未観測尾外挿は open）。window M2 は高精度 CV0.26% だが RR/split 推定対象 1.50 に中心、dense 比 z=-189 は Exp190 cross-estimand 差を高確度系統差として確認（bias/ノイズではない）。f_pos=1/zeros=0 を全 seed 確認、Exp189/190 数値は完全再現（回帰なし） |
| 192 | `192-tail-seedci2` | `tail` | Exp191 tail seedCI の独立第2 base（20261224）複製（Exp185 二-base 前例）。seed 変更は実測数値差と seed 行で機械確認（Exp177 教訓）。analog: z=-0.072（A -0.767）で `|z|≤3` 不偏を再確認、ratio 0.998（A0.983）、Wmax0.76/0.47・CV7.0/4.9% と重尾 seed 変動。旧 eImplied は両 base ~0.893 安定低バイアス（MLE 平均が稀重み平滑化＝低分散・系統的低め）、hybrid/実測 top-k はバイアス除去するが seed 分散大（bias-variance）。window 推定対象差 ~0.82 が base 安定複製（M2 1.5026/1.5019、CV0.13/0.26%、f_pos1、z=-380/-189 は cross-estimand、tail は自 M2 に一致）。tailBeyondMax~0 両 base、未観測尾外挿は open |
| 193 | `193-win-rr-activity` | `win` | RR/split 粒子活動 census（Exp190 f_pos/zeros は源履歴級で粒子 RR kill/boost を見えない）。runHistory に RNG 非消費・制御非変更の観察専用カウンタ、H=10M・analog 陰性対照＋Exp192 完全回帰。window: rrEntry=rrKill=rrSurvive=0（RR 分岐 pred<0.1 が粒子レベルで完全休眠）、split 3.08M 回（nsplit=2）。Exp172「RR 不活性・split 主役」を直接 census 確認、f_pos=1 は RR 非発火によると判明。零質量/hurdle・boost 補正は不発のまま防御的、発火検証は軽い場/split 弱化/専用 2D/1D bounded ハーネス（Exp155b/172 未来）。RR 休眠はこの regime 限定で「RR 不要」一般化ではない |
| 194 | `194-win-structural-fire` | `win` | Exp155b step(b) 初の reject 実測発火（cert-only 構造 sweep、runMc 非実行・制御/閾値不変）。H=200k baseline Exp188/176 再現 gain1.332。**aScale=0/0.1 で rejected_rho_ge・mCert=-1・rhoLow0.951/0.951≥0.95・rhoHigh1.000/0.988**、弱吸収 0.90-1.30・barrier b0.30/0.70・bx・2D/quasi2D は全 accepted（二体制・非単調、極端吸収除去で漏洩臨界）。fail-closed 第2句 mCert で activation=false を到達可能状態で確認。1D dirs=2 のみ long fallback 40044/4000 cap の遅い収束端 accepted。reject variant の窓 MC/出口 topology/rho>1/deadline は Exp195+ 専用 bounded harness と正直 scoping |
| 195 | `195-reject-failclosed-mc` | `win` | Exp155b fail-closed end-to-end MC 仕上げ。Exp194 reject 場 aScale=0（mCert-1/rhoLow0.951/rhoHigh1.0）で activate=false を再確認し、選択される analog never(alpha0) を f=0/wRef=0 で 1M 履歴実行→mean0.1667/sd0/cost193/vc0/finite yes/NaN なし終端。wRef/pred 除算は alpha>0 のみ、F=0 は uniform/exit 安全経路。window always は NaN ガードで非実行（fail-closed never と一致）。Exp194 全出力再現。mean0.1667 は縮退 uniform-exit の liveness 産物で物理推定ではない。deadline/出口 topology/実 reject 時 F 設計は Exp196+ |
| 196 | `196-reject-analog-validf` | `win` | Exp195 F=0 縮退を埋める reject 場 valid 第1モーメント adjoint analog（aScale0.1、mPos9 陽性波 jacobi 決定論）。activate=false・窓 always は rho≥1 非認証で政策的 SKIP、analog never 1M 実行→mean0.0234/sd3.82/maxW2622/vc287 finite・NaN なし、Exp194/195 再現。安全側確認の一方、mPos 最小 adjoint は内部極小（vfSrc~0 は表示精度、strict>0）で臨界場の重要度として未収束・極端重み＝生産 reject F は収束 adjoint/last-good/物理 analog 設計（Exp154c/197+）が必要と MC 特徴化 |
| 197 | `197-reject-adjoint-converged` | `win` | Exp155b/154c 生産 reject-F 建設的検証。Exp196 mPos9 未収束 adjoint の極端重み（maxW2622/sd3.82/vc287）に対し、reject 場 aScale0.1 で第1モーメント adjoint を独立400回収束反復→vfSrc0.152/vfMin0.102、analog never 1M が mean0.1518/sd0.0001/maxW0.153/vc3.7e-7/finite と安定改善。F=0 零情報(195)・未収束(196)・収束 adjoint(197) の3者で、M2 窓 reject と独立に第1モーメント analog は有効・fail-closed で窓のみ非活性を MC 確認。400 は固定 cap で残差 tolerance/last-good は生産方針、deadline/出口 topology/rho>1 は Exp198+ |
| 198 | `198-wintref-strict` | `win` | Exp154c W=Tref 厳密 adjoint 参照を additive 窓 MC で実測（F=f 重要度固定・W=fConv 収束第1モーメント参照、accepted 活性化安全経路、runMc 無変更）。baseline 完全再現 gain1.332/vc1.635e-5/maxW22.21。W=Tref: mean/sd 不変・cost-14%・vc-2.7%・gain1.332→1.368・maxW 同程度で小改善、finite。pred 比は scale 不変で効果は adjoint 形状/収束由来。~2.7% は seed ノイズ付近で有意性弱く複数 base CI/F-W clean-up は Exp154c core、deadline/出口 topology は Exp199+ |
| 199 | `199-wintref-parentci` | `win` | Exp154c W=Tref を 5親 paired CRN 親 seed CI で厳密化（Exp198 単独 ~2.7% 弱有意性への対応）。accepted 窓安全経路・S=1 H=200k×5・baseline(F=W=f) vs W=Tref(F=f,W=fConv) 同一 seed。全親 dVc<0、vc1.635→1.592e-5、paired z≈-4.12(n=5 記述)、cost-14% 一貫、gain1.332→1.368、maxW 同程度、finite。parent mean が Exp198 pooled と一致し seed 規約検証。n5/単一 base/CRN 部分非共通で形式多 base CI・F/W clean-up は Exp200+ |

> **並行番号 176/177 衝突と main 統合（2026-12-26 記録）**: 上記 win 系 `176-win-timing-h200k` / `177-win-sourcez3-h200k`（master ライン、Issue #4 計測）とは別に、`research/exp034-support-second-moment` 並行ラインが edge 二次モーメント研究を edge Exp153/154 からリナンバした **`176-anisotropic-second-moment` / `177-optimal-edge-exponent`** と、続く **`178-edge-moment-seed-ci` / `179-heldout-edge-diagnostic` / `180-edge-moment-h-convergence` / `181-replicated-seedbase-ci`** が main 側にある（roadmap 2026-12-25 の fe85d90 統合ノート・Exp178–181 記録、各 README/results/CSV 参照）。フルディレクトリ名と CMake ターゲット名（edge は bare `exp176`/`exp177`/`exp178`…、win は `exp176-win-timing-h200k`/`exp177-win-sourcez3-h200k`）は一意で、git マージは両系統のディレクトリ・全コミットを保持。dev 並行 067–123・121・157 と同じ非破壊方針でリネーム・`git mv`・ブランチ削除は行わず、番号注記と slug で対応する。`docs/05-exp-paths.md` は main 統合後の全 240 実ディレクトリから再生成し、両 176/177 と edge 178–181 を併記。作りかけ `exp155-anisotropic-exponent-opt` は並行環境の `stash@{0}` 退避のまま未マージ（復元時は 182 以降へリナンバし src 完成・ビルド確認後に登録）。

Exp001–152 の正確な cat は、ディレクトリ名の slug（`2d-`/`3d-`/`window`/`tail`/`gpd`/`vuong`/`lognormal`/`light`/`mis`/`quadrature`/`control`/`antithetic`/`pilot`/`cert`/`rho`/`second-moment`/`jacobi`/`multigrid` 等）から概ね判定できる。完全な番号→物理パス対応は [05-exp-paths.md](05-exp-paths.md)（機械生成・全 Exp）、時系列の研究経緯・負の結果・Issue/PR 対応は [02-roadmap.md](02-roadmap.md)・各 README・Issue が正典。必要なら slug キーワードによる cat 機械推定列を別ファイルで生成し、人間/エージェントがレビューする形の全索引バックフィルを後続できる（物理ファイルは移動しない）。

## 5. 非破壊移行メモ（将来の段階的 git mv 用）

参考リポジトリ `computational-optimization-research` の移行メモ（`experiments/README.md` §移行メモ 2026-12-24、`git mv` 履歴保持・外部共通入力 poisson3d は物理パス維持し索引リンク）に倣い、nuclear で将来ドメイン束へ物理移動する場合の方針を残す:

- 現行 `experiments/NNN-slug/` の物理パスは当面**全て維持**（= 参考の poisson3d 例外を全実験に適用）。本コミットでは tag index（04/05/05-exp-paths）の追加のみで物理 `git mv` は行わない。
- 移動する場合はドメイン単位・1コミットとし、`git mv` で履歴を保持、CMake `add_subdirectory`・README/results 相対パス・Issue/PR/コメント・roadmap 参照を更新、旧→新パス対応を本ファイルか移行メモに記録する。
- 番号重複（dev 並行 067–123）・`157-` 二重・`164-167` の `2d-` 混在・非番号的 slug は、物理移動時に番号主キーと完全ディレクトリ名を保ったまま整理し、Exp103/104・Exp156/157/158・Exp160–174 で一貫してきた「履歴リネームせず完全名と索引注記で対応」原則を優先する。
- 全258ディレクトリの一括再編は巨大 diff・EOL/rename 検出・パス更新漏れ・帰属のリスクがあるため、オーナー確認と優先ドメイン（例: 最近の `win` 系 Exp153–174、または dev 並行 067–123）の指定が必要。

## 6. 出典

- 参考方式: [lagmajin/computational-optimization-research](https://github.com/lagmajin/computational-optimization-research) — `experiments/README.md`（主題フォルダ索引・タグ/層 逆引き・移行メモ、コミット `57961ce` "reorganize research into experiments/ domain folders with tag index"、セットアップ `da22f25`）、`docs/methodology.md`（note テンプレート・計測/再現/1変更/負の結果記録/再検証）。
- nuclear 側の分類語彙・新規命名規則: [04-naming-and-categories.md](04-naming-and-categories.md)。
- 機械生成パス対応: [05-exp-paths.md](05-exp-paths.md)。
- 研究時系列・Issue/PR・負の結果: [02-roadmap.md](02-roadmap.md)・[`../experiments/`](../experiments/) 各 README・[GitHub Issue #2](https://github.com/lagmajin/nuclear-transport-research/issues/2) / [#4](https://github.com/lagmajin/nuclear-transport-research/issues/4)。
