# 研究ロードマップと実験バックログ

方針: 各実験は `experiments/` 下に 1 ディレクトリで整理し、目的・仮説・数式/証明・手法の分類（厳密同値 A / 不偏 B / 近似 C）・結果・失敗・未解決・次を README に記録する。失敗や負の結果も消さずに残す。C++17 標準ライブラリのみを優先し、将来の CUDA/HLSL 移植を意識して「状態を pure に遷移する関数 + RNG + パラメータ構造体」の形を保つ。

文献の出典・URL・検索失敗ログは [references.md](./references.md)、全体サーベイは [01-survey.md](./01-survey.md)。

---

## Exp000 — 文献フォローアップ（検索障害の解消）【未着手・阻塞】

- 目的: [references.md] の要一次確認 [P1]–[P4] を埋め、特に **FW-CADIS 的大域的 VR がレンダリングで未開拓か** を TOG/EG/EGSR/STAR/arXiv の専用検索で確認する。
- やること:
  - DSA/Adams–Larsen 2002 [P1]、暗黙的捕獲/Lux–Koblinger または OpenMC/MCNP ドキュメント [P2]、DSMC/Bird 1994 [P3] の URL/DOI を一次取得。
  - ADRRS [R6]・パスガイディング [R8]・体積 MC STAR [R9]・ゼロ分散 [R10] の related work を辿り、FW-CADIS 型「前進重み付き大域的均一相対誤差 + 決定論ハイブリッド」の CG 先行研究があるか調べる [P4]。
- 阻塞理由: `web_search` 502 多発、arXiv HTML 504、ORNL 521（references.md §D）。回復次第再開。

## Exp001 — 暗黙的捕獲 / RR / 重み補正の不偏性検証【完了 2026-12-23】

- 場所: `experiments/001-implicit-capture-rr/`
- 分類: アナログ=B（不偏）、暗黙的捕獲=B（`w*=s` 補正）、IC+RR=B（平均保存ブースト）、補正なし強制生存=C（バイアス対照、期待値 `s0/(L+1)`）。
- 結果: 1D スラブ L=12, a=0.1, source=6, H=2M。参照 T=0.037866、吸収なしギャンブラー値 0.461538。不偏 3 手法は z≈-0.22 / +0.43 / -1.92 で参照解と整合。補正欠落は平均 0.461512・z≈1202 でギャンブラー値に一致し T_ref から強いバイアス。IC+RR は衝突数 42→25、FOM 改善。
- 失敗メモ: 初回 H=400k で IC+RR の z=-2.71、95% CI が参照解をわずかに外れた。平均保存の証明から有限サンプル変動と判断し H=2M で緩和を確認。詳細は実験 README と `results/`。
- 新規性: なし（古典的 VR の基礎検証）。ADRRS [R6] が核→CG の橋渡し済みであることを確認済み。

## Exp002 — 不均質 1D スラブでの随伴重要度・weight window / 等重分割（CADIS/ADRRS 中核の再現と検証）【完了 2026-12-23】

- **結果（H=300k, `experiments/002-adjoint-weight-window/`）**: 全4手法が `|z|<1.6` で参照 T=9.03e-4 と一致し不偏を確認。IC は FOM 62k（analog 7.8k）、WW-exact は 308k（analog 比~40x、IC 比~5x）。粗い近似重要度 `I=i/(L+1)` の WW-approx も RR/分割の平均保存 `p*w'=w` で不偏（z=1.01）だが FOM 43k と IC 以下に悪化。**近似随伴は分岐・窓に使うだけならバイアスを導入せず効率のみ変える**（悪い近似は効率を下げる）という CADIS/ハイブリッドの原理を数値実証。狭い窓帯 [0.5K,2K] で RR/分割チャーン多発、源/方向バイアス未実装で深浸透 T~9e-4 の希少事象性は残る。2D・FW-CADIS 大域化・源/方向バイアス（指数変換）は Exp003。

- 背景・重複注意: 随伴重要度による RR/分割・窓・ゼロ分散理論は ADRRS [R6] が CG で既に公表。CADIS の源/窓一貫バイアスは核側 [R1]。新規性を主張せず、自前の厳密・数値検証ハーネスで再現し、Exp003 の大域化の土台にする。
- 仮説: 空間的に不均質な吸収/散乱と局所検出器を持つ 2D 格子で、(i) 決定論的に随伴解 T† を粗く求め、(ii) `m = w I`（I=T†）空間の窓で RR/等重分割し、(iii) 源バイアスを使う場合は尤度比重みを正しく付ければ、近似随伴によらず不偏で FOM が上がる。
- 検証: 厳密な参照（高密度決定論解または大規模アナログ MC）、CI/FOM、衝突数・分岐数・時間。近似随伴の誤差は効率のみに効き不偏性は補正で担保されることを数値で示す（§2-B）。意図的に補正を外したバイアス対照も置く。
- 成果物: `experiments/002-adjoint-weight-window/`、C++17、結果 CSV/テキスト、README に証明と失敗。

## Exp003 — 源/方向バイアス（1D 指数変換）と FW-CADIS 的前進重み付き重要度【完了 2026-12-23】

- **結果（H=200k, `experiments/003-source-bias-fw-cadis/`）**: 7手法すべて概ね `|z|<3.3` で参照 T=9.03e-4 と一致し不偏を確認（DirBias 単体のみ z=-3.27、§5）。DirBias が最高 FOM 3.42M (SE 2e-6)、DirBias+WW-CADIS 2.68M、WW-CADIS 239k。WW-FW は **D 判定**: 不偏だが runaway 分割 (daug/root 2,922, coll 4,887, us 72.95) で FOM 6,472 と analog (6,662) 以下。**raw T/Φ は深部で極大になり窓が数千の娘を生成する**。DirBias+WW-FW も 59k と改善せず。近似随伴（DirBias q=0.75 / WW-approx）は不偏を保ち効率のみ変える（悪い近似は効率低下）を確認。Exp004 候補: (A) 随伴駆動方向バイアス `q=I_{i+1}/(I_{i-1}+I_{i+1})`、(B) FW 重要度の正則化/クリップ + 多検出器均一相対誤差、(C) 2D。

- 仮説: 前進解 φ で随伴源/重要度を逆重み付け（DOAS）する FW-CADIS [R2][R3] の考え方を、画像/ボリューム全体の相対誤差均等化として実装し、局所 CADIS/ADRRS 窓と比較すると、深遮蔽・低寄与領域の相対誤差が均一化される。
- 前提: CG 側の適応サンプリング・パスガイディング・ADRRS との差別化を Exp000 [P4] で確認し、重複があれば位置付けを修正。厳密同値/不偏/近似を明確にし、FW 重み付けが目的関数（応答重み）の設定であってバイアスではないことを証明する。
- 失敗しやすい点: 前進+随伴の二重決定論コスト、窓パラメータの不安定さ、玩具モデルでは効果が出ない可能性（Exp001 でも低吸収では VR の効果が限定的だった）。負の結果も記録する。

## Exp004 — DSA/低次決定論前処理と MC/窓のハイブリッド【構想・長期】

- 仮説: 決定論的 S_N/拡散低次解による反復加速（DSA [P1]、Denovo/ORNL ハイブリッド [R5][R4]）のように、粗い低次解を MC ガイド・制御変数・前処理に使う組合せは、レンダリングの既存手法（制御変数、radiance cache、低次 GI）と形式的に接続でき、計算省略の新しい形になり得る。
- 注意: 決定論解の離散化誤差は C（近似）。MC 側の尤度比/重み補正と制御変数の平均保存で B として結合する。DSA の一次出典 [P1] と CG 側の制御変数・キャッシュ系先行研究の重複を Exp000/Exp004 前に確認。

## Exp005 — デルタ/残差比/重み付きトラッキングと随伴窓の組合せ【構想】

- 背景: 残差比トラッキング [R7]、不偏 ray-marching [R11]、spectral/decomposition [R12]、体積 MC サーベイ [R9]。不均質体積の距離サンプリングに重要度窓/RR を組み合わせ、補正条件ごとの分散と不偏性を検証する。

## Exp006 — 流体/DSMC への転用可能性の形式化【高リスク・長期・投機的】

- 障壁: 核 MC は独立・線形輸送粒子だが、DSMC/希薄気体・流体は粒子間衝突と非線形性を持ち、RR/分割/weight window の独立粒子前提が崩れる [P3]。核側の世代相関・AMS [R13] も相関制御の論点として参考になる。
- 目標: まず障壁を数学的に記述し、衝突対ごとの重み・相関を扱う枠組みの文献調査と小実験（1D 希薄気体的モデル）から。安易な同値主張はしない。

---

## Exp004 — 随伴駆動方向バイアス（adjoint-driven exponential transform）【完了 2026-12-23】

- **結果（H=200k, `experiments/004-adjoint-driven-direction-bias/`）**: 7手法すべて `|z|≤1.4` で参照 T=9.03e-4 と整合し不偏を確認。DirBias-adjoint が最高 FOM 1.97e8（SE≈2.2e-7, z=+0.68）、DirBias-const 3.47M の ~57倍。DirBias-adjoint+WW は 1.79e8 とやや低下（窓オーバーヘッド）。DirBias-adjoint-approx は不偏（z=0.83）だが FOM 102k と大幅低下。**随伴解の品質が効率を大きく左右するが、不偏性は I の選択に依存しない**。WW-CADIS は 226k で安定。WW-FW（Exp003 の D）は継続 D のまま。Exp005 候補: (A) FW 重要度の正則化/クリップ + 多検出器均一相対誤差、(B) 2D、(C) トラッキング+窓、(D) 随伴駆動 q の approx 品質改善。

## Exp005 — FW-CADIS 的「大域的均一相対誤差」の 1D 多検出器検証【完了 2026-12-23】

- **結果（H=200k, `experiments/005-fw-cadis-global-equalization/`）**: 2検出器（右透過 T=9.03e-4、左反射 R=0.3565）で WW-CADIS-right が最良の均一化（unif=1.08、FOM_R 309k）。WW-CADIS-left は右検出器を餓死（meanR≈0, z=inf）→ 単一検出器重要度の多検出器での D。WW-naive-global `(T+R)/2` は unif 34.0 と明確に悪い。WW-FW-smooth（随伴 with source 1/Φ）は不偏・well-behaved（coll 16, us 0.20, overflow 0）だが unif 2.06 / FOM_R 240k で CADIS-right に及ばず。**FW-CADIS の大域的優位性は 1D 2検出器では示されず**; raw T/Φ の D（Exp003）は平滑化で消失したが、優位性の実証には 2D 多検出器・遮蔽が必要。Exp006 候補: (A) 2D 格子, (B) source biasing + weight window, (C) トラッキング+窓, (D) 流体/DSMC。

## Exp006 — CADIS 源バイアス + 方向バイアス + weight window の組合せ（深浸透 VR）【完了 2026-12-23】

- **結果（H=200k, `experiments/006-source-bias-combination/`）**: 分布源(ノード1-5)で Analog/IC/SourceBias-exact/SourceBias+DirBias/SourceBias+DirBias+WW/SourceBias-approx を比較。全手法が `|z|<1.3` で参照 T_src=0.001000 と整合し不偏を確認。**SourceBias+DirBias が最高 FOM 2.41e8 (SE~2.4e-7)**、SourceBias+DirBias+WW は 2.28e8 とやや低下。SourceBias-exact 単独は FOM 44.6k と IC (50.4k) よりやや悪い → 源バイアス単独はこのモデルで弱い。SourceBias-approx は不偏 (z=1.06) だが FOM 48.6k。**方向バイアスが主役、源バイアスは組合せで相乗効果**。Exp007 候補: (A) 2D 格子, (B) source biasing の効果が大きい条件（不均質・深部分布源）での検証, (C) トラッキング+窓, (D) 流体/DSMC。

## Exp007 — 2D 格子での随伴駆動方向バイアスとゼロ分散性【完了 2026-12-23】

- **結果（H=100k, `experiments/007-2d-grid-adjoint-bias/`）**: DirBias-adjoint-2D と DirBias-adjoint+WW-2D が **SE=0 でゼロ分散**を達成。全 100,000 根が `w=T_ref=0.024451` を返した（分散厳密に 0）。窓は不活性（RR/分割カウント 0、`m=wI=K` が常に帯内）。Analog (z=0.89, FOM 152k)、IC (z=0.17, 276k)、WW-2D (z=0.44, 555k) は通常の確率的挙動。**ゼロ分散は厳密随伴 + クリップなし（q=0 で零重要度方向を決して選ばない）の条件で成立**。Exp004 1D で SE~2e-7 だったのはクリップ `[0.05,0.95]` のため。近似随伴ではゼロ分散は成立しない（Exp004-approx FOM 102k）。Exp008 候補: (A) クリップなし 1D 確認、(B) 近似随伴 + クリップの組合せでゼロ分散からの乖離を定量化、(C) 2D source biasing、(D) 流体/DSMC。

## Exp008 — クリップなし随伴駆動方向バイアスのゼロ分散確認と近似随伴の影響【完了 2026-12-23】

- **結果（H=200k, `experiments/008-unclipped-zero-variance/`）**: DirBias-exact-unclipped が SE~5e-12 で**実質ゼロ分散**を達成 (z≈-0.0004, FOM~4.38e17)。DirBias-exact-clipped は SE~2.2e-7 (FOM 2.02e8) でクリップが分散を reintroduce。DirBias-approx-clipped/unclipped は SE~6e-6 (FOM ~1.08e5) で不偏。**クリップなし厳密随伴 → ゼロ分散; クリップは ~2e-7 の分散を追加; 近似随伴は ~6e-6 で 27 倍悪い**。ゼロ分散の条件（厳密随伴 + クリップなし）とトレードオフを 1D で定量化。Exp009 候補: (A) 近似随伴 + クリップの組合せでゼロ分散からの乖離を定量化, (B) 2D source biasing, (C) 流体/DSMC。

## Exp009 — 2D 分布源での源バイアス + 随伴駆動方向バイアスとゼロ分散性【完了 2026-12-23】

- **結果（H=50k, `experiments/009-2d-source-bias-direction-bias/`）**: SourceBias+DirBias が **ゼロ分散**を達成 (SE≈0, 全サンプル=T_src=0.001674, z≈-0.0001, FOM~2.79e18)。SourceBias+DirBias+WW もゼロ分散 (窓不活性)。DirBias 単独は SE~1e-6 (FOM 2.19e8) で非ゼロ。Analog (z=-1.38)、IC (z=-0.41)、SourceBias (z=-0.88) は通常の確率的挙動。**源バイアス (w0=T_src/T_i) + 方向バイアス (スコア T_i) の組合せが T_src にテレスコープし、完全なゼロ分散ランダムウォーク（源+遷移）を実現**。窓は不活性。Exp010 候補: (A) 近似随伴 + クリップの組合せでゼロ分散からの乖離を定量化, (B) 2D source biasing の効果が大きい条件での検証, (C) 流体/DSMC。

## Exp010 — 2D 近似随伴 + クリップのトレードオフ（ゼロ分散ギャップの定量化）【完了 2026-12-23】

- **結果（H=50k, `experiments/010-2d-approx-adjoint-clip/`）**: exact adjoint（クリップ有無）は SE≈0 でゼロ分散。approx adjoint（クリップ有無）は SE~2.15e-4 で不偏だが非ゼロ。**2D ではクリップが発動しない**（exact-clipped = exact-unclipped が同一結果）— 1D ではクリップがゼロ分散を壊した（Exp008）のと対照的。approx adjoint は WW-2D (FOM 555k) より悪い (FOM 310k)。**悪い随伴は単純な窓より効率が悪い場合がある**（Exp004/008 と同じ教訓）。Exp011 候補: (A) 近似随伴 + クリップの組合せでゼロ分散からの乖離を定量化, (B) 2D source biasing の効果が大きい条件での検証, (C) 流体/DSMC。

## Exp011 — 2D 深部分布源での源バイアス + 随伴駆動方向バイアスとゼロ分散性【完了 2026-12-23】

- **結果（H=50k, `experiments/011-2d-deep-source-bias/`）**: SourceBias+DirBias が **ゼロ分散**を達成 (SE≈0, 全サンプル=T_src=0.000655, z≈-0.00005, FOM~2.14e18)。高吸収源領域 (a=0.30) でも完全ゼロ分散が頑健。SourceBias+DirBias+WW もゼロ分散 (窓不活性)。DirBias 単独は SE~0 (非ゼロ、z=-0.60) で source node 変動が残る。Analog (z=0.04)、IC (z=-0.88)、SourceBias (z=-0.65) は通常の確率的挙動。**完全なゼロ分散ランダムウォーク（源+遷移）には源バイアスと遷移バイアスの両方が必要**。SourceBias 単独は IC よりやや悪い (FOM 26.5k vs 30.7k)。Exp012 候補: (A) 近似随伴 + クリップの組合せでゼロ分散からの乖離を定量化, (B) 流体/DSMC。

## Exp012 — 閉形式近似随伴による方向バイアスの計算省略とトレードオフ【完了 2026-12-23】

- **結果（H=200k, `experiments/012-closed-form-adjoint/`）**: 全6手法が `|z|≤1.37` で参照 T=0.000903 と整合し不偏を確認。DirBias-exact がゼロ分散 (SE~0, FOM~4.34e17, setup 0.8us)。DirBias-exp-decay は SE 2e-6, FOM 4.31M（DirBias-const 2.46M の 1.75 倍、DirBias-linear 102k の 42 倍）。DirBias-linear は定数 q より悪い (FOM 102k < 2.46M)。**悪い随伴は単純なヒューリスティックより効率が悪い場合がある**（Exp004/008/010 と同じ教訓）。setup コストは 1D では negligible (0.8us)。2D/3D では exact solve が高コストで cheap approximations が total cost で勝つ可能性。Exp013 候補: (A) 近似随伴 + クリップの組合せでゼロ分散からの乖離を定量化, (B) 2D source biasing の効果が大きい条件での検証, (C) 流体/DSMC。

## Exp013 — DSMC/流体への VR 転用の障壁: naive 重み付き粒子殺傷の数値実証（簡易モデル）【D 判定 2026-12-23】

- **結果（`experiments/013-dsmc-vr-obstruction/`）**: 1D 箱 (L=20, N=200) の玩具 DSMC で no-VR (flux 5.0) vs naive-kill (N=160, flux 4.0) vs compensated (N=160, pColl scaled, flux 4.0) を比較。naive な粒子殺傷は質量保存を破りフラックスを比例的に変える。ただし本玩具モデルではフラックスが `N/(2L)` で決定論的であり、衝突がフラックスに影響しない自明な系。**D 判定: この玩具モデルは VR 障壁の本質を捉えられていない**。保存則を維持する重み付き DSMC（衝突確率の重みスケーリング、運動量/エネルギーの再配分）は未実装。流体/DSMC への VR 転用は長期・高リスク課題として記録し、当面は CG/レンダリング側に研究を集中する。Exp014 候補: (A) 保存則を維持する重み付き DSMC の実装, (B) 2D source biasing の効果が大きい条件での検証, (C) 新規計算省略手法の考案（閉形式随伴の 2D 拡張等）。

## Exp014 — 2D での閉形式近似随伴と setup コストのトレードオフ【完了 2026-12-23】

- **結果（H=50k, `experiments/014-2d-closed-form-adjoint/`）**: Exp010 と同一の 8×8 2D 格子で Analog/IC/DirBias-exact/DirBias-exp-decay/DirBias-linear/DirBias-const-3to1 を比較。全6手法が `|z|≤1.38` で T_ref=0.024451 と整合し不偏 (B)。DirBias-exact はゼロ分散 (SE≈0, FOM 1.41e18, setup 41.2us)。cheap では DirBias-exp-decay が最高 FOM 3.80M、DirBias-const-3to1 が 3.14M で肉薄 (1D の exp/const 1.75 倍→2D 1.21 倍; exp の内部 q がほぼ位置不変 + 既知境界ゼロ化のため)。DirBias-linear は FOM 0.341M で const より 9.2 倍悪い。**setup は H=50k で 0.000824 us/root に償却され FOM(incl setup) は -0.34% のみ → setup-cost-matters 仮説は 8×8 では棄却（負の結果）**。共有4手法の mean/SE/z/coll は Exp010 の生データと6桁一致（再現性確認）。あわせて Exp013 の CMakeLists のターゲット名コピペミス (exp012→exp013) を修正。Exp015 候補: (A) setup scaling 実測 (n=8..32 で O(n^6) と crossover)、(B) 領域別 κ / 適応閉形式 / 拡散近似、(C) 2D 分布源 + closed-form。

## Exp015 — 2D 層状媒質での局所分散関係による閉形式随伴（κ 選択）【完了 2026-12-23】

- **結果（H=50k, `experiments/015-2d-dispersion-kappa/`）**: Exp014 と同一の 8×8 2D 格子で、局所分散関係 `cosh κ = 2/s - 1` から κ を選ぶ閉形式 exp 随伴を検証。全8手法が `|z|≤1.38` で T_ref=0.024451 と整合し不偏 (B)、exact はゼロ分散。**DirBias-exp-kMid (κ=0.6549) が FOM 14.17M で最高**、ad-hoc κ=0.5 (4.89M) の **2.90 倍**、const-3to1 (3.88M) の **3.65 倍** (Exp014 の 1.21 倍から回復)、linear 434k の 32.6 倍。**層別適応 κ(y) は FOM 12.80M で exp-kMid より 9.7% 悪く負の結果**（層界面比の予測 0.215 vs 真値 T(4,2)/T(4,3)=0.564 の過大評価; 薄層で横混合が平滑化）。T 診断から真の実効 κ (x=4..7, y=4) ~0.73–0.77 は分散 κ 0.655 より急（上下吸収による横漏れ）で、横モード分離による閉形式補正が次の課題。共有6手法の mean/SE/z/coll は Exp014 と6桁一致。Exp016 候補: (A) 横モード分離で実効 κ_eff を閉形式予測し FOM 改善を検証、(B) setup scaling 実測 (n=8..32 の O(n^6) と crossover)、(C) 2D 分布源 + closed-form。

## Exp016 — 分離スペクトル解法と主モード閉形式随伴（層状 2D）【完了 2026-12-23】

- **結果（H=50k, `experiments/016-separable-mode-adjoint/`）**: 8×8 層状 2D で輸送式を 4/s(y) 倍し 8×8 横固有問題 `M_y φ=λφ` に分離。**分離スペクトル解 T_sep は密 64×64 解と `max|diff|=2.609e-15` で一致 (A 厳密同値)**。λ_0=2.655515→κ_eff=0.789013、φ_0 は中層ピーク、b_0=2.488795。主モード場 Imode(source)=0.025179 (T_ref 比 +2.98%)、右境界 Imode(8,4)=0.592 vs T(8,4)=0.497 (+19% 打ち切り)。全9手法 `|z|≤2.04` 不偏 (B)、exact ゼロ分散。**exp-mode (K=1 主モード) が FOM 24.37M で最高** — exp-kEff (21.24M) の 1.15 倍、exp-kMid (13.89M) の 1.75 倍、const (3.97M) の 6.14 倍、linear (0.426M) の 57.2 倍、Analog の 131.1 倍。setup 実測は密 11.788us vs 分離 11.743us (100回平均) で同等（フロップは O(GY^3+GX GY^2) vs O((GX GY)^3) で少ないが 8×8 ではオーバーヘッド支配、負の結果）。共有7手法は Exp015 と6桁一致。Exp017 候補: (A) K モード打ち切り (K=1,2,3,4,8) で FOM vs K、(B) 大格子/最適化実装での分離解法 setup scaling、(C) 2D 分布源 + モード場。

## Exp017 — K モード打ち切りスペクトル随伴（層状 2D）: 精度と FOM の収束【完了 2026-12-23】

- **結果（H=50k, `experiments/017-k-mode-truncation/`）**: 分離スペクトル基底の K モード部分和を重要性場に使用。固有値昇順モードの λ/κ/b を出力、反対称モード (m=2,4,6,8) は b=<φ,1>=0。打ち切り精度 `max|T_K-T_dense|` は K=1:0.192 → K=3:0.0601 → K=5:0.0121 → **K=7:2.609e-15 (厳密、4 対称モードで一致)**。全11手法 `|z|≤2.04` 不偏 (B)、K7/K8/exact はゼロ分散。**FOM: K=1 14.52M → K=3 230.7M (15.9倍) → K=5 6.26B (K3 の27.2倍, exp-kMid の577倍, const の1961倍) → K=7/K=8 ゼロ分散 (SE 0, FOM~1.5-1.7e18)**。SE は 5.2e-5→1.3e-5→3e-6→0 と急速収束（field error とほぼ同オーダー）。共有7手法は Exp016 と6桁一致。Exp018 候補: (A) 近似/摂動固有問題での低モード打ち切りのロバスト性、(B) 2D 分布源 + K モード場と closed-form 源バイアス、(C) 3D 層状/非分離媒質への拡張。

## Exp018 — 分離スペクトル解法の setup scaling（密 O((GX·GY)^3) vs 分離 O(GY^3 + GX·GY^2)）【完了 2026-12-23】

- **結果（`experiments/018-separable-solver-scaling/`）**: パラメータ化層状 2D で 7 サイズ (N=64..1024) の setup 時間を測定。**全サイズで `max|T_sep-T_dense| ≤ 8.88e-15` (A 厳密同値)**。dense は漸近 ~N^3 (N=512→1024 で 7.07×)。分離は GX=8 固定・GY 増で GY^3 固有分解の実装定数が重く (8,64) で speedup 0.45×（小 GX/大 GY は負の領域）。(16,32) 3.90×、GX 倍増ごとに ~5.5× (≈GX^2) で増加し **長細チャネル (64,8) で 54.53×**。固有問題は GX 非依存で複数 x 長/源に再利用可能。最適化実装 (三対角 QL/sinh 漸化式) での crossover 移動は未検証。Exp019 候補: (A) 最適化分離解法で crossover 再測定、(B) 近似/摂動固有問題・非分離媒質での低モード場のロバスト性、(C) 2D 分布源 + K モード場と closed-form 源バイアス。

## Exp019 — 近似／摂動した横固有問題での K モード随伴のロバスト性【完了 2026-12-23】

- **結果（H=50k, `experiments/019-perturbed-eigenbasis/`）**: MC は真モデル上で、重要度場の基底のみ近似 s~(y) (homog s=0.9, a±0.05) から構成。κ_eff は真 0.789 に対し homog 0.735 / a+0.05 0.928 / a−0.05 0.633。**場の誤差は K=7 でもモデル誤差の床 (homog 0.0835, a+0.05 0.0681, a−0.05 0.0922) に飽和**。全12手法 `|z|≤1.57` 不偏 (B)、exact ゼロ分散。**FOM: true-K5 8.84B (SE 3e-6) に対し homog-K1 76.1M / homog-K5 53.3M / homog-K7 55.2M / a+0.05-K5 40.9M / a−0.05-K5 28.4M — 真基底の 1/166〜1/311 に劣化するが exp-kMid (11.64M) の 2.4–6.5 倍、const (3.33M) の 8.5–22.9 倍**。誤基底では K 増で改善せず（モデル誤差支配）、homog-K1 は真-K1 より低分散 (SE 2.7e-5 vs 5.2e-5) で低モード分散は非単調。共有7手法は Exp017 と6桁一致。Exp020 候補: (A) 非分離媒質 (s が x にも依存) で y 平均基底の低モード場のロバスト性、(B) 場のスケール正規化、(C) 2D 分布源 + K モード場。

## Exp020 — 非分離媒質での分離近似 K モード随伴（モデル誤差の床）【完了 2026-12-23】

- **結果（H=50k, `experiments/020-nonseparable-medium/`）**: 真モデルは層状 a(y) + x=5 列バリア +0.15 の非分離媒質 (T_ref=0.016034)。分離サロゲート (yavg=x 平均, layer=バリア無視) の K モード場を検証。フィールド誤差は K=7 でもモデル誤差の床 (yavg 0.0261, layer-K5 0.0183, exp-kMid 0.2237) に飽和。全11手法 `|z|≤1.49` 不偏 (B)、exact は SE=0 完全ゼロ分散 (FOM=inf)。**yavg-K5 FOM 73.0M が最高 — exp-kMid (7.27M) の 10.0 倍、const (3.07M) の 23.8 倍、linear の 326 倍、IC の 365 倍、Analog の 700 倍**。yavg-K7 71.5M (飽和)、yavg-K3 52.7M、yavg-K1 12.7M。**yavg-K5 は layer-K5 (48.8M) の 1.50 倍**（x 平均がバリア減衰を部分的に取り込む; max 場誤差は layer の方が小さいが FOM は非単調）。SE=0 で FOM=0 と表示するバグを修正 (FOM=inf)。Exp021 候補: (A) 場のスケール正規化、(B) 2D 分布源 + K モード場 + closed-form 源バイアス、(C) 強い/複数の非分離バリア・3D 層状。

## Exp021 — 2D 分布源 + 分離 K モード随伴 + closed-form 源バイアス【完了 2026-12-23】

- **結果（H=50k, `experiments/021-2d-distributed-source-mode/`）**: 層状 8×8 + 分布源 (x=1,y=3..6 一様, T_src=0.001674)。源バイアス q_i∝I(src_i), w0=P_i/q_i と方向バイアス 0.25/q の組合せ。源領域平均 avg_src(I_K)/T_src は K1 1.003 / K3 1.0001 / K5 0.999996 / K7 1.0、exp-kMid 3.17。全9手法 `|z|≤1.97` 不偏 (B)。SourceBias-K7 単独 75k ≈ IC 81k (弱い)、DirBias-K5 単独 210.7M。**SB+DB は K1 7.13M → K3 176.8M → K5 4.877B (SE<5e-7, DirBias-K5 の 23.1倍, expMid の1907倍, IC の~60,000倍) → K7 ゼロ分散 (SE~0, z=-0.000115, FOM 3.03e18)**。w0×T_i=T_src のテレスコープを 2D 分布源で数値確認。Exp022 候補: (A) 分布源 + 非分離媒質 (Exp020 バリアモデル)、(B) 場のスケール正規化、(C) 3D 層状 / 複数検出器。

## Exp022 — 分布源 + 非分離媒質でのサロゲート源/方向バイアス【完了 2026-12-23】

- **結果（H=50k, `experiments/022-distributed-source-nonseparable/`）**: 分布源 (x=1,y=3..6) + 非分離媒質 (層状 a(y)+x=5 バリア, T_src=0.001096)。場の誤差はモデル誤差の床 (yavg-K7 0.0261, layer-K5 0.0183, exp-kMid 0.2237) に飽和。全11手法 `|z|≤1.92` 不偏 (B)、SB+DB-exact は SE~0 (z=-0.000174, FOM 1.735e18) でゼロ分散確認。**SB+DB-yavg-K5 40.9M / K7 41.9M が最高 — expMid (1.91M) の 21.4–21.9 倍、IC の 646 倍、Analog の 4,280 倍**。yavg-K5 は layer-K5 (30.6M) の 1.34 倍。非分離・モデル誤差支配では源バイアスの追加寄与は 1.21 倍に留まる (Exp021 の分離厳密では 23 倍)。SourceBias 単独 64.9k ≈ IC 63.4k。Exp023 候補: (A) 3D 層状媒質への二重モード拡張、(B) 場のスケール/平均整合の閉形式、(C) 強い/複数の非分離バリア・連続媒質。

## Exp023 — 3D 層状媒質の分離スペクトル随伴（y-eigen × z-sine 二重モード）【完了 2026-12-23】

- **結果（H=50k, `experiments/023-3d-separable-mode-adjoint/`）**: 8×8×8 層状 3D、6/s(y) 倍で M_y T = T(x±1)+T(z±1)、y-eigen(8) × z-sine(8) の二重モード。**T_sep は密 512 解と max|diff|=1.221e-15 (A 厳密同値)**、T_ref=0.011411、min σ=3.024>2 で全双曲、活性モード 16。非負性 min(I_K)=2.7e-5..3.1e-5>0 (K=1..16)、支持条件成立（敗北 q=0、右 exit=1、1/6 補正）。全8手法 `|z|≤1.82` 不偏 (B)。打ち切り誤差 K1 0.190 / K2 0.187 / K4 0.0822 / K8 0.0329 / K16 1.22e-15。**FOM: K1 5.04M → K2 4.83M → K4 64.4M → K8 1.53B → K16 ゼロ分散 (FOM=inf)**。K8 は IC の 13,632 倍、Analog の 23,625 倍。K=1→2 は寄与小、K=4 で (my3,l1) を加えて大幅改善（σ 昇順単純打ち切りの限界）。Exp024 候補: (A) 3D 大規模化・必要モード数 K のスケーリング・setup scaling、(B) 非分離媒質でのモデル誤差の床、(C) 前フレーム基底再利用・ウェーブレット残差補正・同一精度総実行時間比較。

## Exp024 — 3D 分離スペクトル解法の大規模化・必要モード数スケーリング・setup scaling【完了 2026-12-23】

- **結果（`experiments/024-3d-scaling/`）**: パラメータ化 3D 層状。Part A: 密 3D は N=512 で 2.78ms、N=4096 で 1.90s、分離は全サイズ 15–113us → **speedup 175×〜54,210×**、max|diff|≤3.392e-14 (A)。Part B: K(err<1e-2)/active≈0.64–0.69、K(err<1e-3)/active≈0.89–0.94 → **必要 K は活性モード数 (∝GY·GZ) にほぼ比例**（σ昇順単純打ち切りの限界）、min(I)>0。Part C (16×8×8): min=1.115e-8>0, nonpos=0, support OK、MC H=20k 全 |z|≤1.34、exact/Kall ゼロ分散、Kmc (K=8) FOM 1.086e9 (IC の ~132,600 倍, Analog の ~390,400 倍)。Exp025 候補: (A) 非分離媒質でのモデル誤差の床（バリア強度/本数の掃引）、(B) 前フレーム基底再利用、(C) ウェーブレット残差補正・同一精度総実行時間比較。

## Exp025 — 非分離媒質での分離近似随伴：モデル誤差の床の定量化（バリア掃引）【完了 2026-12-23】

- **結果（7 ケース × 9 手法, H=50k, `experiments/025-nonseparable-floor-sweep/`）**: 層状 a(y)+直列バリア (x=5 単独 b=0.05..0.20, x=5,7 二重 b=0.10/0.15)。**floor=max|yavgK7−T| は single で 8.92e-3→1.76e-2→2.61e-2→3.44e-2 (b にほぼ線形, 傾き~0.17)、double 0.10/0.15 で 2.75e-2/3.67e-2**。**FOM(yavgK7) は floor の2乗に逆比例** (4.44e8→4.07e7)。yavgK7 は expMid の 8.1–59.6 倍、const の 13–143 倍、yavgK5 は layerK5 の 1.36–2.21 倍。非分離では K5≈K7 (モデル誤差支配)。全63テスト |z|≤2.94 不偏 (B)、exact ゼロ分散。yavgK7(src) は T_ref を +5.4%〜+35% 過大評価。Exp026 候補: (A) 前フレーム基底再利用（動的媒質）、(B) ウェーブレット残差補正、(C) 前処理込み同一精度総実行時間比較。

## Exp026 — 前フレーム基底再利用（動的媒質での基底寿命と時間短縮）【完了 2026-12-23】

- **結果（2 ドリフト率×9 フレーム×9 手法, H=50k, `experiments/026-previous-frame-basis-reuse/`）**: 層状 a(y) がフレームごとに a_t=aLayer+d·t でドリフト (d=0.010/0.025)。setup: 再計算 9.582us vs 再利用 2.648us (**3.62×**, 6.93us/frame 節約)。floor(reuseK7) は線形増加 (d=0.010: 1.5e-2@t1→0.102@t8; d=0.025: 3.6e-2→0.208)。FOM(reuseK5) は再計算比 t=1 で ~1/10〜1/52、t=8 で 2.2e-3〜3.5e-4。基底寿命: reuseK5>expMid/const は全9フレームだが floor<0.05 は 4/2 フレーム。全162テスト |z|≤3 (ALL OK)。2D 8×8 では再計算 9.6us が微小なので毎フレーム再計算が優位、再利用は 3D/大規模・低レイテンシの場合に価値。Exp027 候補: (A) ウェーブレット残差補正、(B) 前処理込み同一精度総実行時間比較、(C) 3D 動的媒質の基底再利用。

## Exp027 — ウェーブレット（Haar）残差補正による分離近似随伴のモデル誤差低減【完了 2026-12-23】

- **結果（2 ケース × 13 手法, H=50k; floor/naive は H=500k, `experiments/027-wavelet-residual-correction/`）**: 非分離バリア媒質で I0=yavg-K5 の残差 R0=(I−K)I0−b を Haar 圧縮 + Jacobi 残差補正。残差は圧縮可能 (CaseA k90=16/k99=33 of 64; CaseB k90=8/k99=28)。full-16 で場誤差 3.1e-2→2.2e-4、FOM は yavgK5 の 524 倍/208 倍、expMid の 6239/2018 倍。wave4-k99 は full-4 に匹敵。**支持条件の実証: CaseB wave1-k90 は 8 ノード負 → 0 クランプ (naive) で正ペイオフ方向 q=0 → 支持条件違反 → z=-8.48 (H=500k) のバイアス (C)**。正の floor (0.1% max) で z=-0.372 と不偏回復（ただし分散増、FOM 6.2e6）。k99 は負値なし FOM 6.8e7。floor 以外 |z|≤2.42、意図した naive のみ FAILED（負の結果）。Exp028 候補: (A) 前処理込み同一精度総実行時間比較、(B) マルチグリッド/ウェーブレット粗空間補正での加速、(C) 3D 非分離/動的媒質。

## Exp028 — 前処理込み同一精度総実行時間の比較（既存手法 vs 分離モード・残差補正）【完了 2026-12-23】

- **結果（3 ケース, H=50k, `experiments/028-total-time-same-accuracy/`）**: setup+MC の同一相対精度 (rel=1e-2/1e-3/1e-4) 総実行時間を比較。floor を非正値場のみに修正し exact/separable-exact は真のゼロ分散 (Hn=1)。2D 8×8 では exact/separable-exact が setup ~14–21us + 1 サンプル ≈ 1.4–2.2e-5s で全目標を支配（Case1 rel1e-4: sep-K7 ~1.4e-5s vs expMid 10.6s, Analog 631s。Case2: dense-exact ~2.2e-5s, residual-full16 3.9e-4s, wave4k99 0.245s, yavgK5 1.82s, expMid 18.1s）。**3D 8×8×8 では分離 exact K16 が setup 15.4us + Hn=1 で全精度目標 1.6e-5s、dense-exact (setup 5.4ms) の ~340 倍速**。K8 0.001s@1e-3、K4 0.013s、IC 8.3s、Analog 18.9s。近似が total time で勝つのは大規模・非分離で dense 非現実的または低レイテンシ領域に限られる。全手法 |z|≤3 (ALL OK)。Exp029 候補: (A) 大規模 3D 非現実的 dense 領域での total time と crossover 実測、(B) マルチグリッド/ウェーブレット粗空間補正での残差補正加速、(C) 非負性を保証する残差補正設計。

## Exp029 — マルチグリッド（Haar スケーリング Galerkin）残差補正 vs Jacobi【完了 2026-12-23】

- **結果（2 ケース × 9 手法, H=50k, `experiments/029-multigrid-residual-correction/`）**: 非分離バリア媒質で Haar スケーリング粗空間の Galerkin MG V サイクル (8→4→2→1, 減衰 Jacobi ω=0.7 ν=2) を実装し Jacobi 残差補正と比較。**反復数では MG が 5–6 倍少ない** (err<1e-6: Jacobi m=39/40 vs MG c=6; c=8 で err 8.9e-9)。**しかし V サイクルは 11.6–13.0 Jacobi-step 相当（密 16×16 粗演算・確保・4 スムージング）で、実時間では Jacobi が 1.5–2.4 倍速い（1e-3..1e-6 全閾値で負の結果）**。全補正場 nonpos=0 (floor 不要)、|z|≤2.86 (ALL OK)、exact FOM=inf。FOM mg4 1.18e13/1.47e13、full32 4.65e13/9.05e12。実装最適化・大規模格子で逆転の余地。Exp030 候補: (A) 最適化 MG (事前確保・疎粗演算・双一次 prolongation・大格子) 、(B) 非負性を保証する残差補正設計、(C) 大規模 3D 非分離 total-time crossover。

## Exp030 — 非負性・支持条件を保証する残差補正の設計【完了 2026-12-23】

- **結果（2 ケース × 12 手法, H=50k; naive/floor0.1% は H=500k, `experiments/030-positivity-preserving-residual/`）**: **naive 0 クランプは非正値ノードのある CaseB で z=-8.25 のバイアス (C)、非正値のない CaseA では不偏 (z=-1.03)**。固定 floor は不偏 (|z|≤1.47) だが f 依存トレードオフ (CaseA 0.1% 7.14e7→1% 4.80e7→5% 3.06e6; CaseB 0.1% 1.00e7, 1% 1.42e7, 5% 2.43e6)。減衰 line search は安全だが CaseB α=0.058 で効果喪失 (4.24e7≈yavgK5 3.81e7)。保守圧縮 kpos は安全だが CaseB FOM 3.56e7≈yavgK5（max 誤差 1.39e-2 は良いが FOM 非単調）。**攻撃的 Haar 圧縮は正値制約下で正味利得小（負の結果）、full16 が最良 (2.98e11/9.20e9)、exact=inf**。Exp031 候補: (A) 非負拘束付き残差補正/再正規化、(B) 最適化 MG 大規模格子、(C) 大規模 3D 非分離 total-time crossover。

## Exp031 — 最適化マルチグリッド（事前確保・スパース Galerkin）の大規模格子スケーリング【完了 2026-12-23】

- **結果（3 格子 8×8/16×16/32×32, H=50k MC は 16×16, `experiments/031-optimized-multigrid-scaling/`）**: 事前確保 + スパース 5 点 Galerkin + ν=1/ω=0.7 で MG を最適化。**V-cycle 比が 11.6–13.0 → 5.9–6.8 Jacobi-step に短縮（~2 倍改善）**。反復数は依然 MG 有利 (32×32 err<1e-6: Jacobi 66 vs MG 9)。**実時間: 8×8 は Jacobi 1.6× 速い (0.59–0.64)、16×16 ほぼ同等 (0.84–0.98)、32×32 はタイト許容 (1e-4/1e-6) で MG ~1.07–1.10× 速い**（実行間変動あり）。MG setup 14/93/1508us は単一フィールドでは未償却。**32×32 で MG(1e-4) 場が 384 ノード負値 → support FAIL**（Exp030 の正値修復が必要）。16×16 MC 全 |z|≤1.0、MG(1e-4) FOM 1.127e10 (yavg の ~657 倍)、exact=inf。Exp032 候補: (A) 正値保持 MG (floor/damping/kpos 統合) 、(B) MG 階層の再利用で setup 償却を実測、(C) 64×64/3D scaling・ω/ν tuning・双一次 prolongation・W-cycle。

## Exp032 — 正値保持マルチグリッド残差補正（32×32）と setup 償却【完了 2026-12-23】

- **結果（16×16/32×32, 32×32 で H=50k MC, `experiments/032-positivity-mg-amortization/`）**: **32×32 の MG 補正は c=2..8 の有用域全域で負値ノードあり** (c=4: np384, min -4.15e-7, support FAIL)。**一方 Jacobi(1e-4) は min 2.5e-13/np0 で正値**（MG 粗補正のみがオーバーシュート）。正値修復: naive clamp0 は z=-4.74 の有意バイアス（CHECK FAILED）。固定 floor 0.1%/1% は不偏 (z0.82/0.96) だが ~12 桁のダイナミックレンジで FOM 崩壊 (5.98e3/6.22e2 vs yavg 7.62e6)。damped は α=0.00305 で利得なし (FOM 6.13e6≈yavg)。cpos(c=1) は err1.50e-3 と改善するも FOM 3.37e5 で yavg より悪い。**Jacobi(1e-4) が最良の正値実用場 (FOM 5.016e8, z=1.31, yavg の 66 倍)**、exact=inf。setup 償却: 32×32 の crossover K は V-cycle 比 7.26 で 1e-4: 319 / 1e-6: 466、比 5.93 の別実行で 58/29（タイミング変動大）。16×16 は比 6.10 で -1。総合: 32×32 非分離では正値・高精度なら Jacobi が MG より実用的。MG 逆転には V-cycle 比低減・非負 MG・多数フィールド再利用が必要。Exp033 候補: (A) 32×32 で Jacobi m=30→66→128 の非負性/FOM、(B) 非負制約付き MG (monotone V-cycle / 非負 prolongation / log 補正)、(C) 双一次 prolongation/W-cycle で比≲5、(D) 64×64・3D 非分離 scaling。

## Exp033 — 遷移確率混合 q=(1−η)qg+ηq0 による支持確保の対照実験（GitHub Issue #1）【完了 2026-12-23】

- **結果（32×32 非分離バリア、S=5 seeds×H=20k=pooled 100k、`experiments/033-mixture-support-control/`）**: Issue #1 の提案を実装。qg は正の部分の正規化（Zg=0 は q0 フォールバック）、q0=1/4、q=(1−η)qg+ηq0、重み分母は実際の q（w*=0.25/q）。支持条件は min q=η/4 で OK。**制御: exact T への mixture η=0.001/0.01/0.05 は |z|≤0.42、Jacobi 正値場への mixture η=0.001 は z=0.942 → 実装は正しく不偏**。**MG(1e-4) 場（非pos 384）への mixture は η=0.001 z=-9.808、η=0.01 z=-3.697 で pooled |z|≤3 に失敗**（heavy-tail/有限サンプル; 支持回復遷移の重み ~1/η）。η=0.05 は pooled z=-1.995 だが per-seed [-4.301,0.419]、FOM 2.98e6 で yavg 7.79e6 より悪化。MG-naive z=-9.136 FAILED。floor0.1% z=-0.945 FOM 6.10e3、damped z=-0.622 FOM 8.54e6、cpos z=0.189 FOM 4.61e5。**Jacobi(1e-4) が最良正値実用場 (FOM 1.19e9, z=0.800, T(1e-4)=8.45e4µs)**、exact ゼロ分散 (T=1.87e4µs, setup dense 18.68ms)。経路重み max: mix η=.05 8.74e-4 vs yavg 1.61e-5。setup 償却 crossover K（setup 1146.6µs / 1508µs）: 1e-4 43.7/57.5、1e-6 21.7/28.6、1e-3 237/312 RHS。結論: 混合は支持を保証するが MG 負値場では heavy-tail で実用にならず、正値 Jacobi 場の方が圧倒的に良い（Issue の有限分散注意を数値実証）。Exp034 候補: (A) 非負制約付き MG、(B) 正値 Jacobi 場の高精度化 m=30→128、(C) mixture の分割/RR 等の分散低減（重みクリップは C のため不可）、(D) 64×64・3D scaling。

## Exp035 — Jacobi 残差補正の非負性・支持の保証と正値場の高精度化【完了 2026-12-23】

- **結果（32×32 非分離バリア、S=5 seeds×H=20k=pooled 100k、`experiments/035-jacobi-positivity-high-accuracy/`; PR #3 が Exp034 を使用のため番号は Exp035）**: `L=I−K`, `K≥0`（`(K f)_i=(s_i/4)Σ_nbr f`）, `b≥0` より Jacobi 反復 `f^{m+1}=K f^m+b` は `f^0=I0>0` から常に厳密正。**m=0..300 の全反復で nonpos=0, min=2.107e-13**、支持 min q≥5.27e-2。閾値 m(1e-3)=13, m(1e-4)=30, m(1e-6)=66, m(1e-10)=139, m=256 err 5.55e-16。**全手法 |z|≤3 (ALL OK)**。FOM: yavg 8.40e6 → J(1e-4) 1.24e9 → J(1e-6) 4.52e10 → **J(1e-10) 1.04e17 (SE 7.60e-14)** → J(256) 3.85e28 → exact inf。経路重み max は yavg 1.61e-5 → J(1e-4) 1.02e-5 → J(1e-6) 8.86e-6 → J(1e-10) 8.092e-6。前処理込み T（basis 含む; setup yavg 1019µs, J(1e-10) 1494µs, dense exact 14226µs）: rel 1e-2 は J(1e-4) 1.130e3µs、rel 1e-3 は J(1e-6) 1.267e3µs、**rel 1e-4 は J(1e-10) 1.496e3µs (H_needed=1、dense exact より 9.5×、yavg より ~8e3× 速い)**。総合: 32×32 非分離では正値・支持・高精度を無償で保証する高反復 Jacobi 残差補正が最も実用的（MG の正値修復問題は Jacobi には存在しない）。Exp036 候補: (A) f^0=0 零初期化 Jacobi で basis 省略、(B) 64×64・3D 非分離 scaling、(C) Chebyshev/前処理で ρ(K) 依存低減、(D) Issue #2 の残差ベース分散予測指標、(E) PR #3 (Exp034) のリベース後レビュー。

## Exp036 — 零初期化（f⁰=0）Jacobi 残差補正による yavg 基底構築コストの省略【完了 2026-12-23】

- **結果（32×32 非分離バリア、S=5 seeds×H=20k=100k + 高 H 500k、`experiments/036-zero-start-jacobi/`）**: 零初期化 f^0=0 で Jacobi 反復し、basis 構築を省略。f^m=Σ_{j<m}K^j b≥0、**m_pos=32 で初の全ノード厳密正・支持 OK**（m=31 は nonpos=32, support minQ=0 FAIL）。閾値: zero m(1e-4)=54, m(1e-6)=91, m(1e-10)=165, m(1e-14)=239（I0-start は 30/66/139/213）。**setup: zero m=165 704.9µs vs I0 m=139 1338.9µs（basis 745µs を省略し ~634µs 削減、全閾値でほぼ一定）**。MC 100k: J-zero(1e-10) FOM 7.35e16 (SE 9.145e-14), zero(1e-6) 1.01e10, zero(1e-14) 1.51e24。**zero(1e-4) は 100k で z=+3.181 と |z|≤3 を外したが高 H 500k (fresh seeds) で z=-1.076 (max weight 2.36e-4) と不偏を確認**（重い重み裾の有限サンプル揺らぎ; m=54 は min 5.8e-16 で dynamic range 大）。T: rel 1e-2/1e-3 は zero(1e-6) 389.9/488.8µs、**rel 1e-4 は zero(1e-10) 705.9µs (H_needed=1; I0-start 1.50e3µs の ~2.1×、dense exact 1.022e4µs の ~14.5× 速い)**。総合: 32×32 では零初期化高反復 Jacobi (m≈91–165) が最良実用法。Exp037 候補: (A) 零初期化 Jacobi の 64×64・3D 拡張、(B) 零初期化 + Chebyshev/非負加速、(C) 分布源・複数バリア・高吸収での m_pos/m_needed scaling、(D) Issue #2 の残差ベース分散予測指標、(E) PR #3 (Exp034) リベース後レビュー。

## Exp037 — 零初期化 Jacobi 残差補正の 64×64 スケーリング【完了 2026-12-23】

- **結果（64×64 非分離バリア N=4096、S=5×20k=100k、`experiments/037-zero-start-64-scaling/`）**: T_ref=2.463135e-10, Jacobi step=10.906µs, dense setup=469915.5µs (~470ms)。零初期化 f^m≥0、**m_pos=64** (min 1.499e-45)、m=63 は support FAIL。thresholds raw m(1e-4)=56 (<m_pos → support FAIL; admissible m=64 err3.487e-5, minQ 8.55e-7), m(1e-6)=95, m(1e-10)=176, m(1e-14)=258。setup dense/zero: 1e-4 673×, 1e-6 454×, 1e-10 245×, 1e-14 167×。MC: zero(m=176,1e-10) mean 2.4631e-10 SE 1.473e-15 z0.955 FOM1.319e11; zero(m=258) FOM3.382e17 z1.136; exact inf zero-var。方向バイアス系 全 |z|≤1.14 OK。**ImplicitCapture は H=100k で z=-3.910 (per-seed [-25.583,-0.359], coll 1246.5, top0.1% share 0.9946, H_needed(1e-4)=3.06e12) と検証失敗**（重い重み裾による有限サンプル未収束; B だが実用不能 → 深部で方向バイアス必須の負の結果）。前処理込み T: rel 1e-4 は zero(m=176) **2678µs** vs dense exact 469916µs (**175× 高速**; 32×32 の 14.5× から優位拡大); rel 1e-2 1922µs (244×)。32→64 scaling: m(1e-10) 165→176 (+7%), m_pos 32→64 (2×), dense setup ×~46 (N³), zero setup(1e-10) 705→1919µs (×2.7)。総合: 大規模ほど零初期化高反復 Jacobi の総時間優位が拡大。Exp038 候補: (A) 零初期化 Jacobi の 3D 非分離・128×128 拡張、(B) 非負性を保つ Chebyshev/加速、(C) m≥m_pos を強制する実装ガイドと m_pos 一般式、(D) Issue #2 の残差ベース分散予測指標、(E) PR #3 (Exp034) リベース後レビュー。

## Exp038 — 3D 非分離媒質での零初期化 Jacobi 残差補正（16×16×16 vs dense exact）【完了 2026-12-23】

- **結果（3D 16×16×16 N=4096、6 方向、S=5×20k=100k、`experiments/038-zero-start-3d/`）**: T_ref=3.623608e-04, Jacobi step=13.471µs, dense setup=1622630.7µs (~1.62s)。零初期化 f^m≥0、**m_pos=16** (min 8.107e-15; m=15 support FAIL)。thresholds m(1e-4)=49, m(1e-6)=79, m(1e-10)=140, m(1e-14)=205。setup dense/zero: 1e-4 2458×, 1e-6 1525×, 1e-10 860×, 1e-14 588×。**MC 全手法 |z|≤3 (ALL OK)**: IC z-0.931 FOM5.02e3 (3D では 100k で収束、coll 96.5); zero(m49) FOM7.17e8; zero(m79) 1.13e12; zero(m140) 1.45e19; zero(m205) 8.02e26; exact inf。T: rel1e-2 zero(m49) 674.4µs 最良; rel1e-3/1e-4 zero(m79) 1065/1154µs 最良 (H_needed=111) → dense exact 1.623e6µs より **1406× 高速**（zero(m140) 1887µs でも 860×）。2D 64×64 の 175× から 3D で優位拡大。総合: 高次元・大規模ほど反復零初期化 Jacobi が dense 直接解法より有利。Exp039 候補: Issue #2 の残差ベース分散予測指標の初版検証（次フェーズ予定）。

## Exp039 — 随伴残差から分散悪化を予測できるか（GitHub Issue #2 の初版検証）【完了 2026-12-23】

- **結果（32×32, 3 バリア配置 × 9 場, S=5×10k=50k/場, `experiments/039-residual-variance-predictor/`）**: m1=max|r|/T_ref, m2=max|r_i|/max(|f_i|,δ=1e-9), m3=Σv_i|r_i|/(v.b), m3s=|Σv_i r_i|/(v.b) (v は L^T v=e_src; v.b=T_ref を diff≤3.4e-21 で確認)。全 27 場 support OK、**MC pooled |z|≤3 ALL OK**。**順位予測**: 配置内 m1/m3/m3s Spearman 1.000 (A/B/C)、m2 0.976/1.000/0.976; pooled n=24: **m3/m3s 0.999, m1 0.982, m2 0.962**。**大きさ(log)予測**: Pearson(log10) m2 0.982–0.985 最良、m1 0.973–0.980、m3 0.930–0.935。m3 と m3s は全場で数値一致（符号がほぼ揃う）。δ=1e-9 固定は m2 の順位を飽和させ得る（負の側面）。v の dense 求解は T と同程度コスト → 安価な MC/代理近似が必要（未解決）。**上界の証明なし（経験的指標）**。Issue #2 の二次モーメント方程式の実モデル照合は未実施。Exp040 候補: (A) v の MC/代理近似で m3 の予測性能・コスト検証、(B) 二次モーメント方程式の実モデル照合、(C) 多様な近似場・3D・分布源での頑健性と反例、(D) PR #3 (Exp034) リベース後レビュー。

## Exp040 — 訪問頻度 v の安価な Neumann 近似による残差指標（Issue #2 続き）【完了 2026-12-23】

- **結果（32×32, 3 配置 × 9 場, S=5×10k=50k/場, `experiments/040-visit-frequency-approximation/`）**: v の Neumann 打ち切り v_K=Σ_{j≤K}(K^T)^j e_src を検証（ALL OK）。**K=5,10 は source-右境界距離 16 未満で vK.b=0（正規化不能、相関 0）→ K≥距離が必要**。**K=20: relErrV 8.5e-3, vK.b/T_ref 3.3–3.6e-4, コスト dense の 0.23–0.41%（ktUs ~2.0–2.5µs vs dense 14–18ms）, m1K Spearman 1.000/Pearson 0.973–0.980, m3K Spearman 1.000/Pearson 0.924–0.930（exact v 0.930–0.935 とほぼ同等）**。K=40 relErr 5.5e-4, vK.b/T 0.24–0.28, cost 0.44–0.82%；K=80 vK.b/T ~0.97；K=160 1.000。pooled n=24: K=20 m1K 0.99/0.98, m3K 1.00/0.93。注: m3 の停止指標を O(N) 近似で実用計算可能（Exp039 の v dense 求解コストの欠点を解消）。副作用: K=20 の vK.b は T_ref の 1/3000 程度で絶対値は exact m3 と不一致（順位のみ検証）。Exp041 候補: 実モデルでの二次モーメント方程式 (I−M2)u=rhs, ρ(M2)<1 判定と MC 分散照合（Issue #2 残タスク）。

## Exp041 — 実モデルでの二次モーメント方程式の照合（Issue #2 残タスク）【完了 2026-12-23】

- **結果（32×32, 3 配置 × 9 場, S=5×10k=50k/場, `experiments/041-second-moment-equation/`）**: `u=M2 u+rhs`, `M2[i][j]=Σ_{d→j}(s_i/4)^2/q_d(i)`, `rhs=(s_i/4)^2/q_exit`。有限分散 iff ρ(M2)<1。**zero(m=32) ρ=12.51, zero(m=49) ρ=1.205 で二次モーメント発散（真の分散無限）** — minQ 6.7e-5/2.6e-2 >0、MC pooled |z|≤3 (ALL OK) でも有限分散は保証されない（PR #3 抽象二択過程の警告を実モデルで数値実証）。zero(m=66) ρ=0.977（sd_MC/sd_th 0.979–1.015）、m=91 ρ≈0.902（0.981–0.996）、m=139 ρ≈0.889（0.96–1.00）、exact var_theory ~3e-25。const/linear ρ≈0.80（有限だが重い裾で 50k var は理論の 75–90%）。27 場中 21 有限・6 発散、max |sd_MC/sd_th−1|=0.225。**停止基準は残差指標に ρ(M2)<1（余裕込み）を併用すべき**。低 m zero-start 場（m=32,49）の FOM は有限サンプルの見かけ値。Exp042 候補: (A) 残差指標 + ρ(M2) 併用の停止・選択規則、(B) ρ(M2) の安価推定、(C) 3D・分布源・mixture 場での有限性判定、(D) 発散場の H 依存破綻の実証、(E) PR #3 リベース後レビュー。

## Exp042 — 64×64 零初期化 Jacobi 場の二次モーメント有限性検証【完了 2026-12-23】

- **結果（64×64 config A x=40,b=0.15, 9 場, S=5×10k=50k/場, `experiments/042-second-moment-64/`）**: ρ(M2): const 0.807, linear 0.807, **zero m=64 89.32, m=80 1.868, m=95 1.328, m=128 1.023 で発散**、**m=176 ρ=0.917 (sd_MC/sd_th 1.049)、m=258 0.897 (1.188) は有限**。Exp037 の最適 m=176 は正当、低 m の FOM は有限サンプル値。const(1) は理論分散有限だが 50k MC が z=-16.524 FAILED・sd 比 0.0202（重い裾で 2% のみ捕捉）、linear 比 0.283 (z OK)。2D は格子増で ρ=1 境界 m が増える（32: 49–66 → 64: 128–176）。Exp043 候補: 3D 16³ の同検証。

## Exp043 — 3D 16×16×16 零初期化 Jacobi 場の二次モーメント有限性検証【完了 2026-12-23】

- **結果（3D 16³ barrier x=10,b=0.15, 9 場, S=5×10k=50k/場, `experiments/043-second-moment-3d/`）**: **全 9 場が ρ(M2)<1（発散 0）**。const 0.778, linear 0.779, zero m=49 0.8924, m=60 0.8760, **m=79 ρ=0.8702 (sd_MC/sd_th 0.954)**、m=100 0.8695 (0.924), m=140 0.8695 (0.842), m=205/exact 0.8695。**Exp038 の最適 m=79 は有限分散で正当**（2D 64×64 の m=95 発散と対照的；方向数 6 vs 4・次元で ρ 境界が変化）。const/linear は 3D では比 1.062/0.993 で MC 一致。**限界**: 超高精度 m=205/exact は `var=u_src−T_ref²` の桁落ち床 ~1.5e-21 (sd ~3.9e-11) が支配し理論 sd 比較不能（exact 真の分散 0、MC zero-var）。MC pooled |z|≤3 ALL OK。Exp044 候補: (A) 中心化分散式で超高精度域の数値床除去、(B) 3D 低 m/分布源/高吸収/複数バリアの ρ 境界、(C) 2D/3D ρ 境界のスケーリング則、(D) 残差指標+ρ 停止基準統合、(E) PR #3 リベース後レビュー。

## Exp044 — 二次モーメント境界 m* のスケーリング（2D/3D・格子サイズ）【完了 2026-12-23】

- **結果（2D L=16..128、3D L=8..24、層状+バリア媒質、`experiments/044-rho-boundary-scaling/`）**: 零初期化 Jacobi 場で ρ(M2(m)) が 1 を跨ぐ最小 m\* を測定（Collatz–Wielandt 両側上界で収束判定、A 相当）。**2D: m\* = 1.368·L^1.099、3D: m\* = 1.045·L^1.246（R²=0.999）**。m\*/L は 1.76→2.16 (2D)、1.72→2.25 (3D) と緩やかに増加。**m_pos = L が全ケースで厳密に成立**（右面スコア面からの x 距離が支配、1 step で 1 列ずつ正値化）。m(1e-6) は L にほぼ依存せず（2D 95 で飽和、3D 54→89）、**m\*/m(1e-6) は 2D 大格子で >1（L=128 で 2.92）・3D では <1（0.25–0.61）** → 2D では 1e-6 の場誤差でも有限分散を保証できない。ρ(exact) は L とともに増加（2D 0.8651→0.8992、3D 0.8087→0.8483、理論上 ≤1）。**失敗記録: T を絶対残差で解くと L=96/128 の ρ(exact) が 0.936/1.068 の見かけ発散 → 相対残差 1e-13 で 0.8986/0.8992 に修正**（深部吸収層の相対精度が必須）。吸収スケールは m\* を強く変える（aScale 0.5/1/2: 2D 82.7/62.8/47.7）が、バリア強度の影響は小さい（≤2.4%）。跨ぎ評価は全て Collatz ギャップ ≤1e-4。Exp045 候補: (A) さらに大きい L での α の安定性、(B) 分布源・高吸収・非立方・複数バリアでの m\*、(C) 残差指標 + ρ + m\* の統合停止則、(D) m_pos の一般式の導出、(E) PR #3 リベース後レビュー。

## Exp045 — m\* の次元・形状依存（1D/2D/3D、非立方、複数バリア、吸収）【完了 2026-12-23】

- **結果（1D L=64..512、2D 32²..96²・直方体・媒質変化、3D 16³ と同体積 8192、`experiments/045-shape-dimension-mstar/`）**: **m_pos = gx が全ケースで成立**（スコア面 x=gx からの x 距離が支配; 証明可能）。**1D: m\* = 1.324·L^1.037 (R²=1.000)**、2D 立方（32..96）: 1.497·L^1.079（Exp044 全範囲 1.368·L^1.099 と整合）、3D（Exp044）1.045·L^1.246 → **α は方向数とともに 1.04→1.08–1.10→1.25 と増加**。**非立方（32×64, 64×32, 64×96, 96×64）の m\* は同じ gx の立方予測の 0.99–1.02 倍**で、横方向長さ gy への依存は ≤2%。3D 同体積でも gx=32 → m\*=70.57 vs gx=16 の 33.55–34.86（gx 倍で +110%、横 2 倍で +1.6/+4%）。**複数バリア {24,40} は ×1.00 とほぼ無影響**、**吸収 aScale 0.5/2.0 は ×1.35/×0.74** と支配的。m\* は源分布に依存しない（M2 カーネルは f^m のみで決まる）。跨ぎ評価は全て Collatz ギャップ ≤1e-4。Exp046 候補: (A) 残差指標+ρ+m\* の統合停止則と MC 検証、(B) 分布源・周期境界・極端アスペクト比、(C) m\* の解析近似、(D) PR #3 リベース後レビュー。

## Exp046 — 残差指標 + ρ(M2) の統合停止則と MC 検証【完了 2026-12-23】

- **結果（32×32 非分離バリア、3 配置 × 12 場、S=5×H=10k=50k/場、`experiments/046-integrated-stopping-rule/`）**: **残差指標（m1/m2/m3K）は有限性フィルタにならない（負の結果）** — 発散場（ρ≥1）の m3K は 702–2,001 だが安全場の const(1) は 3.125e8 で、安全場の最大値を閾値にすると発散 12/12 場が通過。m1/m2 も同様。**固定 H の MC |z|≤3 は発散 12 場でも全て通過**（|z|≤1.6）→ z 検定・FOM は有限性の証拠にならない。**ρ の判定モード**（Collatz 上界 `ρHigh≤0.95` で accept、下界 `ρLow≥0.95` で reject）は 39 回で accept 24/reject 15/undecided 0、**平均 88 Jacobi step 相当（最大 733）** で、値の収束（平均 6,082、最大 22,935 step）より ~70 倍安い。安全 24 場は |z|≤3 全 OK だが const/linear 6 場は sd 比 0.78–0.90（重い裾で 50k が分散を 10–23% 過小評価）。推奨則: `m≥m_pos` で ρ の判定証明を定期実行し accept で停止（m3K は精度の目安に留める）。Exp047 候補: (A) 判定モードを走査ループに組込み m_stop と総時間を Exp036/037 の固定閾値と比較、(B) 64×64・3D での判定コスト、(C) 重い裾の事前検出と RR/分割、(D) ρ の安価な上界近似、(E) PR #3 リベース後レビュー。

## Exp047 — 判定モード ρ 証明を走査ループに統合し、固定閾値則と比較（32×32/64×64）【完了 2026-12-23】

- **結果（32×32・64×64 config A、MC S=5×H=10k、`experiments/047-certified-scan-loop/`）**: m_pos から×1.25 のチェックポイントで判定モード ρ（`ρHigh≤0.95` で accept）を走査ループに統合。**32×32: m_cert=79 < m(1e-6)=91**（両者安全域、ρ 0.92/0.90）だが実時間は 11.2 ms vs 1.5 ms（T 込み）。**64×64: m_cert=157 vs m(1e-6)=95 で、m=95 の場は ρ=1.3285 → 真の分散無限**（MC z=1.03 は見かけ値、maxW/T_ref 87）。m_cert は ρ∈[0.9398,0.94999] で sd 比 1.016・z=0.66 と検証済み。コストは 146.8 ms vs 固定閾値則 8.5 ms（~17 倍）だが MC 本体に比べれば無視でき、固定則は不正確。証明コストは m_pos 初回（837 反復）と accept 直前（572）が支配的で、途中は warm start で 2–42 反復。Exp048 候補: (A) 初期ベクトルを場 f にして初回コスト削減、(B) チェックポイント間隔の最適化、(C) ρ の安価な上界近似で絞り込み、(D) Exp037 の T 最適則との総時間比較、(E) 3D・分布源への適用と重い裾の事前検出、(F) PR #3 リベース後レビュー。

## Exp048 — 判定証明のコスト最適化（初期ベクトル × チェックポイント間隔）【完了 2026-12-23】

- **結果（32×32・64×64 config A、初期ベクトル 3 種 × 間隔 4 種、`experiments/048-certificate-optimization/`）**: **初期ベクトルを場 f にすると悪化（負の結果）** — 64×64 ×1.10 で 4,024 反復（ones+warm 1,508 の 2.7 倍）、×1.25 で 1,979 vs 1,462。場は M2 の Perron ベクトルの良い近似ではなく、特に reject 判定で悪化（場の Collatz 下界が低いまま）。accept 側では有効な場合あり（32×32 ×2.00 は 1 反復で [0.40,0.9032] を証明）。field-first は ones+warm と同等（反復数同一）。**間隔を広げると総反復数が減る**（64×64: ×1.10 1,508 → ×2.00 1,336、−11%）が m_cert は 157→256 に遅れ余裕は増す。実時間差は変動（±15%）と同程度。**m_pos 初回が支配的**（64×64 で 57%、32×32 で 29%）。Exp049 候補: (A) m_pos 初回コスト削減（安価な上界・証明開始を後ろにずらす・場から数回回す hybrid）、(B) accept は場・reject は warm の hybrid、(C) 3D・分布源、(D) 重い裾の事前検出、(E) PR #3 リベース後レビュー。

## フィードバック（GitHub Issue/PR）バックログ

- **Issue #1 (OPEN, 2026-12-23, @lagmajin)**: 「Exp031: 32×32 の負値384点に対し、遷移確率の混合で支持を確保する対照実験」（無害な研究提案としてバックログ追加、**対応済み: Exp033, commit 57a8fee, 結果コメント済み**）。
  - 提案: 正の部分から正規化した誘導分布 qg と、寄与し得る全遷移に正の確率を与える基準分布 q0 を用意し、`q=(1−η)qg+ηq0` とする。qg の正規化定数がゼロなら q0 に戻す。重みの分母には実際の混合密度 q を使う。源の抽選を変える場合も同様に確認する。
  - η=0.001, 0.01, 0.05 で同一入力・複数 seed を比較。`q≥ηq0` で局所的な支持は保てるが、長経路の有限分散までは保証しない点を明記。経路重みの上位分位点・最大値、参照解との偏差（z/bias）、前処理込み同一精度総実行時間を記録する。
  - 32×32 の setup 1,508µs を含め、同一作用素で右辺を何回変えると Jacobi を上回るか（crossover K）も併記する。
  - 検証方針: 重みが実際の混合 q を使い q>0 支持が確保されれば推定量は **B（不偏推定）**。長経路の重み裾・分散は実測で確認する。Exp032 の固定 floor / damped / cpos / Jacobi(1e-4) と比較する。
  - **2026-12-23: 対応方針・研究計画を Issue #1 にコメント返信済み**（受理し Exp033 として実施予定、未検証）。検証完了時に実験番号・コミット・結論をコメント報告する。
  - **2026-12-23: 検証完了 → Exp033 (commit 57a8fee) の結果を Issue #1 にコメント報告済み**（https://github.com/lagmajin/nuclear-transport-research/issues/1#issuecomment-7992008825）。結論: 局所支持は q≥ηq0 で保証、制御（exact/Jacobi 正値場）は不偏だが、MG 負値場では η=0.001/0.01 が heavy-tail で |z|≤3 失敗、η=0.05 は FOM 悪化。正値 Jacobi 場が最良。
- **Issue #2 (OPEN, 2026-12-23, @lagmajin)**: 「研究方針案：Exp033の次に、随伴残差から分散悪化を予測できるか検証」（無害な研究方針提案としてバックログ追加、**初版完了: Exp039–Exp041 (commits eefe893, 6b6235b, 31c8085), 結果コメント済み; 残タスクあり**）。
  - 提案: 同じ 32×32 媒質で Jacobi / MG / 混合率の各候補について、(a) 絶対残差の最大値、(b) 局所相対残差 `|r_i|/max(|I_i|,δ)`（δ は診断用で抽選確率の下限と区別）、(c) 訪問頻度で重み付けした残差、を比較。小格子で吸収・終端を含む実際の遷移確率と重みから推定量の二次モーメント方程式を組み、有限性と MC 分散を照合する。未使用のバリア位置・強度で、どの指標が分散悪化や手法順位を予測できるか確認し、失敗する反例も残す。最初は経験的な停止指標として評価し、証明できた条件に限り上界と呼ぶ。
  - 対応方針: 受理・バックログ追加（次テーマ候補）。進行中の実験を優先し、次のテーマ選定時に検討する。既存の Exp033 / PR #3（支持と二次モーメントの違い）と重複する部分は統合し、採否と理由を Issue #2 に記録する。
  - **2026-12-23: 対応方針・研究計画を Issue #2 にコメント返信済み**（https://github.com/lagmajin/nuclear-transport-research/issues/2#issuecomment-7992191424）。未着手（次テーマ候補）。
  - **2026-12-23: 初版検証完了 → Exp039 (commit eefe893) の結果を Issue #2 にコメント報告済み**（https://github.com/lagmajin/nuclear-transport-research/issues/2#issuecomment-7992612512）。結論: 残差指標は log relvar と Spearman 0.962–0.999 で強く相関（順位は m3/m3s 0.999、log 大きさは m2 0.983）。上界の証明なし。残タスク: 実モデルでの二次モーメント方程式照合、v の安価な近似、多様な場・3D・分布源での検証。
  - **2026-12-23: 続き完了 → Exp040 (commit 6b6235b, v の Neumann 近似) と Exp041 (commit 31c8085, 二次モーメント方程式) の結果を Issue #2 にコメント報告済み**（https://github.com/lagmajin/nuclear-transport-research/issues/2#issuecomment-7992903458）。要点: v_K は K=20 で dense の 0.23–0.41% コストで順位予測同等（K≥source-境界距離が必要）; 実モデルで zero(m=32) ρ(M2)=12.51, zero(m=49) ρ=1.205 が**二次モーメント発散（支持・|z|≤3 でも有限分散保証なし）**、m≥66 は ρ<1 で理論 sd と MC 一致。Issue #2 当初項目は初版完了、残タスクは Exp040/041 README §4/§5。
  - **2026-12-23: 追加検証完了 → Exp042/Exp043 (commit 2675928) の結果を Issue #2 にコメント報告済み**（https://github.com/lagmajin/nuclear-transport-research/issues/2#issuecomment-7993156937）。要点: 64×64 は m=64–128 が ρ≥1 で m=176 (0.917)/258 (0.897) のみ有限（Exp037 最適 m=176 は正当、低 m FOM は見かけ値）; 3D 16³ は全 9 場 ρ<1（m=79 0.8702、Exp038 最適は正当）; 超高精度 3D m=205/exact は var 桁落ち床 ~1.5e-21 (sd ~3.9e-11) が支配。
  - **2026-12-23: 境界スケーリング完了 → Exp044 (commit 400e21b) の結果を Issue #2 にコメント報告済み**（https://github.com/lagmajin/nuclear-transport-research/issues/2#issuecomment-7995642938）。要点: m\*≈1.37L^1.10 (2D)/1.05L^1.25 (3D)、m_pos=L、2D 大格子では m\*>m(1e-6)、T の相対残差が有限性判定に必須。
  - **2026-12-23: 形状・次元依存完了 → Exp045 (commit ad36131) の結果を Issue #2 にコメント報告済み**（https://github.com/lagmajin/nuclear-transport-research/issues/2#issuecomment-7995972004）。要点: m_pos=gx、1D α=1.04/2D 1.08–1.10/3D 1.25、非立方は gx 支配（gy 依存 ≤2%）、複数バリア無影響・吸収支配的。
  - **2026-12-23: 統合停止則の検証完了 → Exp046 (commit 80898dc) の結果を Issue #2 にコメント報告済み**（https://github.com/lagmajin/nuclear-transport-research/issues/2#issuecomment-7996354845）。要点: 残差指標は有限性フィルタにならず（発散 12/12 が安全場最大 m3K 以下）、固定 H の MC |z|≤3 も発散場で通過。判定モードの ρ 証明（ρHigh≤0.95）は平均 88 Jacobi step で安く、停止則のゲートは ρ であるべき。
  - **2026-12-23: 走査ループ統合完了 → Exp047 (commit 318aded) の結果を Issue #2 にコメント報告済み**（https://github.com/lagmajin/nuclear-transport-research/issues/2#issuecomment-7996602912）。要点: 32×32 は m_cert=79<m(1e-6)=91、64×64 は m_cert=157 で m(1e-6)=95 の場は ρ=1.33（真の分散無限、MC は見かけ正常）。実時間は ms オーダーで実用。
  - **2026-12-23: 証明コスト最適化完了 → Exp048 (commit ad4ddf2) の結果を Issue #2 にコメント報告済み**（https://github.com/lagmajin/nuclear-transport-research/issues/2#issuecomment-7996749031）。要点: 場を初期ベクトルにすると悪化（64×64 ×1.10 で 2.7 倍）、warm start が最良。間隔を粗くすると総反復数 −11% だが停止は遅れる。m_pos 初回が依然 57% を占める。
- **PR #3 (OPEN, 2026-12-23, @lagmajin, branch `research/exp034-support-second-moment`)**: 「Exp034: 支持と二次モーメントの違いを二択過程で検証」（無害・有益な補助検証として**受理方針、ただし保留**）。
  - 内容: 抽象的二択過程（継続確率 p、提案 q、K 回上限）で `E[W²]=(1-p)²/(1-q)Σ_{n=0}^{K-1}(p²/q)^n+(p²/q)^K` を解析し、q>0 でも q≤p² なら K 増大で発散することを示す。p=.9, q=.5 で K=8 の 48.9 から K=64 の 2.65e13 へ増大。MC 検算 (p=.6,q=.5,K=12,N=400k: mean 1.00049, z=0.824)。「抽象モデルの結果であり Exp033 の分散が発散する結論ではない」と注記済み。
  - **保留理由**: 本 PR は `experiments/034-support-and-second-moment/` と CMake target `exp034` を使用。本日 master 側の別実験（Jacobi 残差補正の非負性・高精度化）は番号衝突を避けて Exp035 にリネームしたため、Exp034 は本 PR 用に空けてある。しかし PR は古い master 基点で docs/02-roadmap.md・docs/references.md・README.md・CMakeLists.txt が現在の master と CONFLICTING。**PR ブランチを最新 master へリベースし、docs 衝突を解消した後に再確認してマージする**。
  - 分類: 二択過程の解析は A（厳密計算）、重み補正の平均保存は B。不偏性・発散条件は Exp033 の heavy-tail 所見と整合。
  - **2026-12-23: 対応方針・保留理由を PR #3 にコメント返信済み**（https://github.com/lagmajin/nuclear-transport-research/pull/3#issuecomment-7992192045）。リベース・衝突解消待ち。

## 継続的な進め方

- 有望な Exp002/003 を優先し、結果が良ければ深掘りして新テーマを自主的に追加する。各実験は証明・誤差上界/CI・数値検証・既存比較を README に記録し、失敗・未解決も消さない。
- 区別ラベル: **A 厳密同値 / B 不偏推定（補正付き）/ C 近似・バイアス**。FOM は不偏推定にのみ適用し、バイアス対照は正確性（z・bias）で判定する。
- C++17 標準のみ、pure な遷移関数 + RNG で CUDA/HLSL 移植を容易にする。外部論文は出典と URL を `docs/references.md` に追記し、検索失敗時はその理由を同じく記録する。
- コミット・プッシュ: 実験単位でコミットする。リモートが未設定の間はローカルコミットのみ。リモート URL が提供され次第 `git remote add` してプッシュする。
