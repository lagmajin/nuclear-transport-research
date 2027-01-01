# 参考文献・出典一覧

調査日: 2026-12-23
分類方針: 【一次確認】= 出版社・著者・研究機関の一次ページまたは全文を `web_fetch` で取得して書誌・URL を確認。【二次確認】= 検索結果スニペット、または取得した二次資料の参考文献リストで書誌を確認。【要一次確認】= 書誌は既知だが今回 URL/DOI を取得できなかったもの（検索障害）。推測 URL/DOI は記録しない。

---

## A. 核輸送・ハイブリッド VR（CADIS / FW-CADIS / 決定論的随伴）

- **[R1]【二次確認】CADIS 原点**
  J. C. Wagner, A. Haghighat,
  "Automated Variance Reduction of Monte Carlo Shielding Calculations Using the Discrete Ordinates Adjoint Function",
  *Nuclear Science and Engineering*, **128** (1998), pp. 186–208.
  - 確認経路: Matijević, Pevec, Ječmenica, "I2S-LWR Activation Analysis ... SCALE6.1", *Journal of Energy* 65-1 (2016), pp. 138–150 の参考文献 [7] および本文。全文: <https://hrcak.srce.hr/en/file/293970>
  - ORNL SCALE/MAVRIC の CADIS/FW-CADIS 解説ページ（検索スニペットでは確認、直接 fetch は 521）: <https://www.ornl.gov/scale/scale/radiation-shielding>
  - 要点: 離散 ordinates(S_N) 随伴フラックスで空間・エネルギー依存の重要度マップ（weight windows）と源バイアスを一貫生成し、局所検出器応答の分散を低減する。

- **[R2]【二次確認】FW-CADIS 原著（会議）**
  J. C. Wagner, E. D. Blakeman, D. E. Peplow,
  "Forward-Weighted CADIS Method for Global Variance Reduction",
  *Transactions of the American Nuclear Society*, **97** (2007), pp. 630–633.
  - 確認経路: hrcak 全文 PDF の参考文献 [12]。<https://hrcak.srce.hr/en/file/293970>

- **[R3]【二次確認】FW-CADIS 拡張版（全球・領域的 VR、学術誌）**
  J. C. Wagner, D. E. Peplow, S. W. Mosher,
  "FW-CADIS Method for Global and Regional Variance Reduction of Monte Carlo Radiation Transport Calculations",
  *Nuclear Science and Engineering*, **176** (2014), pp. 37–57.
  - 確認経路: hrcak 全文 PDF の参考文献 [13]。<https://hrcak.srce.hr/en/file/293970>
  - FW-CADIS の機構（hrcak 本文による確認）: 追加の前進 S_N 計算で前進フラックス φ を求め、随伴源を「逆前進フラックス重み」で再分布（DOAS）。これにより実際にはフラックスの小さい深遮蔽領域へ MC 粒子を「ブースト」し、領域全体のメッシュ・タリーで相対誤差を均一化する。CADIS が局所随伴源で「空間的影（spatial shadowing）」を生じる問題を緩和する。粒子の平均重みは随伴フラックス（重要度）に逆比例する。

- **[R4]【二次確認】ORNL ハイブリッド法レビュー**
  J. C. Wagner, D. E. Peplow, S. W. Mosher, T. M. Evans,
  "Review of Hybrid (Deterministic/Monte Carlo) Radiation Transport Methods, Codes, and Applications at Oak Ridge National Laboratory",
  *Progress in Nuclear Science and Technology*, **2** (2011), pp. 808–814.
  - 確認経路: hrcak 参考文献 [14]。<https://hrcak.srce.hr/en/file/293970>

- **[R5]【二次確認】決定論的 S_N ソルバ Denovo**
  T. M. Evans, A. S. Stafford, R. N. Slaybaugh, K. T. Clarno,
  "Denovo: A New Three-Dimensional Parallel Discrete Ordinates Code in SCALE",
  *Nuclear Technology*, **171** (2010), pp. 171–200.
  - 確認経路: hrcak 参考文献 [8]。Koch–Baker–Alcouffe 輸送スイープ、Krylov 多群反復、Step Characteristic 陽性性など。CADIS/FW-CADIS の随伴・前進フラックス計算に使用。

- **[R14]【二次確認】輸送理論の古典的教科書（hrcak 参考文献内で確認）**
  - G. I. Bell, S. Glasstone, *Nuclear Reactor Theory*, Van Nostrand Reinhold, 1970.（hrcak [5]）
  - E. E. Lewis, W. F. Miller Jr., *Computational Methods of Neutron Transport*, American Nuclear Society, 1993.（hrcak [6]）
  - URL（両書誌を確認した二次資料）: <https://hrcak.srce.hr/en/file/293970>

- **[R13]【一次確認: arXiv API】核 MC の分散低減・相関（関連研究、CG ではない）**
  K. Fröhlicher, E. Dumonteil, L. Thulliez, J. Taforeau, M. Brovchenko,
  "Generational variance reduction in Monte Carlo criticality simulations as a way of mitigating unwanted correlations",
  arXiv:2301.03882 (2023).
  - URL: <https://arxiv.org/abs/2301.03882> （arXiv Export API で 200 確認）
  - 要点: 臨界計算の power iteration を Adaptive Multilevel Splitting として再定式化し、随伴フラックス推定で除去/分裂の空間・世代・スペクトル属性を最適化、中性子クラスタリング相関を緩和。独立粒子・線形輸送の VR でも相関制御は先端的論点。

---

## B. CG / レンダリング側の先行研究（重複確認の核心）

- **[R6]【一次確認】ADRRS — 核→CG の随伴 RR/分割・weight window の橋渡し（最重要重複）**
  J. Vorba, J. Křivánek,
  "Adjoint-Driven Russian Roulette and Splitting in Light Transport Simulation",
  *ACM Transactions on Graphics* **35**(4), 2016 (Proc. ACM SIGGRAPH 2016).
  - 一次ページ（200 取得）: <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>
  - DOI: <https://doi.org/10.1145/2897824.2925912>
  - PDF: <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/2016-vorba-adrrs-paper.pdf>
  - 要点（一次ページ抄録）: 「ロシアンルーレットと分割は中性子輸送では基本的重要度サンプリングだが、光輸送では注目が薄かった」と明記。経路の期待寄与を **経路重み × 随伴輸送解の事前計算値** として推定し、weight window を生成。重要でない領域では早期終了、重要領域では分割。ゼロ分散ランダムウォーク理論との関連付け、パスガイディング（Vorba et al. 2014）との相補性を述べる。
  - **重複判定**: 「随伴重要度による RR/分割・重み窓・ゼロ分散理論を CG に持ち込む」基本アイデアは ADRRS が既に公表済み。CADIS/weight window/ADRRS の中核は新規ではない。Exp001 は新規手法ではなく、その厳密性を自前ハーネスで検証する基礎実験と位置付ける。

- **[R8]【一次確認】Practical Path Guiding（重要度/随伴駆動サンプリング側の先行）**
  T. Müller, M. Gross, J. Novák,
  "Practical Path Guiding for Efficient Light-Transport Simulation",
  *Computer Graphics Forum* **36**(4) (Proc. EGSR 2017).
  - URL（著者出版リスト 200 で確認）: <https://jannovak.info/publications/PathGuide/index.html>
  - 関連: 随伴/入射重要度に基づく方向サンプリング。CADIS の「源・方向バイアス + 尤度比重み補正」に概念的に対応する部分は、パスガイディングとして CG に既に存在する。ADRRS は RR/分割（窓）側、PG はサンプリング方向側を担い、組合せが有効と ADRRS ページにも記載。

- **[R7]【一次確認】残差比トラッキング（不均質媒質の距離サンプリング）**
  J. Novák, A. Selle, W. Jarosz,
  "Residual Ratio Tracking for Estimating Attenuation in Participating Media",
  *ACM Transactions on Graphics* **33**(6) (Proc. SIGGRAPH Asia 2014), Shenzhen.
  - プロジェクト: <https://jannovak.info/publications/RRTracking/index.html>
  - PDF: <https://jannovak.info/publications/RRTracking/RRTracking.pdf>
  - BibTeX: <https://jannovak.info/publications/RRTracking/RRTracking.bib>
  - 関連: 核輸送のウッドコック/デルタトラッキングとその分散低減・重み付き変種に対応。CG 側でも不均質体積レンダリングで普及・拡張済み。

- **[R9]【一次確認】体積 MC の STAR サーベイ（二次資料として有用）**
  J. Novák, I. Georgiev, J. Hanika, W. Jarosz,
  "Monte Carlo Methods for Volumetric Light Transport Simulation",
  *Computer Graphics Forum* **37**(2) (Eurographics 2018 State of the Art Reports).
  - URL: <https://jannovak.info/publications/VolumeSTAR/index.html>

- **[R10]【一次確認】ゼロ分散トランスミッタンス推定**
  E. d'Eon, J. Novák,
  "Zero-variance Transmittance Estimation", Proc. EGSR 2021.
  - URL: <https://jannovak.info/publications/ZeroVarTrans/index.html>
  - 関連: ゼロ分散ランダムウォーク/輸送推定の理論がレンダリングでも研究されている。ADRRS のゼロ分散理論接続と合わせ、「新しい計算省略・分散低減の数学」の先行枠組み。

- **[R11]【一次確認】不偏レイマーチング・トランスミッタンス**
  M. Kettunen, E. d'Eon, J. Pantaleoni, J. Novák,
  "An Unbiased Ray-marching Transmittance Estimator",
  *ACM Transactions on Graphics* **40**(4) (SIGGRAPH 2021).
  - URL: <https://jannovak.info/publications/URM/index.html>

- **[R12]【一次確認】スペクトル/分解トラッキング**
  P. Kutz, R. Habel, Y. K. Li, J. Novák,
  "Spectral and Decomposition Tracking for Rendering Heterogeneous Volumes",
  *ACM Transactions on Graphics* **36**(4) (SIGGRAPH 2017).
  - URL: <https://jannovak.info/publications/SDTracking/index.html>

> [R7]–[R12] の URL はすべて Jan Novák 氏の公式出版リスト <https://jannovak.info/> の `web_fetch`（200）で書誌・巻号・会議・リンクを確認した。

---

## C. 要一次確認（今回 URL/DOI 未取得。推測しない）

- **[P1] DSA / 決定論的反復加速の古典的レビュー**
  M. L. Adams, E. W. Larsen,
  "Fast iterative methods for discrete-ordinates particle transport calculations",
  *Progress in Nuclear Energy* **40**(1), 2002, pp. 3–159.
  - 状況: 書誌は確度の高い既知情報だが、今回 URL/DOI を取得できず。理由は下記「検索・取得失敗ログ」。arXiv API は学術誌論文に不向きで無関係なノイズが多く、ORNL ページは 521、`web_search` は exact-title クエリでも 502 だった。次回、ScienceDirect/DOI/安定リポジトリで一次確認する。DOI の推測は行わない。

- **[P2] 暗黙的捕獲 / 生存バイアスの専用一次・教科書**
  例: I. Lux, L. Koblinger, *Monte Carlo Particle Transport Methods: Neutron and Photon Calculations*, CRC Press, 1991. または MCNP/OpenMC ドキュメントの survival biasing / implicit capture 節。
  - 状況: 今回専用ソースを fetch できず（`web_search` 502）。ただし重み補正の不偏性は Exp001 で解析参照解に対し数値検証済み（`experiments/001-implicit-capture-rr/`）。次回公式ドキュメント/教科書 URL を補う。

- **[P3] 流体・DSMC 橋渡し（長期・高リスク）**
  G. A. Bird, *Molecular Gas Dynamics and the Direct Simulation of Gas Flows*, Oxford University Press, 1994.
  - 状況: 今回 URL/版を一次確認できず。DSMC は非線形ボルツマン方程式を粒子間衝突で解き、中性子 MC のような独立・線形輸送粒子ではないため、RR/分割/weight window の前提（独立粒子・線形）が崩れる。転用は自明でなく未解決課題。Exp006 候補。

- **[P4] FW-CADIS 的「大域的均一相対誤差」の CG 側新規性確認（最重要の未確認重複調査）**
  核側 FW-CADIS は前進フラックスで随伴源を逆重み付けし、領域全体の相対誤差を均一化する [R2][R3]。ADRRS の weight window は経路の局所的期待寄与（w×随伴解）をほぼ一定に保つ CADIS 的・局所重要度寄りであり [R6]、画像空間の適応サンプリング/再構成は観測ノイズを目標にするが前進+随伴の決定論的ハイブリッド解を使わない。「FW-CADIS のような前進重み付き大域的 VR がレンダリングで未開拓か」は、TOG/EG/EGSR/STAR を横断する専用 related-work 検索が必要だが、`web_search` 502 と arXiv HTML 504 のため今回は完結できず。**新規性は暫定的な仮説にとどめ、主張しない。** Exp000（文献フォローアップ）として検索回復後に確認する。

---

## D. 検索・取得失敗ログ（理由の報告）

- Exp231: Exp228/230 と Issue #4。外部検索なし。単一場の対照量を別系列で再評価、元のずれは非再現。

- Exp230: Exp228 の既存標本から算出。外部検索なし。b=0.15 の周辺分散差の個別区間はゼロを含まず。

- Exp229: Exp216/227/228 を使用。外部検索なし。作動後独立を仮定する区間は共有時には適用不可。

- Exp228: Exp225/227、Issue #4。外部検索なし。作動後の独立化は差の検査費用を増加させた。

- Exp227: Exp206/214/221/223 から共有部分の上界を導出。外部検索なし。作動後の残差相関は未確定。

- Exp226: Exp225 の人工窓境界検査。外部検索なし。両窓同時RRと分裂上限64は未検証。

- Exp225: Exp200/224 からの続行。外部検索なし。子ごとの小計による微差を記録し累積順を修正。

- Exp224: Exp223 の共通区間判定を再利用。外部検索なし。差専用で作動時の再計算が残る。

- Exp223: Exp221 を再生。外部検索なし。最初の窓作動は分裂のみ観測、後続RRの寄与は未分離。

- Exp222: Exp221 の固定予算追試。外部検索なし。平均差検査の精度は近似一致、厳密な保証はない。

- Exp221: Issue #4、Exp220。同一親の方式差を検査。外部検索なし。独立Tで個別 z 検査1件未達。

- Exp220: Exp215/218 の既存系列平均と Exp219 の影響診断。外部検索なし。同一seedの効果は条件依存。

- Exp219: Exp218 block 1 の同一系列再生。外部検索なし。除外診断は原因の同定ではない。

- Exp218: Exp216/217 と Issue #4。外部検索なし。個別 z 検査2件未達、推定SE超過1件。

- Exp217: Exp216 の上下界と Exp203/205 Slot 1 の計時を使用。外部検索なし。単価一定の仮定が残る。

- Exp205 Slot 1: Exp203 原表と同一系列で48行一致。外部検索なし。実行時刻による変動の要因は未特定。

- Exp216: Exp207/212/214 の局所分散式と Exp215 平均。外部検索なし。分散順位は総時間順位を決めない。

- Exp215: Exp214 の決定論的上界と独立系列を比較。外部検索なし。単一標本の超過は母分散上界を反証しない。

- Exp214: Issue #4、Exp212/213 の空ビンを除外。外部検索なし。単一標本の比から真の緩さは判定できない。

- Exp213: Issue #4、Exp212 の z 周期縮約。外部検索なし。速度比は時刻・出力条件の影響を含む。

- Exp212: Issue #4、Exp208/211 の分裂閾値処理から導出。外部検索なし。粗い重み分割ではExp210より緩い。

- Exp211: Issue #4、Exp210 の到達区間に群を導入。外部検索なし。8群でも改善は小さい。

- Exp210: Issue #4、Exp207〜209 の局所上界と外向き丸めを継承。外部検索なし。通常窓で区間併合の改善が停滞。

- Exp209: Issue #4、Exp208 の状態別上界を再利用。外部検索なし。直接列挙の指数増加が残る。

- Exp208: Exp206/207 と Issue #4。外部検索なし。格納値を定数とした実数モデルに限定し、有限精度サンプリングの保証は未実施。

- Exp207: Issue #4 と Exp206 の条件付き分散から導出。外部検索なし。倍精度の上界評価に丸め保証なし。

- Exp206: Issue #4、Exp200 runHistory、Exp204 の支持検査から導出。外部検索なし。理想化モデルの十分条件で、分散上界は性能予測には緩い。

- Exp205: Exp203 原表と Issue #4。外部検索なし。事前計測のみでは時間帯効果は未判定。

- Exp204: Exp200 runHistory と Issue #4。外部検索なし。3場の方向抽出を検査、全経路の有限分散は未証明。

- Exp203: Issue #4、Exp202 の大標本条件を追試。外部検索なし。短縮の再現に至らず。

- Exp202: Issue #4 と Exp201 の生データを使用。外部検索なし。60万履歴で単一組に敏感な時間差を記録。

- Exp201: Issue #4、Exp200 の局所実装を再利用。外部検索なし。2条件の時間差区間ともゼロを含む。

- Exp200: [Issue #4](https://github.com/lagmajin/nuclear-transport-research/issues/4) と Exp199 のローカル実装・生データを使用。外部文献検索なし。推定総時間の優位は確認できず。

Exp074–084 は既存コードと内部の反復データを使用した。外部資料の検索・取得は行っていない。層別配分の式と計時条件は各実験の README に記録した。

Exp085–088 も内部の実験データを使用した。外部検索は行っていない。

Exp089–092 は内部の反復実験。外部検索は行っていない。

Exp093–096 は内部の反復実験。外部検索は行っていない。

Exp097–098 は内部の数値検証。外部検索は行っていない。

Exp099–104 のモデルと数値検証は各 README に記録した。外部検索は行っていない。

Exp105–108 のモデルと数値検証は各 README に記録した。外部検索は行っていない。

Exp109–112 のモデルと数値検証は各 README に記録した。外部検索は行っていない。

Exp113–116 のモデルと数値検証は各 README に記録した。Exp115 の経験的 Bernstein 上界の出典は Maurer と Pontil, [2009](https://arxiv.org/abs/0907.3740)。

Exp117–120 の数値検証は各 README に記録した。

Exp121–124 の数値検証は各 README に記録した。

- **Exp165 (2026-12-24)**: 2D (8x8) で領域別 κ 閉形式随伴（分散関係 `cosh κ=2/s-1`）による計算省略を検証 (H=50k)。全6手法が `|z|≤1.98` で参照 T=0.024451 と整合し不偏 (B)。DirBias-exact がゼロ分散 (SE~0, FOM~1.53e18, setup 14.2us)。**DirBias-exp-adaptive が FOM 11.40M で fixed κ=0.5 (3.81M) の 3.0 倍**、IC (333,600) の 34 倍、Analog (167,457) の 68 倍。coll/root 19.65 → 14.59 に減少。SE 9.2e-5 → 6.3e-5。DirBias-linear は FOM 382,769 で IC と同程度 (悪い随伴は単純窓より効率が悪い、6回目の確認)。**領域別 κ（分散関係）が fixed κ の 3 倍の改善を示し、計算省略の有望な方向を実証**。新規引用の追加なし（検索 502 継続）。

Exp125–152 の数値検証は各 README に記録した。

- `web_search` が反復して **`502 upstream error: Failed to perform web search. Please try again later.`** を返した。
  - 失敗クエリ例: 初回6件並列（CADIS/FW-CADIS/ADRRS/DSA/残差/暗黙的捕獲）の全件、DSA・残差・暗黙的捕獲の3件並列、global-VR/FW-CADIS-in-rendering と DSA の2件並列。単発リトライでも DSA・残差・暗黙的捕獲・global-VR は 502 だった。
  - 成功したクエリ: CADIS 単独、FW-CADIS、ADRRS、"residual ratio tracking Novak ..."（jannovak.info とコース資料を返した）。並列バーストで顕著だが単発でも失敗があり、クエリ内容ではなく検索バックエンド側の障害/レート制限と判断した。
- `web_fetch` の arxiv.org HTML 検索（`arxiv.org/search/?query=...`）3件は **`504 upstream error: Request timed out fetching the URL`**。回避策として arXiv Export API（`export.arxiv.org/api/query`）を使用し 200 を確認。ただし引用符なしの AND 検索は語が全文マッチしてノイズが多く（残差トラッキングは無関係な信号処理論文が上位）、有用な一次ヒットは [R13] のみだった。
- `web_fetch` の ORNL 遮蔽ページは **`521`**（Cloudflare/オリジン側の到達不能）。回避策として、CADIS/FW-CADIS/Denovo/ORNL レビューの書誌と FW-CADIS 機構を全文 PDF（hrcak, 200）で確認した。
- 一次ページ取得に成功したもの: ADRRS（cgg.mff.cuni.cz, 200）、Jan Novák 出版リスト（jannovak.info, 200）、hrcak 全文 PDF（200）、arXiv API（200）。
- **2026-12-23 追加リトライ**: DSA/Adams–Larsen exact-title クエリと FW-CADIS の global VR-in-rendering 新規性クエリの `web_search` が再び `502 upstream error` で失敗。[P1] と [P4] は継続阻塞。Exp002 は一次 URL 未取得の DSA/FW-CADIS 新規性主張には依存せず、CADIS/FW-CADIS/ADRRS の既確認書誌 [R1][R2][R3][R6][R8] に基づく再現・厳密性検証として実施した。
- **Exp003 (2026-12-23)**: WW-FW（raw `T/Φ` 重要度、狭帯域）は不偏だが runaway 分割で FOM が analog 以下 → **D 判定**。FW-CADIS の CG 転用は重要度の正則化/平滑化・source biasing・多検出器均一相対誤差を含む再設計が必要。[P4] の related-work 確認も依然阻塞。
- **Exp005 (2026-12-23)**: 多検出器（右/左脱出）で WW-CADIS-right が最良の均一化（unif=1.08）を示し、WW-CADIS-left は右検出器を餓死（meanR≈0, z=inf）→ 単一検出器重要度の多検出器での D。WW-FW-smooth（随伴 with source 1/Φ）は unbiased・well-behaved（coll 16, us 0.20, overflow 0）だが unif 2.06 / FOM_R 240k で CADIS-right に及ばず。**FW-CADIS の大域的優位性は 1D 2検出器では示されず**; 2D 多検出器・遮蔽が必要。新規引用の追加なし（検索 502 継続）。
- **Exp006 (2026-12-23)**: 分布源(ノード1-5)で CADIS 源バイアス + 方向バイアス + WW の組合せを検証。全6手法が `|z|<1.3` で参照 T_src=0.001000 と整合し不偏を確認。SourceBias+DirBias が最高 FOM 2.41e8 (SE~2.4e-7)。SourceBias-exact 単独は FOM 44.6k と IC (50.4k) よりやや悪い → 源バイアス単独はこのモデルで弱い。SourceBias-approx は不偏 (z=1.06) だが FOM 48.6k。方向バイアスが主役、源バイアスは組合せで相乗効果。新規引用の追加なし（検索 502 継続）。
- **Exp007 (2026-12-23)**: 2D 格子 (8x8) で随伴駆動 4 方向バイアスが **ゼロ分散**を達成 (SE=0, 全サンプル=T_ref=0.024451)。窓は不活性 (RR/分割カウント 0)。Analog (z=0.89, FOM 152k)、IC (z=0.17, 276k)、WW-2D (z=0.44, 555k) は通常の確率的挙動。**ゼロ分散は厳密随伴 + クリップなし (q=0 で零重要度方向を決して選ばない) の条件で成立**。Exp004 1D の SE~2e-7 はクリップ `[0.05,0.95]` のため。近似随伴ではゼロ分散は成立しない (Exp004-approx FOM 102k)。ADRRS [R6] の「ゼロ分散ランダムウォーク理論との関連」を自前ハーネスで数値確認。新規引用の追加なし（検索 502 継続）。
- **Exp008 (2026-12-23)**: 1D でクリップなし随伴駆動方向バイアスが SE~5e-12 で実質ゼロ分散を達成 (z≈-0.0004, FOM~4.38e17)。クリップ [0.05,0.95] は ~2e-7 の分散を reintroduce (exact-clipped FOM 2.02e8)。近似随伴はクリップの有無にかかわらず SE~6e-6 (FOM ~1.08e5) で 27 倍悪い。**ゼロ分散の条件（厳密随伴 + クリップなし）とクリップ/近似随伴のトレードオフを 1D で定量化**。新規引用の追加なし（検索 502 継続）。
- **Exp009 (2026-12-23)**: 2D 分布源 (x=1, y=3..6) で源バイアス + 随伴駆動方向バイアスの組合せが **ゼロ分散**を達成 (SE≈0, 全サンプル=T_src=0.001674, z≈-0.0001, FOM~2.79e18)。SourceBias+DirBias+WW もゼロ分散 (窓不活性)。DirBias 単独は SE~1e-6 (FOM 2.19e8) で非ゼロ。Analog (z=-1.38)、IC (z=-0.41)、SourceBias (z=-0.88) は通常の確率的挙動。**源バイアス (w0=T_src/T_i) + 方向バイアス (スコア T_i) の組合せが T_src にテレスコープし、完全なゼロ分散ランダムウォーク（源+遷移）を実現**。ADRRS [R6] のゼロ分散ランダムウォーク理論の完全版（源バイアス込み）を自前ハーネスで数値確認。新規引用の追加なし（検索 502 継続）。
- **Exp010 (2026-12-23)**: 2D (8x8) で厳密/近似随伴 × クリップ/非クリップの 4 組合せを比較 (H=50k)。exact adjoint（クリップ有無）は SE≈0 でゼロ分散。approx adjoint（クリップ有無）は SE~2.15e-4 で不偏だが非ゼロ。**2D ではクリップが発動しない**（exact-clipped = exact-unclipped が同一結果）— 1D ではクリップがゼロ分散を壊した（Exp008）のと対照的。approx adjoint は WW-2D (FOM 555k) より悪い (FOM 310k)。**悪い随伴は単純な窓より効率が悪い場合がある**（Exp004/008 と同じ教訓）。次元依存性: 1D ではクリップがゼロ分散を壊すが、2D では複数の正の隣接重要度が q を希釈するためクリップが発動しない。新規引用の追加なし（検索 502 継続）。
- **Exp011 (2026-12-23)**: 2D 深部分布源 (x=1, y=3..6, a=0.30) で源バイアス + 随伴駆動方向バイアスの組合せが **ゼロ分散**を達成 (SE≈0, 全サンプル=T_src=0.000655, z≈-0.00005, FOM~2.14e18)。高吸収源領域でも完全ゼロ分散が頑健。SourceBias+DirBias+WW もゼロ分散 (窓不活性)。DirBias 単独は SE~0 (非ゼロ、z=-0.60) で source node 変動が残る。Analog (z=0.04)、IC (z=-0.88)、SourceBias (z=-0.65) は通常の確率的挙動。**完全なゼロ分散ランダムウォーク（源+遷移）には源バイアスと遷移バイアスの両方が必要**。SourceBias 単独は IC よりやや悪い (FOM 26.5k vs 30.7k)。新規引用の追加なし（検索 502 継続）。
- **Exp166 (2026-12-24)**: 2D 深部分布源 (x=1, y=3..6, a=0.30, T_src=0.000655) で source biasing + direction biasing の閉形式近似随伴 tradeoff を検証 (H=50k)。全5手法が `|z|≤1.98` で参照解と整合し不偏 (B)。SourceBias+DirBias-exact がゼロ分散 (SE~0, FOM~2.57e18, setup 14.8us)。**SourceBias+DirBias-exp (fixed κ=0.5) は FOM 32.9k と IC (38.6k) より悪い** → fixed κ=0.5 は深部条件で IC より効率が低い (D-ish)。SourceBias+DirBias-linear は FOM 307.6k で IC より良く exp より良い。**深部条件では importance の形状が exp(κ=0.5) と異なり、linear の方が exp より良い場合がある** (7回目の確認: 悪い随伴は単純窓より効率が悪い場合がある)。adaptive κ (per-region dispersion relation) を深部条件で検証する必要がある。新規引用の追加なし（検索 502 継続）。
- **Exp012 (2026-12-23)**: 閉形式近似随伴（指数減衰 `exp(-0.5(L+1-i))`、線形 `i/(L+1)`）による方向バイアスの計算省略トレードオフを 1D で検証 (H=200k)。全6手法が `|z|≤1.37` で参照 T=0.000903 と整合し不偏を確認。DirBias-exact がゼロ分散 (SE~0, FOM~4.34e17, setup 0.8us)。DirBias-exp-decay は SE 2e-6, FOM 4.31M（DirBias-const 2.46M の 1.75 倍、DirBias-linear 102k の 42 倍）。DirBias-linear は定数 q より悪い (FOM 102k < 2.46M)。**悪い随伴は単純なヒューリスティックより効率が悪い場合がある**（Exp004/008/010 と同じ教訓）。setup コストは 1D では negligible (0.8us)。2D/3D では exact solve が高コストで cheap approximations が total cost で勝つ可能性。新規引用の追加なし（検索 502 継続）。
- **Exp014 (2026-12-23)**: 2D (8x8, Exp010 と同一格子) で閉形式近似随伴の setup コスト込みトレードオフを検証 (H=50k)。全6手法が `|z|≤1.38` で T_ref=0.024451 と整合し不偏。exact はゼロ分散 (SE≈0, FOM 1.41e18, setup 41.2us)。cheap では exp-decay FOM 3.80M が最高、const-3to1 3.14M が肉薄 (1D の 1.75 倍差→2D 1.21 倍)、linear 0.341M は const より悪い。**setup は H=50k で 0.000824 us/root に償却され FOM(incl setup) は -0.34% のみ → setup-cost-matters 仮説は 8×8 では棄却（負の結果）**。共有4手法の mean/SE/z/coll は Exp010 の生データと6桁一致（再現性確認）。`web_search` リトライも 502 継続。新規引用の追加なし。
- **Exp015 (2026-12-23)**: 2D 層状媒質 (8x8, Exp014 と同一格子) で局所分散関係 `cosh k = 2/s - 1` による κ 選択を検証 (H=50k, 全8手法 `|z|≤1.38` 不偏)。分散 κ_mid=0.6549 の exp-kMid が FOM 14.17M で最高 — ad-hoc κ=0.5 (4.89M) の **2.90 倍**、const-3to1 (3.88M) の **3.65 倍** (Exp014 の 1.21 倍から回復)、linear 434k の 32.6 倍。**層別適応 κ(y) は FOM 12.80M で exp-kMid より 9.7% 悪く負の結果**（界面比予測 0.215 vs 真値 0.564 の過大評価; 薄層で横混合が平滑化）。真の実効 κ (T 診断) ~0.73–0.77 は分散 κ 0.655 より急で、横モード分離による閉形式補正が次の課題。共有6手法は Exp014 と6桁一致。`web_search` 502 継続、新規引用の追加なし。
- **Exp016 (2026-12-23)**: 2D 層状媒質 (8x8) で分離スペクトル解法と主モード閉形式随伴を検証 (H=50k)。輸送式を 4/s(y) 倍して 8x8 横固有問題 `M_y phi = lam phi` に分離。**T_sep は密解と max|diff|=2.609e-15 で一致 (A 厳密同値)**、λ_0=2.655515→κ_eff=0.789013、φ_0 は中層ピーク、b_0=2.488795。主モード場 Imode(source)=0.025179 (T_ref 比 +2.98%)。全9手法 `|z|≤2.04` 不偏 (B)、exact はゼロ分散。**exp-mode (K=1 主モード) が FOM 24.37M で最高 — exp-kEff (21.24M) の 1.15 倍、exp-kMid (13.89M) の 1.75 倍、const (3.97M) の 6.14 倍、linear (0.426M) の 57.2 倍、Analog の 131.1 倍**。setup 実測は密 11.788us vs 分離 11.743us (100回平均) で同等（フロップは少ないが 8x8 では実装オーバーヘッド支配、負の結果）。共有7手法は Exp015 と6桁一致。`web_search` 502 継続、新規引用の追加なし。
- **Exp017 (2026-12-23)**: 分離スペクトル基底の K モード打ち切り随伴を検証 (H=50k)。横固有モード（λ,κ,b）: λ_0=2.6555... 反対称モード m=2,4,6,8 は b=<φ,1>=0。打ち切り精度 `max|T_K-T_dense|` は K=1:0.192, K=3:0.0601, K=5:0.0121, **K=7:2.609e-15 (厳密)**。全11手法 `|z|≤2.04` 不偏 (B)。**FOM は K=1:14.52M → K=3:230.7M (15.9倍) → K=5:6.26B (K3 の27.2倍, exp-kMid の577倍, const の1961倍) → K=7/K=8:ゼロ分散 (SE 0, FOM~1.5-1.7e18)**。SE は K と共に 5.2e-5→1.3e-5→3e-6→0 と収束。共有7手法は Exp016 と6桁一致。`web_search` 502 継続、新規引用の追加なし。
- **Exp018 (2026-12-23)**: 分離スペクトル解法の setup scaling を 7 サイズ (N=64..1024) で測定。全サイズで `max|T_sep-T_dense| ≤ 8.88e-15` (A 厳密同値)。dense は漸近 ~N^3 (N=512→1024 で 7.07×)。分離は GX=8 固定で GY 増だと GY^3 固有分解の実装定数が重く (8,64) で speedup 0.45× (小 GX/大 GY は負の領域)。一方 GY=32 固定で GX 増だと speedup 0.71→3.90→14.33× (≈GX^2)、長細チャネル (64,8) で **54.53×**。固有問題は GX 非依存で再利用可能。実装最適化 (三対角 QL/sinh 漸化式) で crossover 移動は未検証。`web_search` 502 継続、新規引用の追加なし。
- **Exp019 (2026-12-23)**: 近似/摂動横固有基底での K モード随伴のロバスト性を検証 (H=50k, MC は真モデル上)。近似 s~: homog(s=0.9), a±0.05。κ_eff は真 0.789 に対し homog 0.735 / a+0.05 0.928 / a−0.05 0.633。**場の誤差は K=7 でもモデル誤差の床 (homog 0.0835, a+0.05 0.0681, a−0.05 0.0922) に飽和**。全12手法 `|z|≤1.57` 不偏 (B)。FOM: true-K5 8.84B に対し homog-K1 76.1M / homog-K5 53.3M / homog-K7 55.2M / a+0.05-K5 40.9M / a−0.05-K5 28.4M — 真基底の 1/166〜1/311 に劣化するが **exp-kMid (11.64M) の 2.4–6.5 倍、const (3.33M) の 8.5–22.9 倍**。誤基底では K 増で改善せず（モデル誤差支配）、homog-K1 は真-K1 より低分散 (SE 2.7e-5 vs 5.2e-5) で低モード分散は非単調。共有7手法は Exp017 と6桁一致。`web_search` 502 継続、新規引用の追加なし。
- **Exp020 (2026-12-23)**: 非分離媒質 (8x8, 層状 a(y) + x=5 バリア +0.15; T_ref=0.016034) で分離サロゲート K モード場を検証 (H=50k)。フィールド誤差は K=7 でもモデル誤差の床 (yavg 0.0261, layer-K5 0.0183, exp-kMid 0.2237) に飽和。全11手法 `|z|≤1.49` 不偏 (B)、exact は SE=0 完全ゼロ分散 (FOM=inf)。**yavg-K5 FOM 73.0M が最高 — exp-kMid (7.27M) の 10.0 倍、const (3.07M) の 23.8 倍、linear の 326 倍**。yavg-K7 71.5M (飽和)、layer-K5 48.8M の 1.50 倍 (x 平均がバリア減衰を部分的に取り込む; max 場誤差は layer の方が小さいが FOM は非単調)。SE=0 で FOM=0 と表示するバグを修正 (FOM=inf)。`web_search` 502 継続、新規引用の追加なし。
- **Exp021 (2026-12-23)**: 2D 分布源 (x=1,y=3..6 一様 P=1/4, T_src=0.001674) + 分離 K モード場 + closed-form 源バイアスを検証 (H=50k)。源領域平均 avg_src(I_K)/T_src は K1 1.003 / K3 1.0001 / K5 0.999996 / K7 1.0、exp-kMid 3.17。全9手法 `|z|≤1.97` 不偏 (B)。SourceBias-K7 単独 FOM 75k ≈ IC 81k (弱い)。DirBias-K5 単独 210.7M。**SB+DB は K1 7.13M → K3 176.8M → K5 4.877B (SE<5e-7, DirBias-K5 の 23.1倍, expMid の1907倍) → K7 ゼロ分散 (SE~0, z=-0.000115, FOM 3.03e18)**。w0×T_i=T_src のテレスコープを 2D 分布源で数値確認。`web_search` 502 継続、新規引用の追加なし。
- **Exp022 (2026-12-23)**: 分布源 (x=1,y=3..6) + 非分離媒質 (層状 a(y)+x=5 バリア, T_src=0.001096) でサロゲート源/方向バイアスを検証 (H=50k)。場の誤差はモデル誤差の床 (yavg-K7 0.0261, layer-K5 0.0183, exp-kMid 0.2237) に飽和。全11手法 `|z|≤1.92` 不偏 (B)、SB+DB-exact は SE~0 (z=-0.000174, FOM 1.735e18) でゼロ分散確認。**SB+DB-yavg-K5 40.9M / K7 41.9M が最高 — expMid (1.91M) の 21.4–21.9 倍、IC の 646 倍、Analog の 4,280 倍**。yavg-K5 は layer-K5 (30.6M) の 1.34 倍。非分離・モデル誤差支配では源バイアスの追加寄与は 1.21 倍に留まる (Exp021 の分離厳密では 23 倍)。SourceBias 単独 64.9k ≈ IC 63.4k。`web_search` 502 継続、新規引用の追加なし。
- **Exp023 (2026-12-23)**: 3D 層状 (8x8x8) へ分離スペクトルを拡張（6/s(y) で M_y T = T(x±1)+T(z±1)、y-eigen × z-sine 二重モード）。**T_sep は密 512 解と max|diff|=1.221e-15 (A 厳密同値)**、T_ref=0.011411、min σ=3.024>2 で全双曲、活性モード 16。非負性 min(I_K)=2.7e-5..3.1e-5>0 (K=1..16)、支持条件成立。全8手法 `|z|≤1.82` 不偏 (B)。打ち切り誤差 K1 0.190 / K4 0.0822 / K8 0.0329 / K16 1.22e-15。**FOM: K1 5.04M → K4 64.4M → K8 1.53B → K16 ゼロ分散 (FOM=inf)**。K8 は IC の 13,632 倍、Analog の 23,625 倍。`web_search` 502 継続、新規引用の追加なし。
- **Exp024 (2026-12-23)**: 3D 層状をパラメータ化し大規模化・必要モード数・setup scaling・非負性/支持条件を検証。Part A: 密 3D は N=512 で 2.78ms、N=4096 で 1.90s、分離は全サイズ 15–113us → **speedup 175×〜54,210×**、max|diff|≤3.392e-14 (A)。Part B: K(err<1e-2)/active≈0.64–0.69、K(err<1e-3)/active≈0.89–0.94 → **必要 K は活性モード数 (∝GY·GZ) にほぼ比例**、min(I)>0。Part C (16×8×8): min=1.115e-8>0, nonpos=0, support OK、MC H=20k 全 |z|≤1.34、exact/Kall ゼロ分散、Kmc FOM 1.086e9 (IC の ~132,600 倍)。`web_search` 502 継続、新規引用の追加なし。
- **Exp025 (2026-12-23)**: 非分離バリアの強度・本数を掃引 (7 ケース × 9 手法, H=50k)。モデル誤差の床 floor=max|yavgK7−T| は single b=0.05..0.20 で 8.92e-3→1.76e-2→2.61e-2→3.44e-2 (ほぼ b に線形, 傾き~0.17)、double 0.10/0.15 で 2.75e-2/3.67e-2。**FOM(yavgK7) は floor の2乗に逆比例** (4.44e8→4.07e7)。yavgK7 は expMid の 8.1–59.6 倍、const の 13–143 倍、yavgK5 は layerK5 の 1.36–2.21 倍。非分離では K5≈K7 (モデル誤差支配)。全63テスト |z|≤2.94 不偏 (B)、exact ゼロ分散。`web_search` 502 継続、新規引用の追加なし。
- **Exp026 (2026-12-23)**: 動的ドリフト層状媒質 (a_t=aLayer+d·t, d=0.010/0.025, t=0..8) で前フレーム基底再利用を検証 (H=50k)。setup: 再計算 9.582us vs 再利用 2.648us (3.62×, 6.93us/frame 節約)。floor(reuseK7) は線形増加 (d=0.010: 1.5e-2@t1→0.102@t8; d=0.025: 3.6e-2→0.208)。FOM(reuseK5) は再計算比 t=1 で ~1/10〜1/52、t=8 で 2.2e-3〜3.5e-4 に劣化。基底寿命 reuseK5>expMid/const は全9フレームだが floor<0.05 は 4/2 フレーム。全162テスト |z|≤3 (ALL OK)。2D 8×8 では再計算 9.6us が微小なので毎フレーム再計算が優位、再利用は 3D/大規模・低レイテンシ場合の手段と定量化。`web_search` 502 継続、新規引用の追加なし。
- **Exp027 (2026-12-23)**: 非分離バリア媒質 (single/double b=0.15) で I0=yavg-K5 の残差 R0=(I−K)I0−b を Haar ウェーブレット圧縮 + Jacobi 残差補正で低減。残差は圧縮可能 (CaseA k90=16/k99=33 of 64; CaseB k90=8/k99=28)。full-16 で場誤差 3.1e-2→2.2e-4、FOM は yavgK5 の 524 倍/208 倍、expMid の 6239/2018 倍。wave4-k99 は full-4 に匹敵。**支持条件の実証: CaseB wave1-k90 場は 8 ノード負 → 0 クランプ (naive) は正ペイオフ方向 q=0 で支持条件違反 → z=-8.48 (H=500k) のバイアス (C)**。正の floor (0.1% max) で z=-0.372 と不偏回復（ただし分散増、FOM 6.2e6）。k99 は負値なしで FOM 6.8e7。floor 以外は |z|≤2.42、意図した naive のみ FAILED。`web_search` 502 継続、新規引用の追加なし。
- **Exp028 (2026-12-23)**: 3 ケース (2D 層状 / 2D 非分離バリア / 3D 層状) で setup+MC の同一相対精度総実行時間を比較 (H=50k, rel=1e-2/1e-3/1e-4)。floor を非正値場のみに修正し exact/separable-exact は真のゼロ分散 (Hn=1)。2D 8×8 では exact/separable-exact が setup ~14–21us + 1 サンプル ≈ 1.4–2.2e-5s で全精度目標を支配 (Case1 rel1e-4: sep-K7 ~1.4e-5s vs expMid 10.6s; Case2: dense-exact ~2.2e-5s, residual-full16 3.9e-4s, wave4k99 0.245s, yavgK5 1.82s)。**3D 8×8×8 では分離 exact K16 が setup 15.4us + Hn=1 で全精度目標 1.6e-5s、dense-exact (setup 5.4ms) の ~340 倍速**。K8 0.001s@1e-3、K4 0.013s。近似が total time で勝つのは大規模非分離/低レイテンシ領域に限られると位置付け。全手法 |z|≤3 (ALL OK)。`web_search` 502 継続、新規引用の追加なし。
- **Exp029 (2026-12-23)**: 非分離バリア媒質 (single/double b=0.15) で Haar スケーリング Galerkin マルチグリッド V サイクル (8→4→2→1, ω=0.7, ν=2) による残差補正を Jacobi と比較 (H=50k)。**反復数では MG が 5–6 倍少ない** (err<1e-6: Jacobi 39/40 ステップ vs MG 6 サイクル; c=8 で err 8.9e-9)。**しかし 1 V サイクル = 11.6–13.0 Jacobi ステップ相当のため、実時間では Jacobi が 1.5–2.4 倍速い（閾値 1e-3..1e-6 すべてで負の結果）**。全補正場 nonpos=0 (floor 不要)、|z|≤2.86 (ALL OK)。FOM mg4 1.18e13/1.47e13、full32 4.65e13/9.05e12、exact=inf。最適化・大規模格子で逆転の余地。`web_search` 502 継続、新規引用の追加なし。
- **Exp030 (2026-12-23)**: 非負性・支持条件を保証する残差補正設計を 2 ケースで比較 (H=50k; naive/floor0.1% は H=500k)。**naive 0 クランプは非正値ノードがある CaseB で z=-8.25 のバイアス (C)、非正値のない CaseA では不偏 (z=-1.03)**。固定 floor は不偏 (|z|≤1.47) だが f 依存のトレードオフ (CaseA 0.1% 7.14e7→5% 3.06e6; CaseB 1% 1.42e7)。減衰 line search は安全だが CaseB で α=0.058 と効果喪失 (4.24e7≈yavgK5 3.81e7)。保守圧縮 kpos は安全だが CaseB FOM 3.56e7≈yavgK5 (誤差 1.39e-2 は良いが FOM 非単調)。**攻撃的 Haar 圧縮は正値制約下で正味利得小 (負の結果)、full16 が最良 (2.98e11/9.20e9)**。`web_search` 502 継続、新規引用の追加なし。
- **Exp031 (2026-12-23)**: 最適化 MG（事前確保・スパース 5 点 Galerkin・ν=1, ω=0.7）を 2D 非分離バリアの 8×8/16×16/32×32 で Jacobi と比較。V-cycle 比が 11.6–13.0 → **5.9–6.8 Jacobi-step に改善**。反復数は依然 MG 有利 (32×32 err<1e-6: Jacobi 66 vs MG 9)。**実時間: 8×8 は Jacobi 1.6× 速い (比 0.59–0.64)、16×16 ほぼ同等 (0.84–0.98)、32×32 はタイト許容 (1e-4/1e-6) で MG ~1.07–1.10× 速い**（実行間変動あり、ほぼ互角〜MG やや有利）。MG setup 14/93/1508us は単一フィールドでは未償却。**32×32 で MG(1e-4) 場が 384 ノード負値 → support FAIL**（正値修復必須）。16×16 MC 全 |z|≤1.0、MG(1e-4) FOM 1.127e10 (yavg の ~657 倍)、exact=inf。`web_search` 502 継続、新規引用の追加なし。
- **Exp032 (2026-12-23)**: 正値保持 MG 残差補正 (32×32) と setup 償却 (16×16/32×32)。**32×32 の MG 補正は c=2..8 の有用域全域で負値ノードあり** (c=4 np384, min -4.15e-7, support FAIL)、一方 **Jacobi(1e-4) は min 2.5e-13/np0 で正値**。正値修復: naive clamp0 は z=-4.74 の有意バイアス (CHECK FAILED, 支持条件違反の再確認)。固定 floor 0.1%/1% は不偏 (z 0.82/0.96) だが大ダイナミックレンジ (~12 桁) のため FOM 崩壊 (5.98e3/6.22e2; yavg 7.62e6)。damped は α=0.00305 で利得なし (FOM 6.13e6≈yavg)。cpos(c=1) は err 1.50e-3 と改善するも FOM 3.37e5 で yavg より悪い。**Jacobi(1e-4) が最良の正値実用場 (FOM 5.016e8, z=1.31, yavg の 66 倍)**、exact=inf。setup 償却: 32×32 の crossover K は V-cycle 比 7.26 の実行で 1e-4: 319 / 1e-6: 466、比 5.93 の別実行では 58/29 (タイミング変動大、決定論反復は安定)。16×16 は比 6.10 で crossover -1。`web_search` 502 継続、新規引用の追加なし。
- **Exp033 (2026-12-23)**: GitHub Issue #1 の提案（遷移確率混合 q=(1−η)qg+ηq0、q0=1/4、重み分母は実際の q）を 32×32 非分離バリアの MG(1e-4) 場（負値384点）に適用。S=5 seeds×H=20k=100k。**制御（exact T への mixture 全 η、Jacobi 正値場への mixture η=0.001）は全 |z|≤0.94 で不偏を確認（実装は正しい）**。支持条件は min q=η/4 で OK。**しかし MG 場への mixture は η=0.001 で z=-9.808、η=0.01 で z=-3.697 と pooled |z|≤3 に失敗**（heavy-tail/有限サンプル; 支持回復遷移の重み ~1/η）。η=0.05 は pooled z=-1.995 だが per-seed [-4.301,0.419]、FOM 2.98e6 で yavg 7.79e6 より悪化。MG-naive z=-9.136 FAILED。Jacobi(1e-4) が最良正値場（FOM 1.19e9, z=0.800, T(1e-4)=8.45e4µs）、exact はゼロ分散 (T 1.87e4µs, setup dense 18.68ms)。setup 償却 crossover K（measured setup 1146.6µs / 1508µs）: 1e-4 43.7/57.5、1e-6 21.7/28.6、1e-3 237/312 RHS。`web_search` 502 継続、新規引用の追加なし。
- **Exp035 (2026-12-23)**: Jacobi 残差補正の非負性・支持の代数的保証（L=I−K, K≥0, b≥0 ⇒ f^{m+1}=K f^m+b は f^0>0 から常に厳密正）と正値場の高精度化 (32×32, S=5×20k=100k, 番号は PR #3 が Exp034 を使用のため Exp035)。m=0..300 の全反復で np=0, min 2.107e-13。閾値 m(1e-3)=13, m(1e-4)=30, m(1e-6)=66, m(1e-10)=139, m=256 err 5.55e-16。全手法 |z|≤3 (ALL OK)。FOM: yavg 8.40e6, J(1e-4) 1.24e9, J(1e-6) 4.52e10, J(1e-10) 1.04e17 (SE 7.60e-14), J(256) 3.85e28, exact inf (zero-var)。経路重み max は yavg 1.61e-5 → J(1e-4) 1.02e-5 → J(1e-6) 8.86e-6 → J(1e-10) 8.092e-6。前処理込み T（basis 含む; setup yavg 1019µs, J(1e-10) 1494µs, dense exact 14226µs）: rel 1e-2 は J(1e-4) 1.130e3µs、rel 1e-3 は J(1e-6) 1.267e3µs、rel 1e-4 は J(1e-10) 1.496e3µs (H_needed=1, dense exact より 9.5×、yavg より ~8e3× 速い)。`web_search` 502 継続、新規引用の追加なし。
- **Exp036 (2026-12-23)**: 零初期化 f^0=0 Jacobi 残差補正で yavg 基底構築を省略 (32×32, S=5×20k=100k + 高 H 500k)。f^m=Σ_{j<m}K^j b≥0、m_pos=32 で初の厳密正 (m=31 は nonpos=32, support minQ=0 FAIL)。閾値 zero m(1e-4)=54, m(1e-6)=91, m(1e-10)=165, m(1e-14)=239 (I0-start は 30/66/139/213)。setup: zero m=165 704.9µs vs I0 m=139 1338.9µs (basis 745µs を省略し ~634µs 削減、全閾値でほぼ一定)。MC 100k: J-zero(1e-10) FOM 7.35e16 (SE 9.15e-14), zero(1e-6) 1.01e10, zero(1e-14) 1.51e24。**zero(1e-4) のみ 100k で z=+3.181 と |z|≤3 を外したが、高 H 500k (fresh seeds) で z=-1.076 (max weight 2.36e-4) と不偏を確認**（重い重み裾の有限サンプル揺らぎ）。T(rel 1e-2/1e-3): zero(1e-6) 389.9/488.8µs、T(rel 1e-4): zero(1e-10) 705.9µs (H_needed=1; I0-start 1.50e3µs の ~2.1×、dense exact 1.022e4µs の ~14.5× 速い)。`web_search` 502 継続、新規引用の追加なし。
- **Exp037 (2026-12-23)**: 零初期化 Jacobi の 64×64 スケーリング (N=4096, S=5×20k=100k)。T_ref=2.463135e-10, Jacobi step=10.906µs, dense setup=469915.5µs(~470ms)。m_pos=64 (min 1.499e-45); raw m(1e-4)=56 < m_pos は support FAIL → admissible m=64 (err 3.487e-5, minQ 8.55e-7) を使用。m(1e-6)=95, m(1e-10)=176, m(1e-14)=258。setup dense/zero: 1e-4 673×, 1e-6 454×, 1e-10 245×, 1e-14 167×。MC: zero(m=176,1e-10) FOM 1.319e11 z0.955, zero(m=258) 3.382e17 z1.136, exact inf; 全方向バイアス系 |z|≤1.14 OK。**ImplicitCapture は H=100k で z=-3.910 (per-seed [-25.583,-0.359], top0.1% share 0.9946, H_needed(1e-4)=3.06e12) と検証失敗**（重い重み裾の有限サンプル; B の未収束）。T(rel 1e-4): zero(m=176) 2678µs vs dense exact 469916µs (**175× 高速**; 32×32 の 14.5× から優位拡大); T(rel 1e-2) 1922µs (244×)。32→64 で m(1e-10) 165→176 (+7%)、m_pos 32→64 (2×)。`web_search` 502 継続、新規引用の追加なし。
- **Exp038 (2026-12-23)**: 3D 非分離媒質 16×16×16 (N=4096) での零初期化 Jacobi 残差補正 vs dense exact (S=5×20k=100k)。T_ref=3.623608e-04, Jacobi step=13.471µs, dense setup=1622630.7µs (~1.62s)。m_pos=16 (min 8.107e-15; m=15 support FAIL)。thresholds m(1e-4)=49, m(1e-6)=79, m(1e-10)=140, m(1e-14)=205。setup dense/zero: 1e-4 2458×, 1e-6 1525×, 1e-10 860×, 1e-14 588×。MC: 全手法 |z|≤3 (ALL OK); IC z-0.931 FOM5.02e3 (3D では 100k で収束); zero(m49) FOM7.17e8; zero(m79) 1.13e12; zero(m140) 1.45e19; zero(m205) 8.02e26; exact inf。T: rel1e-2 zero(m49) 674.4µs 最良; rel1e-3/1e-4 zero(m79) 1065/1154µs 最良 (H_needed=111) → dense exact 1.623e6µs より **1406× 高速**（zero(m140) 1887µs でも 860×）。2D 64×64 の 175× から 3D で優位拡大。`web_search` 502 継続、新規引用の追加なし。
- **Exp039 (2026-12-23)**: GitHub Issue #2 の初版: 残差指標と MC 分散の相関 (32×32, 3 バリア配置 × 9 場, S=5×10k=50k/場)。指標 m1=max|r|/T_ref, m2=max|r_i|/max(|f_i|,δ=1e-9), m3=Σv_i|r_i|/(v.b), m3s=|Σv_i r_i|/(v.b)。v は L^T v=e_src で求解、v.b=T_ref を確認 (diff ≤3.4e-21)。全 27 場 support OK、MC pooled |z|≤3 (ALL OK)。相関: 配置内で m1/m3/m3s Spearman 1.000 (A/B/C), m2 0.976/1.000/0.976; Pearson(log10) は m2 0.982–0.985, m1 0.973–0.980, m3 0.930–0.935。pooled n=24: m1 0.982/0.976, m2 0.962/0.983, m3 0.999/0.933, m3s 0.999/0.933。m3 と m3s は全場で数値的に一致（v 重み残差の符号がほぼ揃う）。δ=1e-9 固定は m2 の順位予測を飽和させ得る。v の dense 計算は T と同程度コストなので安価な代理が必要。上界の証明なし（経験的指標）。`web_search` 502 継続、新規引用の追加なし。
- **Exp040 (2026-12-23)**: 訪問頻度 v の Neumann 打ち切り近似 v_K=Σ_{j≤K}(K^T)^j e_src による残差指標（Issue #2 続き, 32×32 3 配置×9 場, S=5×10k=50k/場, ALL OK）。K=5,10 は source-右境界距離 16 未満で vK.b=0（正規化不能, 相関 0）。**K=20 で relErrV 8.5e-3, vK.b/T_ref 3.3–3.6e-4, コスト dense の 0.23–0.41%、m1K Spearman 1.000/Pearson 0.973–0.980, m3K Spearman 1.000/Pearson 0.924–0.930（exact v 0.930–0.935 とほぼ同等）**。K=40 relErr 5.5e-4, vK.b/T 0.24–0.28, cost 0.44–0.82%；K=80 で vK.b/T~0.97；K=160 で 1.000。pooled n=24: K=20 m1K 0.99/0.98, m3K 1.00/0.93。O(N) の K^T 適用 ~2.0–2.5µs で dense solve ~14–18ms の ~0.3% コスト → m3 の停止指標を実用計算可能（K≥source-境界距離が必要）。`web_search` 502 継続、新規引用の追加なし。
- **Exp041 (2026-12-23)**: 実モデルでの二次モーメント方程式照合 (Issue #2 残タスク, 32×32 3 配置×9 場, S=5×10k=50k/場, MC ALL OK)。`u=M2 u+rhs`, M2[i][j]=Σ_{d→j}(s_i/4)^2/q_d(i), rhs=(s_i/4)^2/q_exit; 有限分散 iff ρ(M2)<1。**zero(m=32) ρ=12.5, zero(m=49) ρ=1.20 で二次モーメント発散（真の分散無限）**（支持 minQ 6.7e-5/2.6e-2 >0、MC |z|≤3 でも有限分散は保証されない; PR #3 の警告を実モデルで実証）。zero(m=66) ρ=0.977 で sd_MC/sd_th=0.979–1.015、m=91 ρ≈0.902 ratio 0.981–0.996、m=139 0.889 ratio 0.96–1.00、exact var_theory ~3e-25。const/linear ρ≈0.80（有限分散だが重い裾で 50k var は理論値の 75–90%）。27 場中 21 有限・6 発散。max |sd_MC/sd_th−1|=0.225（重い裾依存）。`web_search` 502 継続、新規引用の追加なし。
- **Exp042 (2026-12-23)**: 64×64 零初期化 Jacobi 場の二次モーメント有限性検証 (config A x=40,b=0.15, 9 場, S=5×10k=50k/場)。ρ(M2): const 0.807, linear 0.807, **zero m=64 89.32, m=80 1.868, m=95 1.328, m=128 1.023 が発散（真の分散無限）**, **m=176 0.917 (sd_MC/sd_th 1.049)**, m=258 0.897 (1.188), exact 0.897 (var 2.4e-34)。Exp037 の最適 m=176 は有限分散で正当、低 m (64–128) の FOM は有限サンプル値。const(1) は理論分散有限 (ρ=0.807) だが MC 50k が z=-16.524 FAILED・sd 比 0.0202（重い裾で 50k が 2% しか捉えない）、linear 比 0.283 (z OK)。`web_search` 502 継続、新規引用の追加なし。
- **Exp043 (2026-12-23)**: 3D 16×16×16 零初期化 Jacobi 場の二次モーメント有限性検証 (barrier x=10,b=0.15, 9 場, S=5×10k=50k/場, MC ALL OK)。**全 9 場が ρ(M2)<1（発散 0）**: const 0.778, linear 0.779, zero m=49 0.8924, m=60 0.8760, **m=79 0.8702 (sd_MC/sd_th 0.954)**, m=100 0.8695 (0.924), m=140 0.8695 (0.842), m=205/exact 0.8695。Exp038 の最適 m=79 は有限分散で正当（2D 64×64 の m=95 発散と対照的、方向数/次元で ρ 境界が変化）。ただし超高精度 m=205/exact は `var=u_src−T_ref²` の桁落ち床 ~1.5e-21 (sd ~3.9e-11) が支配し理論 sd 比較不能（exact 真の分散 0、MC zero-var）。const/linear は 3D では比 1.062/0.993 と良好。`web_search` 502 継続、新規引用の追加なし。

- Exp034 の数学検算は二択過程の幾何級数を用いた。関連研究の DOI は下記 ADRRS を参照。

## E. 今回確認した URL まとめ

- <https://hrcak.srce.hr/en/file/293970> （CADIS/FW-CADIS/Denovo/ORNL の二次だが全文・参考文献）
- <https://www.ornl.gov/scale/scale/radiation-shielding> （検索スニペット確認のみ、fetch 521）
- <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>
- <https://doi.org/10.1145/2897824.2925912>
- <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/2016-vorba-adrrs-paper.pdf>
- <https://jannovak.info/publications/RRTracking/index.html>
- <https://jannovak.info/publications/RRTracking/RRTracking.pdf>
- <https://jannovak.info/publications/PathGuide/index.html>
- <https://jannovak.info/publications/VolumeSTAR/index.html>
- <https://jannovak.info/publications/ZeroVarTrans/index.html>
- <https://jannovak.info/publications/URM/index.html>
- <https://jannovak.info/publications/SDTracking/index.html>
- <https://jannovak.info/>
- <https://arxiv.org/abs/2301.03882>

## Exp074–075 計時訂正

場の生成費用は両方式に共通である。旧結果の7–190倍という比較と1,579回、7,855回という償却回数を撤回した。M2 と rho は rho 判定の追加費用として計上する。単一計時からの外挿には測定の揺らぎがある。
