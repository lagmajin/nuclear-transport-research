# Exp175 統合分析 — 窓 RR/分割の総費用効率・計時・親 seed 頑健性（Exp153–174）

- 日付: 2026-12-24
- 分類: **C 区分（既存実測の統合・傾向分析）**。新規 MC・新規証明・新規 C++ ターゲットはなし。Exp153–174 の生データ・README・コミットメッセージ・Issue #4 報告を統合する。窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、各 FOM/chrono/親 seed は実測。
- 主な統合範囲: Exp163（H=10k chrono）、Exp168（H=40k）、Exp169（H=100k）、Exp170（H=1M）、Exp171（窓 beta=2.0 分割強化）、Exp172（窓 alpha=0.2 RR 強化）、Exp173（親 seed CI 基盤 base20261223）、Exp174（第2 seedBase=20261224 反復）。背景制御 Exp153–162,159。

---

## 1. 問い（Issue #4）

ρ 証明・mCert は有限性ゲートとして源/b/H に依存せずほぼ同一だが、窓 RR/分割の総費用価値（var×cost・gain/regret）は MC の裾の重さ・媒質・源・H・窓パラメータ・RNG base でどう変わるか。Exp153–174 の制御スイープ・計時・親 seed 反復を1つの表に統合し、「ρ 証明は効率予測器でない」ことと、pooled 微差に親 seed/base 変動が乗る注意を総合する。

## 2. H 計時・gain 収束（chrono ハーネス Exp163/168/169/170、3D 16³ xyz 周期・中心源・b=0.15・窓 [0.1,4]・S=5）

| H | Exp | gain vs never | vc never/win | cost never/win | setup ms | MC an/win ms | us/root an/win | setup/MC an/win | maxW/T an/win |
|---|---|---|---|---|---|---|---|---|---|
| 10k | 163 | 1.983 | 3.2/1.6e-5 | 27.4/33.1 | 26.4 | 81.3/102.0 | 1.625/2.039 | 32%/26% | 152.8/14.2 |
| 40k | 168 | 1.490 | 2.4/1.6e-5 | 27.4/33.2 | 25.1 | 262.3/367.5 | 1.311/1.838 | 9.6%/6.8% | 153.4/20.4 |
| 100k | 169 | 1.327 | 2.2/1.6e-5 | 27.4/33.2 | 25.7 | 727.8/996.1 | 1.456/1.992 | 3.5%/2.6% | 153.5/22.3 |
| 1M | 170 | 1.318 | 2.2/1.6e-5 | 27.4/33.2 | 22.6 | 6645/8870 | 1.329/1.774 | 0.34%/0.25% | 473.1/26.9 |

傾向:
- setup（場構築＋ρ 証明＋mCert Jacobi）は H によらず ~18–26ms の固定費。MC は H にほぼ比例し、setup/MC 比は 26–32%（H=10k）→ 0.3%（H=1M）へ単調低下。大 H では certScan/Jacobi 固定費は償却上無視でき、Exp074/075 の償却 K 議論は「裾が軽く窓 MC 追加が無駄な小 H・源 x=4 の場（Exp160 gain0.940）」に限定される、という Exp168/169 の対比を4点が支持。
- gain は 1.983→1.490→1.327→1.318 と H≥100k でプラトー。analog vc が 3.2→2.4→2.2→2.2e-5 と H で低下し H≥100k で頭打ち、window vc は全 H で 1.6e-5 に安定。小 H の gain 1.98 は analog 側の有限 H 分散過大（pooled される稀な重み・Welford 収束前）に由来し、十分大 H では窓の真の総費用改善は ~1.32 で安定すると読める。それでも重い裾の中心/周期場では窓が全 H で regret1.000・maxW を 14–27 に抑制し有利。
- analog maxW/T は H≤100k で ~153 だったが H=1M で 473.1 に跳ねた。履歴数が増えるほど稀な大重み（尾）が観測される極値統計で、Issue #2 の lognormal/有限 H 尾バイアス（Exp159 H=10M でも ~10–17% 過小）と接続する。window は H=1M でも maxW/T 26.9 に抑える。
- 窓の root あたり輸送 OH は全 H で +25–40%（us/root 1.09–1.63 analog / 1.77–2.40 window、wall 負荷・キャッシュで変動）。重い裾では vc 半減〜安定がこれを相殺するが、裾が軽い場（Exp155 b=0 gain0.994、Exp160 x=4 gain0.940）では OH が分散低減を上回り中立〜微負。

## 3. 窓パラメータ感度（H=100k・Exp169 ベース、runHistory L277–292 の RR/分割）

窓機構: `pred=w·W[next]/wRef`。`pred>beta`（既定4.0）で `nsplit=ceil(pred/beta)`（最大64）に分割、`pred<alpha`（既定0.1）で `ps=pred/alpha` の RR（U≥ps で打ち切り、生存 w/=ps 補正）。never は alpha=0 で機構ごとスキップ。

| 制御 | Exp | 変更 | window maxW/T | cost | vc | gain | us/root win | 結果 |
|---|---|---|---|---|---|---|---|---|
| 標準 | 169 | a0.1/b4.0 | 22.26 | 33.2 | 1.6e-5 | 1.327 | 1.992 | 基準 |
| 分割強化 | 171 | beta 4.0→2.0 | **10.95** | **55.6（+67%）** | 1.9e-5（悪化） | **1.129** | 2.395（+20%） | 過剰分割トレードオフ |
| RR 強化 | 172 | alpha 0.1→0.2 | 22.26 | 33.2 | 1.6e-5 | 1.327 | 1.625* | Exp169 と FOM 完全同一 |

*Exp172 の wall us/root は負荷ノイズで Exp169 と異なるが、決定論経路・cost・RNG 消費が同一なので計時差は意味を持たない。

- Exp171: 分割閾値を半分にすると予測どおり maxW は半減したが、`pred>2` で splitting が多発し粒子数・追跡 step が cost 33.2→55.6（+67%）、us/root 1.99→2.40 に増加。vc は 1.6→1.9e-5 にむしろ悪化し、var×cost gain は 1.327→1.129 に低下。**分割を強めれば maxW・分散が単調に良くなるわけではなく、過剰分割では追跡/RR-分割補正の cost が分散低減を上回る**窓パラメータ頑健性・効率上限の境界データ。
- Exp172: alpha を倍増しても MC 経路・全 FOM が Exp169 と完全一致。この中心源・重い裾の 3D 周期場・窓 [0.1,4]・H=100k・seed 20261223 では pred が RR 領域（<0.1/<0.2）に入る軽重み経路が稀か一度も RR 発火せず、**RR 機構が不活性（non-binding）**で、窓の分散制御は主に splitting が担うことを示唆。Exp171 の分割強化が強い感度を持ったのと対照的に、窓ノブは非対称・場依存。「RR 不要」の一般化ではなく、裾の軽い場（Exp155 b=0、Exp160 x=4）・別 seedBase・広い alpha（0.05/0.5/1.0）・W 範囲・非周期/高吸収媒質では RR が発火し得る限定的負結果（C 区分）。

## 4. 親 seed CI と複数 seedBase（Exp173 base20261223 / Exp174 base20261224、S=5・H=100k）

runMc/McOut は無改造。`S=1, H, seedBase+101*(si+1)` の外部呼び出しで pooled S=5 と同じ独立 RNG 系列を決定論 rerun し、親ごとの mean/maxW/cost/vc と親間 SD/CV・nonPos を集計（Exp173 方式）。

| 指標（window） | Exp173 base A=20261223 | Exp174 base B=20261224 |
|---|---|---|
| pooled gain / regret | 1.327 / 1.000 | 1.108 / 1.000 |
| vc never / window | 2.2 / 1.6 e-5 | 1.9 / 1.7 e-5 |
| maxW/T never / window | 153.5 / 22.26 | 80.2 / 22.02 |
| never 親 maxW/T 範囲 | 82–153（si=2 が極値） | 31–53（極端なし） |
| window 親 maxW/T 範囲 | 14.3–22.3 | 16.2–22.0 |
| window vc 親間 CV | 3.06%（1.658e-5±5.07e-7） | 1.33%（1.683e-5±2.23e-7） |
| mean 親間 CV never/window | 0.277% / 0.334% | 0.292% / 0.265% |
| nonPos（全親 mean>0） | 0 | 0 |

- 平均値（mean）の親 seed 間 CV は両 base とも 0.27–0.33% と小さく、平均推定は親 seed に強く依存しない。一方、効率指標 vc の親間 CV は window で 1.3–3.1%、maxW/T は analog 親で 31–153 と大きくばらつく。pooled の最大 maxW・gain/regret・vc 微差（Exp155–162,168–172 の 1.1–2.0 帯、vc 1.6–2.2e-5）には、この程度の親 seed 変動と base/RNG 変動（gain 1.327 vs 1.108、analog 極値の所在）が乗る。親 CI・複数 base なしに微差を有意と主張できない、という Exp154c の中心的注意を計測基盤で裏打ちする。
- window は両 base・全親で maxW を ~14–22 に抑制し、regret=1.000・nonPos=0・mean/T≈1.000–1.0024（平均保存のサンプル変動、バイアスではない）を再現。尾抑制・非負性・平均保存は seedBase をまたいで頑健だが、総費用改善の大きさは RNG base と裾の極値親に依存する。

## 5. 源/b/位置/非立方の制御（Exp155–162,157,159 の既報統合）

ρ/mCert 証明は源・b・H・alpha/beta に依存せずほぼ同一（ρ≈0.94–0.95、m_cert=24/非立方35、activate yes）。一方で窓価値は MC 裾・媒質・源・H でばらつく: b=0 Exp155 gain0.994、b=0.30 Exp156 1.213、非立方 Exp157 0.957、bx=6 Exp158 1.026、x=4 源 Exp160 0.940、y=4 Exp161 1.332、z=4 Exp162 1.983、中心 Exp153/169 1.983/1.327。chrono は setup 固定 ~18–26ms・MC が H に比例し setup 比率が H で 26–32%→0.3% に低下。lognormal 尾 Exp159 は H=1M→10M でも E[W²] の ~10–17% 系統過小が残り、尾モデル側の補正かさらなる大 H が必要な負の収束結果（Issue #2）。

## 6. 統合結論（Issue #4）

1. ρ(M2) Collatz 証明・mCert は有限性ゲートであって、窓 RR/分割の総費用効率・最適パラメータ・発火頻度の予測器ではない。証明が源/b/H/窓パラメータ非依存でも、窓価値は裾の重さ・vc 絶対値・H・媒質・源・RNG base で gain 0.94–1.98 に変動する（Exp155–174 の一貫した制御結果）。
2. 窓の輸送 OH は +25–40% us/root。重い裾・十分大 H では vc 半減〜安定と maxW 14–27 への抑制がこれを相殺し regret1.000 だが、裾が軽い（Exp155/160）・分割を強めすぎる（Exp171 beta2）と cost/補正が分散低減を上回り、中立〜微負・過剰分割境界になる。RR は重い裾の標準窓では不活性（Exp172）で、窓機構の主役は splitting。
3. pooled の gain/regret/vc/maxW 微差には親 seed vc CV ~1.3–3.1%・mean CV ~0.3%・base 間 gain 変動（1.33 vs1.11）・maxW の親極値（82–473）が乗る。親 seed CI・複数 seedBase・上位重み/失敗率の報告（Exp173/174 基盤、Exp154c 厳密化）なしに、1.1–2.0 帯の微差を効率上限・判定誤発動/見逃しの確定結論にはできない。
4. 計時・償却: setup 固定費は大 H で相対的に無視でき、Exp074/075 の償却 K 議論は「裾が軽く窓 MC 追加が無駄な小 H・源 x=4 の場（Exp160）」に限定される。

## 7. 限界・次のピボット候補（C 区分の提案、新 MC は本ドキュメントでは未実施）

- 親 seed CI の厳密化: 複数 seedBase・親数増・形式 CI/失敗率閾値・Welford pooled と親 rerun の分散統合（Exp154c、Exp173/174 は基盤）。
- W=Tref 厳密参照: runMc の W 引数に高密度 Jacobi/T 収束場を渡し、RR/分割の不変性・mean/T を検証。runHistory の wRef/W と F の整合が要で、コア窓機構変更のため要検証・未コミット。
- Exp155b: ρ≥1 の certScan reject/undecided ガード・aScale/2D/1D。
- 尾モデル: lognormal 外挿の系統過小（Exp159）に対するモデル側補正・GPD/Vuong との統合（Issue #2）。
- ピボット: κ 深部 adaptive（Exp167 WIP）は Exp166 の負結果（深部 fixed κ=0.5 が IC/linear に負ける）を受けて枝葉を見切り済み。窓パラメータの無限 sweep も Exp171/172 で対照境界を得た時点で収束し、上記の CI 厳密化・W=Tref・尾補正・新規 VR/CG/尾手法のいずれかへのピボットが研究価値・過チューニング回避の両面で望ましい。

## 8. 出典

- 統合元: Exp153–174 の各 `experiments/NNN-*/README.md`・`results/`・コミットメッセージ・Issue #4 コメント。特に Exp163 chrono H=10k、Exp168 H=40k（efd03de）、Exp169 H=100k（ab09a6d）、Exp170 H=1M（0f3db1c）、Exp171 beta2.0（139ead8）、Exp172 alpha0.2（87335c7）、Exp173 親 seed CI（9e8981b）、Exp174 第2 base（7a91c3c）、Exp166 2D 深部源（e917823）、Exp159 lognormal H=10M（161e0bc）、Exp157-efficiency-ceiling-analysis（a7c3d8d）。
- Issue: [#4 分散判定・重み窓の効率上限](https://github.com/lagmajin/nuclear-transport-research/issues/4)、[#2 尾/lognormal・二次モーメント](https://github.com/lagmajin/nuclear-transport-research/issues/2)。
- 分類語彙・命名: [`docs/04-naming-and-categories.md`](../../docs/04-naming-and-categories.md)、[`docs/05-experiment-index.md`](../../docs/05-experiment-index.md)。
