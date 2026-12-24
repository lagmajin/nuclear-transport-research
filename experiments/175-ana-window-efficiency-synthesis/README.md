# Exp175 — 窓 RR/分割の総費用効率・計時・親 seed 頑健性 統合分析（ana）

- 日付: 2026-12-24
- カテゴリ: `ana`（C++/MC ターゲットを持たない分析・統合成果物。Exp157-efficiency-ceiling-analysis 形式）。新規 MC・新規証明・ビルドはなし。
- 分類: **C 区分（既存実測の統合・傾向分析）**。窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、各 FOM/chrono/親 seed は Exp153–174 の実測。

## 内容

[`results/synthesis.md`](results/synthesis.md) に、Exp153–174 の窓/FOM/計時/親 seed/パラメータ感度/H 収束の実測を Issue #4 の同一精度総費用・効率上限・判定頑健性の観点で統合した分析を収録:

- chrono 複数 H（10k/40k/100k/1M）: setup 固定 ~18–26ms・MC 比例・setup/MC 比 26–32%→0.3%、gain 1.983→1.490→1.327→1.318 の H 収束と analog vc の頭打ち、maxW 極値（H=1M で 473）。
- 窓パラメータ感度: Exp171 分割強化 beta=2.0 で maxW 半減も cost+67%・vc/gain 悪化の過剰分割境界、Exp172 RR alpha=0.2 が重い裾で不活性（FOM Exp169 と同一）な機構的非対称。
- 親 seed CI・複数 base: Exp173/174 の S=5 親 seed 表・vc 親間 CV 1.3–3.1%・mean CV ~0.3%・maxW 親ばらつき・nonPos=0・base 間 gain 1.327 vs1.108。pooled 微差は親 CI/複数 base なしに有意と言えない注意。
- 源/b/位置/非立方・lognormal 尾の既報制御の統合と、ρ 証明が有限性ゲートで効率予測器でない Issue #4 の中心結論。
- 限界と次のピボット候補（Exp154c W=Tref/厳密 CI、Exp155b ガード/2D/1D、lognormal モデル補正、新規 VR/CG/尾手法）。

## 出典・再現

新規実験・ビルドはなく、Exp153–174 の各 `experiments/NNN-*/results/`・README・コミットメッセージ・Issue #4/#2 報告に基づく。数値の一次データは各 Exp ディレクトリと Issue コメント、時系列経緯は `docs/02-roadmap.md`、分類語彙は `docs/04`・`docs/05` を参照。
