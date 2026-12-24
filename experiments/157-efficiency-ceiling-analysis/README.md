# Exp157 — Issue #4 効率上限・Amdahl/償却・Roofline 統合分析（計画 Exp156-analytics の実施）

- 日付: 2026-12-24
- 状態: 分析・総括フェーズ（新規 MC 実行・新規 C++ ターゲットなし。Exp153–156 の実 MC 生データと既存計時 Exp074/075/076/028/107 の再集約）。
- 分類: 実 MC の mean/var×cost/cost/maxW・ρ 証明は **B/A 相当**、Amdahl `f/s`・償却点 K・総費用外挿・Roofline の演算/帯域推定は単一 wall サンプルと H 外挿を含む**仮定付きモデル予測（C 相当）**。新規ベンチマーク実測ではない。

---

## 1. 目的

Issue #4「分散判定・重み窓の効率上限を同一精度までの総費用で評価する」の総括サブタスク（#4-2 総費用/Amdahl/償却、#4-4 Roofline/改善・見送り候補）を、Exp153–156 で得た実測と既存の計時データから定量的にまとめる。生データと計算・モデル・限界は [`results/efficiency-summary.md`](results/efficiency-summary.md) に集約した。本 README はそのポインタと出典・再現・スコープ境界を記録する。

## 2. 主要な結論（実測とモデルを区別）

- **窓 RR/分割の効果は MC の裾の重さに連動する（実測 B）**: 同一 3D 16³ xyz 周期・H=10k・S=5 の制御比較で、バリア b=0.15（Exp153）は maxW/T 152.8・gain 1.983、b=0.30（Exp156）は 47.1・gain 1.213、b=0.0（Exp155）は 12.1・gain 0.994（窓が中立〜微負、複合判定の誤発動事例）。H=40k 追加実行（Exp154）では gain 1.490、窓 var×cost 1.6e-5 は H 不変。
- **総費用と償却（実測 ms + 仮定付き C 外挿）**: 窓 setup（Jacobi 場 f + M2 + ρ 証明）は 3D 16 級で 19.8–23.9 ms（Exp074）、L=16/20/24 で 31.5/85.0/155.3 ms（Exp076）。Exp075 の償却点は ~1,579（x=4）/ ~7,855（x=12）クエリ、x=8 は窓 per-query コストが高く償却なし。単発・少数クエリでは setup が MC（0.12–3.88 ms 規模）を支配し f≈0.85–0.99、Amdahl の MC 高速化 s≈gain を入れても総時間は setup で頭打ち。K クエリで場・ρ・M2 を共有すると f が 1/K に下がり、窓の必要履歴削減（同一精度 MC 比 ≈1/g：Exp153 0.504、Exp154 0.671、Exp156 0.824、Exp155 1.006）が効いて償却に近づく。
- **Roofline/ボトルネック（解析的予測 C、新規ベンチマーク未実測）**: MC 輸送は乱数・分岐・不規則アクセス・依存チェーンが支配的で帯域屋根より RNG/レイテンシ/分岐予測が律速と予測。Jacobi stencil は低 AI でメモリ寄りだが N=4096 は L1/L2 常駐、setup 実時間は M2 の動的割り当て・long double sparse matvec・Collatz/warm 証明反復が支配（Exp047–052 で delay/probe/warm 最適化済み）。
- **改善/見送り**: 場・ρ・M2 の源/クエリ間共有とキャッシュ、M2 連続メモリ化・割り当て除去、RNG 高速化、窓パラメータ固定 [0.1,4]（Exp084 で適応則が勝てない負の結果）は改善候補。pilot maxW 閾値（Exp066/074、Exp155 誤発動）、Hill/GPD の境界場有限性判定（Exp078–083）、単発・裾軽クエリでの窓有効化（Exp074/Exp155）、ρ 証明ゲートの完全省略は見送り/非推奨。

## 3. 失敗・限界・次（正直なスコープ分割）

- 本フェーズは既存実測の統合・モデル分析で、**chrono による場構築/M2/Collatz/MC の新規個別 ms、厳密随伴 W=T 参照法、親ごと SE・複数 seedBase 反復 CV、Roofline の持続 GFLOP/s・帯域の新規ベンチマークは未実施**。これらは Exp154b（計測ハーネス拡張）/ Exp156b（Roofline 実測）として継続する。Amdahl/償却 K は単一 wall サンプルと H 外挿を含む C 予測で、反復ばらつき・H 依存 CI は Exp154b で詰める。
- 未使用係数場のうち ρ≥1 の有限性未確認別表・高吸収 aScale=2・非立方 24×12×12・2D/1D・certScan reject/undecided 時の f=0 MC ガードは Exp155b。Exp155/156 は安全な有限 3D 周期場の b 強度スイープ（0.0/0.15/0.30）。
- 番号運用: 実ディレクトリ `157-efficiency-ceiling-analysis` は Issue #4 効率上限統合（roadmap 計画ラベル Exp156-analytics の実施）に使用。roadmap の Exp157/158 クロス項理論は計画上のラベルで実ディレクトリ未作成。クロス項検証コード等をディレクトリ化する際は次の空き番号を採番し、Exp103/104・Exp156 注記と同様に roadmap へ対応を追記する。

## 4. 再現・データ出典

追加 MC・ビルドは不要。`results/efficiency-summary.md` の数値は以下の生データ/記録の再集約:

- `experiments/153-window-efficiency-harness/results/exp153-harness.txt`（H=10k, b=0.15）
- `experiments/154-total-cost-h40k/results/exp154-h40k.txt`（H=40k, b=0.15）
- `experiments/155-nobarrier-periodic/results/exp155-nobarrier.txt`（H=10k, b=0.0）
- `experiments/156-strong-barrier-periodic/results/exp156-strong-barrier.txt`（H=10k, b=0.30）
- 計時・総時間・sd 比: Exp074/075/076（roadmap 338–348 行、Issue #2 コメント `f3a05ad`/`54c694f`/`b23557e`）、Exp028、Exp107、Exp063–070、Exp078–083、Exp047–052、Exp059/061/065/067/068。
- Issue #4: https://github.com/lagmajin/nuclear-transport-research/issues/4

各 MC の再ビルド・再実行手順はそれぞれの `experiments/153...156/README.md` を参照（UCRT64 g++ 16.2.0、`C:\msys64\ucrt64\bin` を PATH 先頭、`-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++`）。
