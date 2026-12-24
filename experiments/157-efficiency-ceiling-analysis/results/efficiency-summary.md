# Issue #4 効率上限・総費用・Amdahl/償却・Roofline 統合データ（Exp153–156 + 既存計時）

日付: 2026-12-24。分類: MC 実測・ρ 証明は B/A 相当、Amdahl/償却 K/Roofline の外挿は単一 wall サンプルと H 外挿を含む仮定付きモデル予測（C 相当）。新規ベンチマーク実測ではなく、既存の検証済み生データ（下記 Exp）の再集約。

## 1. 3D 16³ xyz 完全周期・点源 (8,8,8)・窓 W=f [0.1,4]・複合判定 `ρLow>0.90 かつ mCert≥1.25·mPos`・S=5 親 seed=20261223・H=10,000（Exp154 のみ H=40,000）

| 場 (b) | 実験 | m_pos/m_cert | ρ 区間 | activate | H | maxW/T N→W | cost N/W (step) | var×cost N / W | gain N/W | mean/T N / W |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.15 標準バリア | Exp153/Exp070 | 9 / 24 | [0.9417,0.9499] | yes | 10k | 152.8 → 14.2 | 27.4 / 33.1 | 3.2e-5 / 1.6e-5 | **1.983** | 1.0000 / 0.9919 |
| 0.15 H×4 | Exp154 | 9 / 24 | [0.9417,0.9499] | yes | 40k | 153.4 → 20.4 | 27.4 / 33.1 | 2.4e-5 / 1.6e-5 | **1.490** | 1.0000 / 0.9987 |
| 0.00 バリアなし | Exp155 | 9 / 30 | [0.9075,0.9165] | yes | 10k | 12.1 → 9.85 | 29.6 / 30.1 | 7.2e-6 / 7.2e-6 | **0.994** | 1.0000 / 0.9999 |
| 0.30 強バリア | Exp156 | 9 / 24 | [0.9370,0.9462] | yes | 10k | 47.1 → 14.9 | 27.3 / 32.7 | 1.3e-5 / 1.1e-5 | **1.213** | 1.0000 / 0.9949 |

証明コスト: scan iters 167–178、tighten iters 1（Exp153/154/156）/121（Exp155）。m_cert は b=0.15/0.30 で 24、b=0.0 で 30。ρ は全場 <1 で Collatz 証明停止。b 強度と ρ は単調でない（Exp059 の吸収増微減傾向と、バリア完全除去の非線形な寄与）。

## 2. 既存の実測計時・総時間（Issue #2 コメント dev SHA f3a05ad/54c694f/b23557e、roadmap Exp074/075/076/028/107）

- 窓 setup（Jacobi 場 f + M2 構成 + ρ 証明）、3D 16 級・m≈24–26: **19.8–23.9 ms**（Exp074）。
- setup-only scaling（Exp076、3D xyz 周期、L=16/20/24、m=2L、5 反復平均）: **31.5 / 85.0 / 155.3 ms**。N 3.4× で setup 4.9×。min q≥0.0273、support failures=0。dense solve・MC は除外。
- Exp074 の MC wall（源 x=4/8/12、H と単位は Exp074 results/Issue コメント、wall 単一サンプル・H 外挿を含む）: no-window **0.188 / 3.88 / 0.121 ms**、window **22.1 / 27.8 / 24.0 ms**。
- 償却点（Exp075 算術外挿、同じ場・媒質で源/クエリ再利用）: break-even **~1,579 クエリ（x=4）/ ~7,855（x=12）**、x=8 は窓 per-query コストが高く break-even なし。
- 窓 sd/sd_th（Exp107、24×12×12 完全周期、H=10k/40k）: **0.815 / 0.813** で H 不変 → 窓付き推定量の分散は analog 理論分散の ~0.66 倍（0.813²）。analog sd 比 0.913→0.938。
- 同一精度総時間（Exp028）: 3D 8³? 3D 16³ 級ではなく 8×8×8 の分離 exact K16 が setup 15.4 µs + Hn=1 で全精度目標 1.6e-5 s、dense exact 1.623e6 µs（~1406×）。2D 8×8 exact/separable は setup 14–21 µs + 1 サンプル ≈1.4–2.2e-5 s で全目標を支配。近似が total time で勝るのは大規模・非分離・低レイテンシ領域。

## 3. Amdahl / 総費用モデル（仮定付き C 予測、実測と区別）

- 1 履歴 step 比 r = cost_W/cost_N: Exp153/154 33.1/27.4 = **1.208**、Exp155 30.1/29.6 = 1.017、Exp156 32.7/27.3 = 1.198。窓は RR/分割とその輸送で ~0–21% step 増。
- 同一精度の必要 MC 履歴比（var*cost 効率 g の逆数、cost 込み）: Exp153 g=1.983 → MC_W/MC_0 ≈ **0.504**、Exp154 g=1.490 → **0.671**、Exp155 g=0.994 → **1.006**（窓でわずかに非効率）、Exp156 g=1.213 → **0.824**。H 十分で分散推定が安定している前提。重い裾の点源では analog 有限 H 分散が過小/変動し g が H と RNG で動く（Exp153 1.98 vs Exp154 1.49、Exp074 の H×4 で平均利得 5.6%→4.3%）点に CI が必要（Exp154b）。
- 総時間: 窓なし T0 = MC0（setup なし）。窓あり Tw = setup_w + (1/g)·T0_query（同一精度・場 f と ρ/M2 を共有する K クエリでは setup_w/K）。単発・少数では Exp074 の setup 20–24 ms が MC 0.1–3.9 ms 規模を支配し f≈0.85–0.99、Amdahl `1/((1−f)+f/s)`（s≈g）の MC 高速化は絶対節約が小さく総時間で窓は負（Exp074 window totals 22–28 ms vs no-window 0.12–3.88 ms、Exp155 の g≈1 でも同様）。K クエリで場・ρ 証明・M2 を共有・キャッシュすると f が 1/K に下がり、MC 分散低減（1/g）が効いて Exp075 の償却 K（~1.6k–7.9k、x=8/裾軽では償却なし）に近づく。Exp155/156 の b スイープは「裾が軽く g≈1 の場では setup 共有後も窓の償却がほぼ成立しない」係数場側の境界を、Exp074/075 は計時・クエリ数側の境界を、それぞれ実測した。

## 4. Roofline / 演算強度の解析的上限（C、新規ベンチマーク未実測）

- MC 輸送 runHistory: 粒子 step ごとに分岐・6 隣接の不規則アクセス・`q=imp/sumI`・重み `(1/6)/q`・RR `ps=pred/alpha`・分割 `ceil(pred/beta)`・mt19937_64 乱数。演算 ~数十 FLOP/step、f/W/I は N=4096 double=32 KB で L1/L2 常駐だがアクセスは分岐・依存チェーン・乱数で不規則。帯域屋根より RNG スループット・分岐予測・ロードレイテンシが支配的と予測。窓の RR/分割はスタック push/pop と分岐を追加し step を ~0–21% 増やす（上記 r）。
- Jacobi 5 点 stencil（residual/jacobiStep）: 6 隣接 load + f[i]/R の R/W、~12–16 FLOP/ノード、AI ~0.15–0.3 FLOP/byte でメモリ帯域寄りだが N=4096 は L1/L2 に収まり反復でキャッシュ再利用。M2 buildM2 は `vector<pair<int,double>>` の動的割り当て・間接アクセス、Collatz certify は sparse matvec を long double・warm/delay/probe（Exp049–052 で最適化済み、Exp153/154 で scan 167–178・tighten 1）。Exp076 の setup 31.5–155.3 ms は M2 割り当て・long double・sparse 間接・証明反復が支配と予測（Exp047–052 の証明コスト最適化スレッドと整合）。
- 完全省略時の上限と見送り/改善候補:
  - ρ(M2) 証明・M2・場構築を全省略すると setup はゼロに近いが、重要度 f（窓・方向バイアスに必要、近似 f でも B 不偏だが効率は落ちる Exp064）と有限性ゲートを失う。ρ 証明省略は Exp078–083 の Hill/GPD 境界場誤判定（m=49/56 を finite と誤判定、H=100M でも undecided）への経験的格下げで、**安全ゲートの完全省略は見送り**。
  - pilot maxW/T 閾値による窓有効化は H 依存で失敗（Exp066/074、Exp155 の誤発動事例）。ρ/mCert 証明値と組み合わせる H 非依存で頑健な裾指標（maxW の安定統計・経路長/寄与の裾）が必要で、単純閾値は見送り。
  - 改善: 場/M2/ρ の源間・クエリ間共有とキャッシュ（償却 K の根本対応）、M2 の連続メモリ化と vector 割り当て除去、warm start・delay/probe（実装済み）、RNG 高速化、窓パラメータ固定 [0.1,4]（Exp084 で適応則が勝てない負の結果）。
  - 見送り: 単発・裾軽（g≈1）クエリでの窓有効化（Exp074/Exp155、setup 償却前は総時間で負〜中立）、Hill/GPD の境界場有限性判定への使用（Exp078–083 負の結果）。

## 5. データ出典（生データ・既存 results）

- 実 MC: `experiments/153-window-efficiency-harness/results/exp153-harness.txt`、`154-total-cost-h40k/results/exp154-h40k.txt`、`155-nobarrier-periodic/results/exp155-nobarrier.txt`、`156-strong-barrier-periodic/results/exp156-strong-barrier.txt`（いずれも S=5 seed=20261223、3D 16³ xyz 周期、点源 (8,8,8)、窓 [0.1,4]、ρ 閾値 0.95、g++16.2.0 warning-free）。
- 既存計時・総時間: Exp074/075/076（roadmap 338–348 行、Issue #2 コメント `f3a05ad`/`54c694f`/`b23557e`）、Exp028（同一精度総時間）、Exp107（窓 sd 比 H 不変）、Exp063–070（RR/分割・近似 f・複合判定）、Exp078–083（尾診断の負の結果・ρ 証明の優位）、Exp047–052（証明コスト最適化）、Exp059/061/065/067/068（係数場・周期・窓不発・判定）。
- Issue #4: https://github.com/lagmajin/nuclear-transport-research/issues/4
