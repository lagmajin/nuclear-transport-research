# Exp070 — 重い裾の3D周期場で窓幅をseed反復付きで比較

- 日付: 2026-12-24
- 状態: 完了（3D 16³ xyz periodic、m=26、窓幅10条件の探索seed + 比較3条件×3 independent seeds）
- 分類: proposal likelihood ratioを保つRR/分割は B。不偏推定として評価。

## 目的と設定

rhoだけでは窓の実益を安定判定できなかったため、3D周期場で窓幅 `[alpha,beta]` 自体を比較する。Exp068/069同様の 16³ xyz periodic、source中心、barrier x=10, b=0.15、Jacobi m=26（rho=0.9282）を使用。全遷移の min q=0.02627、support failures=0。共通乱数の50,000履歴を用い、窓なしに対し、beta=0.5/1/2/4/8/16とalpha=0.05/0.1/0.2を比較する。さらに window off / beta=2 / beta=4 を3つの独立seed baseで再評価する。

## 結果

| alpha,beta | 探索 seed var×cost gain | 独立seed 20261223 | 20261224 | 20261225 |
|---|---:|---:|---:|---:|
| off | 1.00 | 1.00 | 1.00 | 1.00 |
| 0.10, 0.5 | 0.77 | — | — | — |
| 0.10, 1 | 0.87 | — | — | — |
| 0.10, 2 | 0.90 | 0.90 | 1.06 | 0.88 |
| 0.05, 4 | 1.08 | — | — | — |
| 0.10, 4 | 1.08 | 1.08 | 1.19 | 1.02 |
| 0.20, 4 | 1.08 | — | — | — |
| 0.10, 8 | 1.01 | — | — | — |
| 0.10, 16 | 0.99 | — | — | — |

beta=4 は3 seedすべてで改善（1.02–1.19倍）。beta=2 は2/3 seedで悪化し、平均の改善方向は安定しない。探索seedでは alpha=0.05/0.1/0.2, beta=4 が同じ結果で、今回のケースではRR側alphaが動作していない。窓設定によって推定zは変わるが、全比較で `|z|<2`。窓あり/なしは同じ正しい遷移尤度比を使い、proposal support違反は0。

## 解釈と限界

beta=4は有望だが、同一の場・mでの3 seedだけで実用推奨には足りない。beta=2のseed間ばらつきも大きく、分散推定自体が重い裾の影響を受ける。wall-clock setup込み同一精度時間や他のrho/場での再現性は未測定。初期探索は候補選定に使い、3 seed反復を別欄で記録した。

## 次

同じbeta候補を m=24 とm=28（window gain/rhoが異なる場）で比較し、beta=4の改善がfield qualityを越えて再現するか調べる。alphaの候補はその後、実際にRRが作動するケースを作って改めて検証する。

## 再現

MSVC C++17、`/W4 /EHsc /permissive-` warning-free。全ログは `results/exp070-window-width-sweep.txt`。
