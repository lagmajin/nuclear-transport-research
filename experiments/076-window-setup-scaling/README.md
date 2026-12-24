# Exp076 — RR/分割窓のdeterministic setup scaling

- 日付: 2026-12-24
- 状態: 完了（3D周期、L=16/20/24、各5回のfield+M2+rho setup計時）
- 分類: setup cost benchmark。MC推定値は生成しない。

## 目的と方法

Exp074のL=16 setupは約20msで、Exp075では償却に多数queryが必要と推定した。格子サイズで setup cost がどう増えるか測る。3D `L×L×L` xyz periodic、barrier x=floor(5L/8), b=0.15、zero-start Jacobi steps `m=2L`。5回ずつ、field construction + sparse M2 rows + rho iteration のwall-clockを測定。dense exact solve、M2方程式solve、MCは含めない。提案分布のmin qとsupport failureも確認する。

## 結果

| L | N | m | setup mean µs | min–max µs | rho | min q | support failures |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 4,096 | 32 | 31,456 | 27,888–37,481 | 0.8977 | 0.02750 | 0 |
| 20 | 8,000 | 40 | 85,029 | 82,808–87,199 | 0.9009 | 0.02749 | 0 |
| 24 | 13,824 | 48 | 155,281 | 150,830–159,389 | 0.9058 | 0.02733 | 0 |

Nが3.4倍（4096→13824）になると setup は約4.9倍（31.5→155ms）へ増えた。計時範囲は同じコードで5回繰り返したが、L=16ではrun間ばらつきが大きい。supportは全ケース成立。

## 解釈・限界

大格子で setup 費は増えるため、多数source queryでの再利用が前提になる。一方、同じNでMC履歴あたりの時間と分散がどう増えるかはこの実験で測っていないため、Exp075のbreak-even query数が大規模化で改善するかは不明。固定m=2Lはrho安全性の汎用保証ではなく、このベンチのsetup scaling用設定。

## 次

同じL=16/20/24で少数のMC場を別途参照解つきにして履歴時間・分散を測り、setup増加とMC費用増加のどちらが速いか比較する。実装workloadがないため、いまは窓の汎用採用判断を保留する。

## 再現

MSVC C++17、`/W4 /EHsc /permissive-` warning-free。実行ログは `results/exp076-window-setup-scaling.txt`。
