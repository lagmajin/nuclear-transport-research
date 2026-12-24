# Exp073 — 3D周期場で点源位置を変え beta=4 window を検証

- 日付: 2026-12-24
- 状態: 完了（3D 16³ xyz周期、m=26、source x=4/8/12、各50,000履歴）
- 分類: 方向バイアスと平均保存RR/分割は B。proposal clampなし、全て支持条件を満たす。

## 目的と方法

Exp071で中心点源のbeta=4 `[0.1,4]` は var×costを改善した一方、Exp072の境界線源では窓が中立だった。source位置の影響を切り分けるため、source y=z=8を固定しx=4,8,12で窓なし/ beta4 を同seed比較する。3D 16³ xyz periodic、barrier x=10, b=0.15、m=26、50,000 histories。source候補位置ごとのT_srcと分散も記録。

## 結果

| source x | T_src | rho | min q | support fail | beta4 gain var×cost |
|---:|---:|---:|---:|---:|---:|
| 4 | 0.017508 | 0.9282 | 0.02627 | 0 | 1.03× |
| 8 | 0.0009949 | 0.9282 | 0.02627 | 0 | 1.01× |
| 12 | 0.017245 | 0.9282 | 0.02627 | 0 | 1.02× |

全比較で `|z|<1.8`。窓はm26中心源のExp071にあった1.06–1.17倍の利得を再現せず、今回の点源移動では1–3%の小さな改善のみ。rho/M2はsourceに依存しないため同じ0.9282となり、窓の実益を説明できない。pilot threshold 30は全ケースでOFF。support fail=0。

## 解釈・限界

同一媒質でもsource位置の変更で分散・応答が大きく変化し、窓の利得は小さくなった。alpha/betaは探索中の設定であり、総wall-clock同一精度比較は未実施。3 source pointsのみ。

## 次

RR/分割の分岐数と履歴コストをwall-clockで測り、setup+必要履歴数の総時間で窓の小さなvar×cost利得が実用利得に残るか確認する。

## 再現

MSVC C++17、`/W4 /EHsc /permissive-` warning-free。生データは `results/exp073-window-source-position.txt`。
