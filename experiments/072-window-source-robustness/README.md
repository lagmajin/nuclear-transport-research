# Exp072 — 3D周期場で線源分布に変え beta=4 を検証

- 日付: 2026-12-24
- 状態: 完了（3D 16³ xyz周期、線源x=1,y=8..24,z=1、m=24/26/28。各50,000履歴）
- 分類: 方向バイアスと平均保存RR/分割は B。正しい提案確率比を使用し、支持違反0。

## 目的と方法

Exp071の中心点源で再現した beta=4 window `[0.1,4]` の利得を、線源分布に外挿できるかを調べる。3D periodic modelとbarrierは同じで sourceだけを x=1,y=8..24,z=1 の一様分布に変え、m=24/26/28でwindow offとbeta4を同seed 50k historiesで比較する。

## 結果

| m | rho(M2) | min q | support fail | beta4 gain |
|---:|---:|---:|---:|---:|
| 24 | 0.9465 | 0.02555 | 0 | 1.00× |
| 26 | 0.9282 | 0.02627 | 0 | 1.00× |
| 28 | 0.9148 | 0.02680 | 0 | 1.00× |

全推定 `|z|<0.4`。線源は `T_src≈0.151` で中心源より大きい応答となったが、weight windowはどのmでも作動せず、var×costは変わらなかった。rho>0.93はm24で有効化するが、そのケースも中立。pilotは全件OFFで追加費用込み効率は0.71倍。

## 解釈・限界

beta=4の利得は中心点源でのみ確認され、今回の境界面線源には移らなかった。window policyはsource distributionに依存する。これは一形状の線源比較で、異なる面・内部sourceや異なるimportance fieldは未評価。

## 次

中心点源・m24/26でのbeta4利得が source position に依存する可能性を調べる。次に beta4の有効化指標がsource responseや field上の重み裾に関係するか検討する。

## 再現

MSVC C++17、`/W4 /EHsc /permissive-` warning-free。結果は `results/exp072-window-source-robustness.txt`。
