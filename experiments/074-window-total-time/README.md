# Exp074 — beta=4 window の前処理込み同一精度総時間

- 日付: 2026-12-24
- 状態: 完了（3D 16³周期、m=26、point source x=4/8/12）
- 分類: 方向バイアスと平均保存RR/分割は B。proposal clampなし、support failures=0。

## 目的と方法

Exp073のbeta=4によるvar×cost利得は1–3%で小さかった。window用の場生成費用を含めても効率が残るか、相対誤差1%までの総時間を評価する。setupはm回Jacobi場生成 + M2構築 + rho計算を実測。reference dense solveや二次モーメントdense solve（実験専用診断）は除外。MCの50k履歴wall timeからhistoryあたり時間を測り、サンプル分散から `H=ceil(s²/(0.01*T_src)²)` を見積もる。windowなしはdeterministic setupなし、windowありは上記setupを1回加算する。

## 結果

| source x | beta4 var×cost gain | H1% off/window | setup µs | total µs off/window | slowdown |
|---:|---:|---:|---:|---:|---:|
| 4 | 1.03× | 274 / 267 | 21,937 | 184 / 22,113 | 120× |
| 8 | 1.01× | 3,695 / 3,335 | 23,947 | 3,960 / 27,842 | 7.0× |
| 12 | 1.02× | 187 / 184 | 23,871 | 126 / 23,988 | 190× |

総時間の多くをwindow setupが占め、小さいvar×cost差は回収できなかった。window側は3点すべて遅くなった。支配的な setup費用を複数のsource queriesで償却できるかは別問題である。

## 失敗・限界

caseごとにsetupとMCを1回ずつ計測した単一マシンの値で、wall-clock変動のCIはない。H1%は50k標本の分散推定による外挿であり、長時間の直接測定ではない。異なるsource間で同じ場・M2 certificateを再利用するbatch workloadは今回測定していない。窓ありでも推定は不偏、supportは全件成立。

## 次

同一medium/targetに対する複数source queriesでimportance fieldとrho setupを一度だけ共有するケースを測り、何queryでwindow setupが償却されるか調べる。

## 再現

MSVC C++17、`/W4 /EHsc /permissive-` warning-free。生データは `results/exp074-window-total-time.txt`。
