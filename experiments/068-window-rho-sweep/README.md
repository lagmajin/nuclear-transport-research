# Exp068 — 周期3D場で窓の実益とρ(M2)を細かく照合

- 日付: 2026-12-24
- 状態: 完了（3D 16³ xyz 周期、Jacobi m=24, 26, 28, 32, 36, 48。各条件 main 50,000 + pilot 20,000 履歴）
- 分類: 方向バイアスとRR/分割は B。重みの尤度比補正を使い、proposal probability clamp を除去して評価。

## 目的・方法

Exp066/067 の rho>0.93 有効化則を、Exp062/066 で窓の効果が確認された3D周期場に絞って再検証し、Jacobi反復数を変えた近接条件で比較する。モデルは 16³、xyz周期、barrier x=10, b=0.15、source中心。各 m で rho(M2) と理論分散を構築し、窓なし/窓ありを共通 seed 50,000履歴で比較した。pilotは独立2回、各10,000履歴。窓は `[0.1,4]`、pilot maxW/T>30 が両方で成立したときだけ有効化。

遷移確率の比を重みに使う際、元コードの q clamp は提案分布と重みを不一致にするため除去した。各状態・各正 payoff 遷移で min(q) を調べ、支持違反数を確認した。

## 結果

| m | rho(M2) | min q | support fail | pilot maxW/T | rho>0.93 | window gain (var×cost) |
|---:|---:|---:|---:|---:|---|---:|
| 24 | 0.9465 | 0.02555 | 0 | 28.46, 39.61 | ON | 1.32× |
| 26 | 0.9282 | 0.02627 | 0 | 12.50, 18.09 | OFF | 1.08× |
| 28 | 0.9148 | 0.02680 | 0 | 8.09, 9.33 | OFF | 1.15× |
| 32 | 0.8977 | 0.02750 | 0 | 6.93, 5.47 | OFF | 0.99× |
| 36 | 0.8883 | 0.02789 | 0 | 2.87, 4.10 | OFF | 0.99× |
| 48 | 0.8779 | 0.02832 | 0 | 1.34, 1.39 | OFF | 1.00× |

全ての主推定平均は参照値から `|z|<1.5`。rho>0.93 は窓利得があった3条件中 m=24 のみを拾い、m=26/28 を見逃した。pilot判定も全条件でOFFとなり、pilot 40%追加コスト込み効率は全条件で基準の0.71倍だった。探索範囲では rho≈0.91 が経験的な境目候補だが、これは同一モデルの m 掃引から選んだ値であり、一般化閾値として使えない。

## 失敗・限界

元の Exp066/067 コードは q を `[1e-12, 1−1e-12]` に clamp していた。clamp は抽選確率と重みの分母をずらすため、本実験では除去し、q の最小値が0.025以上・support fail=0であることを確認した。従って今回の窓あり/なし推定は平均保存の条件を満たす。

この掃引は1個の形状・線源・周期条件のみで、rho閾値0.91付近の再現性は未確認。var×cost は有限標本の推定であり、同一精度のwall-clock総時間は未測定。Exp066/067の結果と合わせても、実運用の有効化閾値はまだ決められない。

## 次

別の周期方向・barrier位置・吸収率の組合せで rho≈0.90–0.94 を作り、0.91候補の偽陽性/偽陰性を評価する。判定は pilot maxW ではなく、停止計算から得る二次モーメント情報を基礎にするが、しきい値は追加ケースで固定検証する。

## 再現

MSVC C++17, `/W4 /EHsc /permissive-` で警告なし。ビルドと実行:

```powershell
cl /nologo /std:c++17 /O2 /W4 /EHsc /permissive- experiments\068-window-rho-sweep\src\main.cpp /Fe:build\exp068.exe
build\exp068.exe
```

生データは `results/exp068-window-rho-sweep.txt`。

## 出典

- [Issue #2](https://github.com/lagmajin/nuclear-transport-research/issues/2)
- 先行: [Exp062](../062-periodic-3d-mc/README.md), [Exp063](../063-rr-splitting/README.md), [Exp066](../066-window-activation/README.md), [Exp067](../067-window-activation/README.md)
