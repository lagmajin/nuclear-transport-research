# Exp230 — 作動後の残差共分散を2通りで推定

## 目的・出典
[Issue #4](https://github.com/lagmajin/nuclear-transport-research/issues/4)、Exp227–229。
`exp230-window-covariance ../228-window-independent-tail/results/runs.csv > results/pairs.csv 2> results/summary.csv`。

## 数学・分類
作動後の乱数を共有する C と独立化する I で、B は同じ系列。各方式の差 D=T−B。
共有時の作動後条件付き共分散の期待値を K とする。Exp227 の共通部分 M により Cov_I(B,T)=Var(M)、
Cov_C(B,T)=Var(M)+K。T の周辺分布が共通なら K は以下のどちらでも評価できる。

- halfDiff=(Var_I(D)−Var_C(D))/2
- covDiff=Cov_C(B,T)−Cov_I(B,T)、Cov=(Var(B)+Var(T)−Var(D))/2

モデル上の A 恒等式、Exp228 の B 機構。標本では covDiff−halfDiff=(Var_C(T)−Var_I(T))/2=control。
全36組でこの恒等式の誤差≤10⁻¹⁹を確認。計時・標本はExp228から再利用、近似95%区間は12組の平均±2.200985 SD/√12（C）。

## 結果・失敗・次
[各組](results/pairs.csv)・[集計](results/summary.csv)。単位10⁻⁸。

|b|halfDiff|covDiff|control|
|---|---:|---:|---:|
|0.113|8.443±0.383|8.798±0.511|0.354±0.590|
|0.150|7.318±0.276|7.738±0.394|0.420±0.328|
|0.237|5.764±0.201|5.638±0.418|−0.126±0.554|

全場で両推定は正、covDiff は1組除外でも正。indCov の点推定は全場で Exp229 の共有分散区間内。
ただし b=0.15 の control はゼロを含まない。多重比較未補正かつ同一データによる関連した推定であり、
2法の独立再現ではない。別 seed でこの対照を追試する。総時間はExp228参照。
