# Exp075 — 複数source queryでwindow setupを償却

- 日付: 2026-12-24
- 状態: 完了（Exp074の実測値を再利用したbreak-even解析）
- 分類: 計算モデルのコスト分析。推定量の不偏性を変更しない。

## 目的・方法

Exp074は単発queryでwindow setupが不利と示した。mediumとtargetが同じ複数source queryではadjoint field、M2作用素、rho計算を共通利用できる。Exp074から source x=4/8/12 の `H_1%`・rootあたり時間・setup時間を取り、

`T_off(K)=K H_off t_off`, `T_window(K)=setup + K H_window t_window`

でquery数Kごとの総時間を計算する。これは追加MC実行ではなく実測値からの算術的外挿。

## 結果

| source x | off/query µs | window/query µs | setup µs | break-even queries |
|---:|---:|---:|---:|---:|
| 4 | 188.5 | 174.6 | 21,936.5 | 1,579 |
| 8 | 3,879.8 | 3,895.3 | 23,947.0 | なし（window query自体が遅い） |
| 12 | 120.6 | 117.6 | 23,870.5 | 7,855 |

K=10,000での総時間比（off/window）はx4で1.066、x12で1.005、x8はsetup償却後もwindowが遅い。単発queryは大幅に遅く、source x=12の小さな per-query saving は約7,855回同じfieldを再利用してようやく償却する。

## 限界・解釈

H_1%は有限標本分散から外挿。各 setup/timeは一回測定で、誤差幅なし。別source間で同一 adjoint field/M2/rhoを再利用できるという数学的性質はあるが、fieldが動的更新される workloadや、複数targetで別fieldが必要な workloadには当てはまらない。break-even件数はこの小型CPU benchmarkだけで決めた。

## 次

同一field再利用可能性を前提とした多数source workloadで、windowの目的と費用が現実的か確認する。単発source・小格子ではwindowは採用しない。必要なら大格子でsetup amortizationが短くなるか測る。

## 再現

MSVC C++17 warning-free。入力値は Exp074の `results/exp074-window-total-time.txt`、出力は `results/exp075-window-setup-amortization.txt`。
