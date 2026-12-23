# Exp105 — 窓（RR/分割）と周期境界の組合せ（x 周期 3D）

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16、x 方向のみ周期、点源・面源 × analog/窓、各 S=5×H=10k）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**。方向バイアス推定量は **B（不偏推定）**。RR/分割は平均保存。

---

## 1. 目的と手法

Exp063–070 で窓を吸収境界の媒質で、Exp071/072 で分布源と完全周期媒質で検証したが、**窓と周期境界の組合せ**は未検証だった。本実験は x 方向のみ周期の 3D 媒質（m_cert=24）で、点源と面源について analog と窓（W=f [0.1,4]）の var×cost、理論分散、Hill 尾指数を比較する。

- 媒質: 3D 16³、x のみ周期（y/z 面は吸収）、バリア x=10、b=0.15。
- 停止: 証明付き則で m_cert=24（[0.9329, 0.9420]）。
- 理論分散: `u=(I−M2)^{-1}rhs` を密解。
- MC: S=5×H=10k、窓は `pred=w·f(pos)/f(src)` に対して。

## 2. 結果（生データ `results/exp105-window-periodic.txt`）

| source | variant | T_src | mean/T_src | sd/sd_th | z | Hill ξ | maxW/T_src |
|---|---|---|---|---|---|---|---|
| point (8,8,8) | analog | 9.7160e-04 | 0.9981 | 0.949 | −0.544 | **0.380** | 5.987e+01 |
| point (8,8,8) | window | 9.7160e-04 | 0.9996 | 0.798 | −0.138 | **0.209** | 1.855e+01 |
| plane x=1 (all y,z) | analog | 1.3113e-01 | 1.0009 | 0.999 | 0.497 | 0.020 | 2.878e+00 |
| plane x=1 (all y,z) | window | 1.3113e-01 | 1.0009 | 0.999 | 0.497 | 0.020 | 2.878e+00 |

- **点源では窓が Hill 尾指数を 0.380 → 0.209 に下げ**、maxW/T_ref も 59.9 → 18.6 に抑える。平均は保存（0.998 → 1.000、z≤0.14）。
- sd 比は窓ありで 0.798（理論の 80%）: 重い裾のため 50k では分散を過小評価する。この傾向は Exp072/074 と同じ。
- **面源では窓が完全に不発**（ξ・maxW・sd 比が analog と同一）: 尾が軽い（ξ=0.02）ため。
- m_cert=24 は源にも窓にも依存しない。

## 3. 解釈

- 周期境界の下でも窓は平均保存（不偏）で、重い裾の源では尾指数を下げる方向に働く。Exp091/093 の源依存の尾と整合する。
- 窓の効果は源の尾の重さで決まり、周期境界は新しい相互作用を生まない（境界条件は m_cert を決め、窓の効果は重みの分布で決まる）。
- sd 比 0.80 は「窓が最終的な理論分散に届いていない」ことを示すが、これは標本分散の過小評価（重い裾）と、窓付きカーネルの真の二次モーメントが未解析（Exp085/090 のブロック）であることの両方を反映する。

## 4. 失敗・限界・未解決

- 窓ありの sd 比 0.798 で、理論分散と MC が完全には一致しない（重い裾の標本誤差 + 窓付きカーネルの未解析）。
- 2 源・1 媒質・50k 履歴のみ。
- 窓付きカーネルの二次モーメント作用素は未解決（Exp090 でブロック記録）。

## 5. 次のアクション

- 大 H での窓あり sd 比の確認。
- 窓付きカーネルの二次モーメントの再検討（小モデルの密固有値など）。
- 事前漸近の尾モデルの比較。
- 完全周期ボックス（xyz）の非立方形状での窓。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\105-window-periodic\src\main.cpp" -o "build\exp105.exe"
& "build\exp105.exe"
```

トップレベル CMakeLists に `exp105` を追加済み。実行時間は約 6 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp070 [../070-end-to-end-3d/README.md]、Exp072 [../072-volume-source-window/README.md]、Exp085 [../085-windowed-kernel-spectrum/README.md]、Exp091 [../091-source-tail-validation/README.md]、Exp104 [../104-distributed-source-xperiodic/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
