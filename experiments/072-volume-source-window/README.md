# Exp072 — 内部・体積一様源 + 適応窓（3D 周期媒質）

- 日付: 2026-12-24
- 状態: 完了（3D 16×16×16 xyz 周期 A、3 源 × analog/窓、各 S=5×H=10,000）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**。方向バイアス推定量は **B（不偏推定）**。RR/分割は平均保存。

---

## 1. 目的と手法

Exp071 では x=1 の面源のみを試した。本実験は **内部・体積一様の分布源**を加え、さらに **適応窓**（判定: `ρLow>0.90 かつ m_cert≥1.25·m_pos` → W=f [0.1,4]）と組み合わせて、各源で analog と窓を MC 検証する。

- 媒質: 3D 16³ xyz 周期、バリア x=10、b=0.15。
- 源: 点源 (8,8,8) / 面源（x=1, 全 y,z）/ **体積一様（全 4096 ノード）**。
- 停止: 証明付き則で m_cert を決定（源に依存しない）。
- 理論分散: `u=(I−M2)^{-1}rhs` を密解し、各源で `var_th=E_src[u]−T_src²`。
- MC: 各履歴で源を一様に選び、analog と窓を S=5×H=10k で比較。

## 2. 結果（生データ `results/exp072-volume-source-window.txt`）

- m_pos=9、**m_cert=24**（証明区間 [0.9417, 0.9499]、締め 1、走査 178）、**activate=yes**（源に依存せず）。

| source | nodes | T_src | var_th | an: sd 比 | an: z | an: maxW/T | an: var×cost | win: sd 比 | win: z | win: maxW/T | win: var×cost | vc 比 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| point (8,8,8) | 1 | 9.9488e-04 | 8.2265e-07 | 0.953 | −0.13 | 6.05e+01 | 2.044e-05 | 0.754 | −0.91 | 1.29e+01 | 1.550e-05 | **0.758** |
| plane x=1 | 256 | 1.4821e-01 | 1.9299e-03 | 0.997 | −0.30 | 2.69e+00 | 1.203e-02 | 0.997 | −0.30 | 2.69e+00 | 1.203e-02 | 1.000 |
| volume uniform | 4096 | 5.4641e-02 | 9.8864e-03 | 0.998 | −0.02 | 9.34e+00 | 1.496e-01 | 0.999 | 0.12 | 9.34e+00 | 1.546e-01 | **1.034** |

- **体積一様源は理論分散と一致**: sd 比 0.998、z=−0.02（窓ありは 0.999、z=0.12）。
- **窓の効果は源に依存する**: 点源では var×cost 0.758（1.32 倍改善）、面源では不発（1.000）、体積一様源ではわずかに悪化（1.034）。
- 体積源の maxW/T は 9.34 で、分割/RR がほとんど起きない（面源は 2.69 で完全に不発）。
- m_cert と ρ の証明は源に依存しないが、**窓の便益は源分布にも依存**する（重みの裾は開始点で変わるため）。

## 3. 解釈

- 停止則と複合判定は分布源でも安全に働く（m_cert=24、ρ の証明、MC は理論と一致）。
- 窓の便益は「場の ρ 余裕」だけでなく「源から見た重みの裾」に依存する。点源は深い位置から始まり重い経路を持つが、面源・体積源は平均的に軽い。Exp066 の判定は必要な条件だが十分ではない。
- 体積源で 3% の悪化は 50k の不確かさの範囲だが、窓を一律に有効化する根拠にはならない。

## 4. 失敗・限界・未解決

- **窓は体積源で 1.034 とわずかに悪化**（有意ではないが負の結果）。
- 窓の便益を源から予測する安い指標は未確立（pilot maxW は Exp066 で失敗済み）。
- 3D 16³ A のみ。50k 履歴の sd と maxW は重い裾のため不確か。
- 源は 3 種類のみで、位置を系統的に振っていない。

## 5. 次のアクション

- 源の位置・広がりを系統的に振り、窓の便益と相関する安い指標（源位置の T、開始点の maxW 期待値など）を探す。
- 体積源での窓パラメータ（β）の適応化。
- 2D/1D の分布源との比較。
- maxW の H 依存の再検証。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\072-volume-source-window\src\main.cpp" -o "build\exp072.exe"
& "build\exp072.exe"
```

トップレベル CMakeLists に `exp072` を追加済み。実行時間は約 10 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp058 [../058-distributed-source-absorption/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp071 [../071-distributed-source-periodic/README.md]、Exp070 [../070-end-to-end-3d/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
