# Exp106 — 完全周期の非立方 3D ボックスでの窓 vs analog

- 日付: 2026-12-24
- 状態: 完了（3D 24×12×12、xyz 完全周期、点源と面源 × analog/窓、各 S=5×H=10k）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**。方向バイアス推定量は **B（不偏推定）**。RR/分割は平均保存。

---

## 1. 目的と手法

Exp105 では x 周期のみの媒質で窓を検証した。本実験は **完全周期（xyz）の非立方 3D ボックス**（24×12×12）で、窓（W=f [0.1,4]）と analog を比較する。

- 媒質: 24×12×12、全方向周期（+x の x=gx 脱出は検出）、バリア x=15、b=0.15。N=3456。
- 停止: 証明付き則 → m_cert。
- 理論分散: `u=(I−M2)^{-1}rhs` を密解（N=3456）。
- MC: S=5×H=10k。点源 (12,6,6) と面源（x=1、全 y,z）。
- Hill ξ は重み分布から（MSE 代理の k 選択）。

## 2. 結果（生データ `results/exp106-window-periodic-noncubic.txt`）

- m_pos=13（= gx/2+1）、**m_cert=35**（[0.9315, 0.9408]、締め 169、走査 97）。

| source | variant | T_src | mean/T_src | sd/sd_th | z | Hill ξ | maxW/T_src |
|---|---|---|---|---|---|---|---|
| point (12,6,6) | analog | 2.6381e-05 | 0.9989 | 0.913 | −0.324 | 0.384 | 3.53e+01 |
| point (12,6,6) | window | 2.6381e-05 | 0.9978 | 0.815 | −0.729 | **0.320** | **1.24e+01** |
| plane x=1 (all y,z) | analog | 1.4725e-01 | 1.0002 | 1.000 | 0.193 | 0.003 | 1.58e+00 |
| plane x=1 (all y,z) | window | 1.4725e-01 | 1.0002 | 1.000 | 0.193 | 0.003 | 1.58e+00 |

- **m_cert=35 は源にも窓にも依存しない**（gx=24 で m_pos=13、x 周期の gx/2+1 が成立）。
- **点源では窓が Hill ξ を 0.384 → 0.320 に下げ**、maxW/T_ref を 35.3 → 12.4 に抑える。平均は保存（0.999 / 0.998、|z|≤0.73）。
- **sd 比は analog 0.913 / 窓 0.815**: 重い裾のため 50k では理論分散を過小評価する（Exp105 と同じ傾向）。
- **面源では窓が完全に不発**（Hill 0.003、maxW 1.58 で同一）。尾が非常に軽い。

## 3. 解釈

- 完全周期の非立方ボックスでも、x 周期のみの Exp105 と同じ定性結果: 窓は重い裾の点源で尾を軽くし平均を保存、軽い裾の面源では不発。
- m_cert は gx で決まり（gx=24 → 35）、gy/gz は影響しない（Exp101/102/104 と同じ）。
- 窓ありの sd 比 0.815 は、50k の標本分散の過小評価と、窓付きカーネルの真の二次モーメントが未解析（Exp085/090 でブロック）であることの両方を反映する。

## 4. 失敗・限界・未解決

- 窓ありの sd 比 0.815 は 1 に近づいていない（理論分散との不一致）。
  - **Exp107 の追試**: H を 4 倍にしても 0.813 で安定。sd_th は analog の M2 からの参照値なので、この比は「窓による分散低減率（分散で 0.66 倍）」を表し、不一致ではなく窓の効果と解釈できる（[../107-window-sd-h4/README.md]）。
- 2 源・1 媒質・50k 履歴のみ。
- 窓付きカーネルの二次モーメント作用素は依然未解決。

## 5. 次のアクション

- 大 H での窓あり sd 比の確認。
- 窓付きカーネルの二次モーメントの再検討（小モデルの密固有値）。
- 事前漸近の尾モデルの比較。
- 分布源 + 完全周期 + 窓の組合せ。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\106-window-periodic-noncubic\src\main.cpp" -o "build\exp106.exe"
& "build\exp106.exe"
```

トップレベル CMakeLists に `exp106` を追加済み。実行時間は約 13 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp070 [../070-end-to-end-3d/README.md]、Exp085 [../085-windowed-kernel-spectrum/README.md]、Exp102 [../102-periodic-3d-noncubic/README.md]、Exp105 [../105-window-periodic/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
