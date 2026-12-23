# Exp084 — 窓パラメータの適応化（停止場の重み統計から β を決める）

- 日付: 2026-12-24
- 状態: 完了（3 場 × 5 窓設定、各 S=5×H=10,000）。
- 分類ラベル: 方向バイアス推定量は **B（不偏推定）**。RR/分割は平均保存。窓パラメータの比較は経験的。

---

## 1. 目的と手法

Exp063–066 では窓 `[α,β]=[0.1,4]` を固定してきた。本実験は **停止場の重み統計から β を決める適応則**を試し、固定窓と var×cost を比較する。

- 場（m_cert）:
  - 3D 16³ xyz 周期（N=4096、m_cert=24）
  - 2D 64×64（N=4096、m_cert=157）
  - 2D 32×32 線源 aScale=2（N=1024、m_cert=63）
- 窓（α=0.1 固定）:
  - 固定: `[0.1,4]`（基準）/ `[0.1,2]` / `[0.1,1]`
  - R1: `β = max(2, (maxW/T_ref)/8)`（analog 実行の maxW から）
  - R2: `β = q99.9/T_ref`（analog 実行の 99.9% 分位点から）
  - 正規化 `pred = w·f(pos)/f(start)` は O(1) なので、β は T_ref 単位（= 平均で近似）で定義する。
- 指標: var×cost（analog 比）。

## 2. 結果（生データ `results/exp084-adaptive-window-params.txt`）

### 3D 16³ xyz 周期（analog maxW=6.02e-02、q99.9=9.12e-03、maxW/T≈60.5）

| window | β | mean cost | vs analog |
|---|---|---|---|
| **[0.1,4]** | 4.00 | 33.1 | **0.758** |
| [0.1,2] | 2.00 | 55.7 | 0.962 |
| [0.1,1] | 1.00 | 110.0 | 0.964 |
| R1 maxW/8 | 7.56 | 28.4 | 0.774 |
| R2 q99.9 | 9.17 | 28.0 | 0.801 |

### 2D 64×64（maxW/T≈1.38）

| window | β | mean cost | vs analog |
|---|---|---|---|
| [0.1,4] | 4.00 | 102.2 | 1.000 |
| [0.1,2] | 2.00 | 102.2 | 1.000 |
| [0.1,1] | 1.00 | 203.3 | 1.076 |
| R1 maxW/8 | 2.00 | 102.2 | 1.000 |
| R2 q99.9 | 1.07 | 102.4 | **0.988** |

### 2D 32×32 線源 aScale=2（maxW/T≈10.4）

| window | β | mean cost | vs analog |
|---|---|---|---|
| **[0.1,4]** | 4.00 | 73.5 | **1.095** |
| [0.1,2] | 2.00 | 132.3 | 1.837 |
| [0.1,1] | 1.00 | 263.5 | 2.949 |
| R1 maxW/8 | 2.00 | 132.3 | 1.837 |
| R2 q99.9 | 4.40 | 71.3 | **1.060** |

- **固定 [0.1,4] が全 3 場で最良または同等**（0.758 / 1.000 / 1.095）。
- **R1・R2 は一貫して勝てない**: R2 は 2D 2 場で [0.1,4] をわずかに上回る（0.988 vs 1.000、1.060 vs 1.095）が、3D では劣る（0.801 vs 0.758）。R1 は線源場で大きく悪化（1.837）。
- どの窓も analog を大きくは上回らない（最良でも 0.758）。窓の利得は限定的で、場依存。

## 3. 解釈

- **β は固定パラメータで十分**: maxW や q99.9 から決めても一貫した改善は得られない。maxW/q99.9 は H 依存（Exp074）でもあり、適応則の入力として不安定。
- 有用な「適応」は β の調整ではなく、**窓の有効化判定（ρ 余裕、Exp066/068）** のほうだった。
- 3D で最良だった β=4 は maxW/T の 60 分の 1 程度で、重い尾の全体を切るのではなく「平均的な上振れ」を均すのが効いている。

## 4. 失敗・限界・未解決

- **β の適応則は固定窓を一貫して上回らない（負の結果）**。
- α の適応は未検証（Exp063 で RR 側は効果なし）。
- 各場 1 媒質・50k 履歴で、比の不確かさは ±10–20%。
- 窓付きカーネルの二次モーメント作用素の解析は未着手。

## 5. 次のアクション

- α の適応化と、窓関数の形（連続窓）の検討。
- 窓付きカーネルの二次モーメント作用素の解析。
- y 周期の境界条件。
- 分布源・多次元形状での窓の検証。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\084-adaptive-window-params\src\main.cpp" -o "build\exp084.exe"
& "build\exp084.exe"
```

トップレベル CMakeLists に `exp084` を追加済み。実行時間は約 24 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp064 [../064-rr-window-approximate/README.md]、Exp066 [../066-window-activation/README.md]、Exp074 [../074-always-on-large-h/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
