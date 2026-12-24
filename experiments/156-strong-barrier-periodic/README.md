# Exp156 — 未使用係数場スイープ第2弾: 強バリア b=0.30 xyz 周期場（Issue #4-3）

- 日付: 2026-12-24
- 状態: 第2設定 完了（3D 16³ xyz 完全周期、バリア強度 `b=0.30`、H=10k・S=5、窓 W=f [0.1,4]・複合判定）。
- ベース: `experiments/070-end-to-end-3d/`。Model のバリア寄与 `m.b = 0.15 → 0.30` のみ変更（`bx=10`、x=10 で `a += 0.30`）。Exp155（b=0.0）・Exp153/Exp070（b=0.15）と H・seed・窓設定を揃えた制御比較。
- 分類: 窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、MC の mean/vc/cost/maxW は実測。`mean/T=0.9949` は平均保存のサンプル変動でバイアスではない（z/親 SE は再計算していない）。

---

## 1. 目的と Issue #4-3 上の位置づけ

Issue #4-3 の未使用係数場スイープ。Exp155 のバリア除去（b=0.0）が「裾が軽く窓不発・判定誤発動」の負の結果だったのに対し、バリアを強めた場（b=0.30）を exp070/Exp153 と同じ 3D 16³ xyz 周期・H=10k・S=5・同 seed で回し、バリア強度が重い裾・ρ(M2)・窓 gain・複合判定 activate に与える影響を制御する。Exp059 は x=10 バリアの吸収増が ρ をわずかに下げ m_cert への影響が小さいと報告するが、b=0.30 はその b=0.20 までの掃引範囲を少し超える強設定で、深い浸透経路の希少大寄与と吸収による打ち消しの競合を観察する。

ρ≥1 の発散/有限性未確認別表、高吸収 aScale=2、非立方 24×12×12、2D 64×64/1D、certScan の reject/undecided ガードは Exp155b として分離する。

## 2. 結果（生データ `results/exp156-strong-barrier.txt`、S=5 独立親 seed=20261223 × H=10,000）

証明・停止:

| m_pos | m_cert | 締めた ρ 区間 | tighten iters | scan iters | activate |
|---|---|---|---|---|---|
| 9 | 24 | [9.3700e-01, 9.4622e-01] | 14 | 167 | yes（`ρLow>0.90` かつ `mCert≥1.25·mPos`） |

比較表（T_ref は analog 平均で正規化）:

| policy | mean/T_ref | maxW/T_ref | mean cost (step/履歴) | var×cost | regret | gain vs never |
|---|---|---|---|---|---|---|
| never (analog) | 1.0000 | 4.707e+01 | 27.3 | 1.3e-05 | 1.213 | 1.000 |
| always (window W=f [0.1,4]) | 0.9949 | 1.491e+01 | 32.7 | 1.1e-05 | 1.000 | 1.213 |
| criterion（activate=yes → window と同一） | 0.9949 | 1.491e+01 | 32.7 | 1.1e-05 | 1.000 | 1.213 |

## 3. b 強度 3 点の制御比較と解釈

全て 3D 16³ xyz 完全周期・点源 (8,8,8)・H=10k・S=5・窓 W=f [0.1,4]・同 seed 20261223・m_pos=9。

| バリア b | 実験 | m_cert | ρ 区間 | maxW/T (N/W) | cost (N/W) | var×cost (N/W) | gain | activate |
|---|---|---|---|---|---|---|---|---|
| 0.00 | Exp155 | 30 | [0.9075,0.9165] | 12.1 / 9.85 | 29.6 / 30.1 | 7.2e-6 / 7.2e-6 | **0.994** | yes（窓便益なし・誤発動） |
| 0.15 | Exp153/Exp070 | 24 | [0.9417,0.9499] | 152.8 / 14.2 | 27.4 / 33.1 | 3.2e-5 / 1.6e-5 | **1.983** | yes（明確な窓効果） |
| 0.30 | Exp156 | 24 | [0.9370,0.9462] | 47.1 / 14.9 | 27.3 / 32.7 | 1.3e-5 / 1.1e-5 | **1.213** | yes（正だが中間） |

- **窓 RR/分割の効果は MC の裾の重さに連動する**: 裾が軽い b=0 では maxW/T≈12・analog var×cost 7.2e-6 で窓が介入する裾がなく gain≈1（微負）。b=0.15 では希少な深い浸透経路が maxW/T≈153 の重い裾と var×cost 3.2e-5 を作り、窓が maxW を ~1/11・var×cost を半減して gain 1.983。b=0.30 はその中間（maxW 47、gain 1.213）。
- **maxW の b に対する非単調性（0.0→12、0.15→153、0.30→47）は頑健な単調傾向としてではなく、希少大寄与サンプルと RNG 列・H に強く依存する最大値統計の変動として解釈する**（Exp074/075: maxW は H とともに伸び源/RNG で大きく変動し、固定 pilot 閾値に使えない）。それでも窓 gain と analog var×cost の順序（b=0.15 が最大、b=0.30 中間、b=0 最小）は、裾の重さと窓の介入価値の対応として整合的である。
- ρ(M2) は b=0 で 0.91、b=0.15/0.30 で 0.94 付近。バリアが M2 の q/重み構造を変えて ρ をやや上げるが、b=0.15→0.30 では 0.9499→0.9462 と Exp059 の吸収増による微減方向。いずれも ρ<1 で証明停止し、複合判定 `ρLow>0.90 かつ mCert≥1.25·mPos` は 3 場すべて activate=yes。b=0 の誤発動（Exp155、regret 1.006）に続き、**ρ と mCert の証明値だけでは「窓が効く重い裾か」を識別できない**ことを b 強度制御スイープで再確認した。H 非依存で頑健な裾指標（ρ 余裕と組み合わせる maxW の安定統計・経路長/寄与の裾）が有効化判定に必要、という Exp065/067/073/074 の結論を強化する。

## 4. 失敗・限界・次

- 1 seed（20261223）・H=10k・S=5 の制御比較。z/親 SE・複数 seedBase 反復・H 依存は Exp154b/Exp155b で再計算。maxW 非単調性の頑健性には追加 seed/H が必要。
- aScale=2 高吸収・非立方 24×12×12・2D 64×64/1D、ρ≥1 の有限性未確認別表と certScan reject/undecided 時の f=0 MC ガードは Exp155b。
- chrono 個別 ms・厳密随伴 W=T・Amdahl/償却精密化は Exp154/Exp154b、Roofline/総括は Exp156-analytics（計画ラベル Exp156 と番号対応を注記、roadmap 参照）。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\156-strong-barrier-periodic\src\main.cpp" -o "$root\build\exp156.exe"
& "$root\build\exp156.exe" | Tee-Object "$root\experiments\156-strong-barrier-periodic\results\exp156-strong-barrier.txt"
```

seed base `20261223`（Exp070/153/154/155 と同一。バリア b のみ制御変更）、S=5、H=10,000、3D 16×16×16 xyz 完全周期、点源 (8,8,8)、`m.bx=10, m.b=0.30`、窓 W=f [0.1,4]、ρ 証明閾値 0.95。トップレベル CMake に `add_subdirectory(experiments/156-strong-barrier-periodic)` 追加済み（ターゲット `exp156-strong-barrier-periodic`）。

## 6. 出典

- **GitHub Issue #4**（未使用係数場・見逃し/誤発動・同一精度総費用）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp070 `experiments/070-end-to-end-3d/`、制御 Exp153（b=0.15, gain 1.983）、Exp155（b=0.0, gain 0.994）。
- Exp059（3D 複数バリア・重い裾事前検出、バリア影響小）、Exp061/063（xyz 周期・RR/分割）、Exp065（裾軽場で窓不発・analog 最良）、Exp067（ρ≤0.898 中立・粗い場で悪化）、Exp068（複合有効化ガード）、Exp070（重い裾 3D 周期 end-to-end）、Exp074/075（maxW の H 依存・pilot 閾値失敗・償却）。
