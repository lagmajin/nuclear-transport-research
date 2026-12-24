# Exp155 — 未使用係数場スイープ第1弾: バリアなし xyz 周期場（Issue #4-3）

- 日付: 2026-12-24
- 状態: 第1設定 完了（3D 16³ xyz 完全周期、バリア強度 `b=0.0`、H=10k・S=5、窓 W=f [0.1,4]・複合判定）。
- ベース: `experiments/070-end-to-end-3d/` の認証付き end-to-end ハーネス。Model のバリア寄与 `m.b = 0.15 → 0.0` のみ変更（`bx=10` は残るが x=10 で `a += 0`）。それ以外（層状吸収 a(y)=0.20/0.10、xyz 周期、+x 脱出、点源 (8,8,8)、窓・ρ 証明・Welford）は exp070/Exp153 と同一の制御比較。
- 分類: 窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、MC の mean/vc/cost/maxW は実測。`gain≈1` の中立〜微負の結果は B ハーネスの経験値で、わずかな差はサンプル変動の可能性を残す（z/親 SE は再計算していない）。

---

## 1. 目的と Issue #4-3 上の位置づけ

Issue #4「未使用の係数場で再検証し、稀な大寄与・経路長の裾・判定の見逃し/誤発動を記録。ρ≥1 の有限分散未確認設定は別表（固定 H の MC `|z|≤3` は有限性証拠でない）」の第1弾。Exp059 で「複数バリアの影響は小さい（T_ref −1.4%、m_cert 同一、ρ わずかに低い）」とされた x=10 バリアを完全に除いた周期場を、Exp153/Exp070 の重い裾のバリア付き周期場（b=0.15）と H・seed・窓設定を揃えて比較する。

ρ≥1 の発散域・高吸収 aScale=2・非立方 24×12×12・2D/1D の係数場スイープと、reject/undecided 時の certScan ガード（現状は accept のみ mCert を確定し f を構築）は **Exp155b** として分離する。本 Exp155 第1弾は Exp059/061/070 で ρ<1・証明停止・MC 整合の実績がある安全な有限周期場の、バリア除去という最小変更設定。

## 2. 結果（生データ `results/exp155-nobarrier.txt`、S=5 独立親 seed=20261223 × H=10,000）

証明・停止:

| m_pos | m_cert | 締めた ρ 区間 | tighten iters | scan iters | activate |
|---|---|---|---|---|---|
| 9 | 30 | [9.0752e-01, 9.1649e-01] | 121 | 171 | yes（`ρLow>0.90` かつ `mCert≥1.25·mPos`） |

比較表（T_ref は analog 平均で正規化）:

| policy | mean/T_ref | maxW/T_ref | mean cost (step/履歴) | var×cost | regret | gain vs never |
|---|---|---|---|---|---|---|
| never (analog) | 1.0000 | 1.206e+01 | 29.6 | 7.2e-06 | 1.000 | 1.000 |
| always (window W=f [0.1,4]) | 0.9999 | 9.850e+00 | 30.1 | 7.2e-06 | 1.006 | 0.994 |
| criterion（activate=yes → window と同一） | 0.9999 | 9.850e+00 | 30.1 | 7.2e-06 | 1.006 | 0.994 |

制御比較（同一 3D 16³ xyz 周期・H=10k・S=5・窓 [0.1,4]、バリアのみ b=0.15→0.0）:

| 場 | m_cert | ρ 区間 | maxW/T (analog) | cost N/W | var×cost N/W | gain | activate |
|---|---|---|---|---|---|---|---|
| b=0.15（Exp153/Exp070） | 24 | [0.9417,0.9499] | 152.8 / 14.2 | 27.4 / 33.1 | 3.2e-5 / 1.6e-5 | **1.983** | yes |
| **b=0.0（Exp155）** | 30 | [0.9075,0.9165] | 12.1 / 9.85 | 29.6 / 30.1 | 7.2e-6 / 7.2e-6 | **0.994** | yes |

## 3. 解釈（負の結果と判定の誤発動事例）

- バリア b=0.15 は x=10 を通る深い/長い浸透経路で希少な大寄与を作る方向に働いていた。これを除くと媒質は層状吸収（a=0.20 上下、0.10 中央）+ xyz 完全周期の再循環になり、極端な重み裾（maxW/T ~153）が消えて ~12 に軽減。ρ(M2) も 0.94–0.95 → 0.91 付近に低下し、有限性にはむしろ安全側（Exp059 の「吸収層 a=0.20 が支配的で x=10 バリアの ρ/m_cert への寄与は小さい」という傾向と整合しつつ、完全除去は MC の裾に明確な影響を与えた）。
- **裾が軽い場では窓 RR/分割が介入する必要がなく、窓の +0.5 step/履歴（+1.7%）のオーバーヘッドだけが残り、gain 0.994 / regret 1.006 と中立〜わずかに非効率**。var×cost は両者 7.2e-6 で同一。これは Exp065（2D 64×64 の maxW=1.38 の停止場で窓不発・analog 最良、窓は 3.854e-27 vs 3.728e-27 に悪化）、Exp067（ρ≤0.898 で窓中立 1.000–1.026、m=m_pos の粗い場では窓悪化 1.176）と同じ負の結果パターンである。
- **現行の複合有効化判定 `ρLow>0.90 かつ mCert≥1.25·mPos` が、ρ≈0.91・mCert=30（≥11.25）のこの場で activate=yes と判定したが、実際の窓便益は中立/微負（regret 1.006）**。Exp068 のガードは Exp067 の m=m_pos（ρ=1.147）のような粗い場の誤発動は防いだが、「証明上 ρ<1 で有限、かつ mCert ガードも通過するが、MC の裾が軽く窓が不要な場」は区別できない。Issue #4-3 が求める**判定の見逃し/誤発動**の具体例。追加の裾の重さ指標（pilot ではなく証明済み ρ 余裕と組み合わせる maxW/T や経路長裾の頑健な統計、Exp066/073/074 で議論された H 依存しない指標）が有効化判定に必要、という Exp065/067/073/074 の結論を再確認・強化する。
- mean/T は never 1.0000 / window 0.9999 で、窓の平均保存 RR/分割によるバイアスは見られない（Exp063–070 の `|z|≤~2.6` と整合。本 Exp155 では z/親 SE は再計算していない）。

## 4. 失敗・限界・次（正直な記録）

- 本 Exp155 第1弾は **b=0 の1係数場・H=10k・S=5** の制御比較。ρ≥1 の発散/有限性未確認設定の別表（固定 H の MC `|z|≤3` は有限性証拠でない）、高吸収 aScale=2、複数/位置違いバリア、非立方 24×12×12、2D 64×64/1D のスイープは **Exp155b**。reject/undecided 時に mCert を確定せず f=0 で MC を回すと重要度サンプリングが壊れるため、ρ≥1 別表には certScan のガード（reject 時の f 構築停止・MC 除外・ρ 証明優先）が必要で、それも Exp155b で扱う。
- 窓のわずかな非効率（regret 1.006）は S=5・H=10k のサンプル変動の可能性があり、「効果なし〜微負」という定性的結論に留める。z/親 SE・複数 seedBase 反復は Exp154b/Exp155b で再計算。
- chrono 個別 ms・厳密随伴 W=T・Amdahl/償却の精密化は Exp154/Exp154b、Roofline は Exp156。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\155-nobarrier-periodic\src\main.cpp" -o "$root\build\exp155.exe"
New-Item -ItemType Directory -Force "$root\experiments\155-nobarrier-periodic\results" | Out-Null
& "$root\build\exp155.exe" | Tee-Object "$root\experiments\155-nobarrier-periodic\results\exp155-nobarrier.txt"
```

- seed base `20261223`（Exp070/Exp153/Exp154 と同一。バリア b のみ変えた制御比較）、S=5、H=10,000、3D 16×16×16 xyz 完全周期、点源 (8,8,8)、`m.bx=10, m.b=0.0`、窓 W=f [0.1,4]、ρ 証明閾値 0.95。
- トップレベル `CMakeLists.txt` に `add_subdirectory(experiments/155-nobarrier-periodic)` 追加済み（ターゲット `exp155-nobarrier-periodic`）。g++ 16.2.0 UCRT64 warning-free（`C:\msys64\ucrt64\bin` を PATH 先頭）。

## 6. 出典

- **GitHub Issue #4**（未使用係数場での再検証・見逃し/誤発動・ρ≥1 別表・同一精度総費用）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp070 `experiments/070-end-to-end-3d/`、制御比較 Exp153 `experiments/153-window-efficiency-harness/`（b=0.15, gain 1.983）。
- Exp059（3D 複数バリア・重い裾の事前検出、バリア影響小）、Exp061/063（xyz 周期・RR/分割）、Exp065（裾が軽い場で窓不発・analog 最良の負の結果）、Exp067（ρ≤0.898 で窓中立・m=m_pos 粗い場で悪化 1.176）、Exp068（複合有効化ガード `ρ>0.90 かつ m≥1.25·m_pos`）、Exp070（重い裾 3D 周期で end-to-end gain 1.98）。
