# Exp158 — バリア位置 bx=6 xyz 完全周期場（Issue #4-3 配置スイープ）

- 日付: 2026-12-24
- 状態: 配置バリエーション 完了（3D 16³ xyz 完全周期、バリア位置 `bx=10→6`・強度 b=0.15 は維持、H=10k・S=5、窓 W=f [0.1,4]・複合判定）。
- ベース: `experiments/070-end-to-end-3d/` の認証付き end-to-end ハーネス。Model 初期化の `m.bx = 10; m.b = 0.15;` を `m.bx = 6; m.b = 0.15;` に変更（x=6 で `a += 0.15`、+x 脱出 x=gx=16・xyz 周期・点源 (8,8,8)・a(y) 層状吸収・6 方向・ρ 証明・Welford・窓 RR/分割は exp070/Exp153–157 と同一）。
- 番号注記: 実ディレクトリ `158-barrier-position-periodic` は Issue #4-3 のバリア配置 MC に Exp158 番号を使用。roadmap の計画 Exp158（クロス項が解けた場合の窓付き二次モーメント）は条件付き理論ラベルで実ディレクトリ未作成。クロス項検証コード等のディレクトリ化は次の空き番号を採番し、Exp103/104・Exp156/157 注記と同様に roadmap へ対応を追記する。
- 分類: 窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、MC の mean/vc/cost/maxW は実測。`mean/T=1.0028` は平均保存のサンプル変動でバイアスではない（z/親 SE は再計算していない）。

---

## 1. 目的と Issue #4-3 上の位置づけ

Issue #4-3「未使用の係数場で再検証し、稀な大寄与・経路長の裾・判定の見逃し/誤発動を記録」の配置スイープ。Exp059 は 2D 64×64 でバリア位置 {24,40}・複数バリアを扱い、バリアと吸収は支持（m_pos=gx）を変えず ρ への影響も小さいと報告した。3D 16³ xyz 周期の exp070 系では x=10・b=0.15 のバリアが検出面手前の深い右方向浸透経路にあり、Exp153/070 で maxW/T≈153 の重い裾と窓 gain 1.983 を観測した。本 Exp158 は同じ b=0.15 のままバリアを源 (x=8) の左側 x=6 へ移し、位置が希少裾・ρ・窓効果・複合判定に与える影響を H・seed・窓設定を揃えた制御で確認する。

ρ≥1 の発散/有限性未確認別表、高吸収 aScale=2、非立方 24×12×12（Exp157 で別途実施）、2D 64×64/1D、certScan の reject/undecided ガードは Exp155b として分離する。

## 2. 結果（生データ `results/exp158-barrier-position.txt`、S=5 独立親 seed=20261223 × H=10,000）

証明・停止:

| m_pos | m_cert | 締めた ρ 区間 | tighten iters | scan iters | activate |
|---|---|---|---|---|---|
| 9 | 24 | [9.4410e-01, 9.4998e-01] | 1 | 191 | yes（`ρLow>0.90` かつ `mCert≥1.25·mPos`） |

比較表（T_ref は analog 平均で正規化）:

| policy | mean/T_ref | maxW/T_ref | mean cost (step/履歴) | var×cost | regret | gain vs never |
|---|---|---|---|---|---|---|
| never (analog) | 1.0000 | 3.900e+01 | 27.4 | 1.7e-05 | 1.026 | 1.000 |
| always (window W=f [0.1,4]) | 1.0028 | 1.508e+01 | 33.2 | 1.7e-05 | 1.000 | 1.026 |
| criterion（activate=yes → window と同一） | 1.0028 | 1.508e+01 | 33.2 | 1.7e-05 | 1.000 | 1.026 |

## 3. 解釈

- バリアを x=10（源の右・検出面 x=16 手前の深い浸透経路）から x=6（源 x=8 の左側）へ移すと、analog の maxW/T が 152.8（Exp153, bx=10）→ **39.0（bx=6）** に低下した。x=10 の局所吸収増が右方向の希少で深い経路に大きな重み裾を作っていた位置効果を示唆する（maxW は RNG/H 依存の最大値統計なので、追加 seed/H で頑健性確認が必要）。
- ρ(M2) は [0.9441,0.9500] で bx=10 の [0.9417,0.9499] とほぼ同じ。m_pos=9・m_cert=24 も不変で、Exp059 の「バリア位置・吸収増の ρ/m_cert への影響は小さい」と整合する（x 周期・+x 脱出トポロジーと m_pos の波面計算は bx に依存しない）。ρHigh=0.94998 は 0.95 閾値内で Exp153/070 と同様に accept。
- 裾が中程度（maxW≈39、analog var×cost 1.7e-5）の bx=6 では、窓は maxW を 39.0→15.1 に下げるが var×cost は両者 1.7e-5 で同一、cost は 27.4→33.2（+21%）、**gain 1.026 / regret 1.026 とほぼ中立（regret ベースでは窓がわずかに非効率）**。Exp155（b=0, maxW12, gain0.994）と Exp153（bx=10 b=0.15, maxW153, gain1.983）の中間の裾の重さに対応し、Exp155/065/067 の「裾が軽い・var*cost が小さい場では RR/分割オーバーヘッドが相殺し窓効果が中立〜微負」パターンを、バリア位置という別の係数でも確認した。
- 複合判定は `ρLow>0.90 かつ mCert≥1.25·mPos` で activate=yes とするが、窓の総費用効率はほぼゼロ。ρ/mCert の証明値が同程度（0.94–0.95）でも MC の裾（maxW・var×cost 絶対値）で窓価値が変わり、ρ 余裕だけでは窓が効く重い裾か識別できない Issue #4 の判定精度上の限界を、位置スイープでも補強する。mean/T=1.0028 は平均保存のサンプル変動でバイアスではない（z/親 SE は Exp154b/155b で再計算）。

## 4. 失敗・限界・次

- 1 seed（20261223）・H=10k・S=5 の制御比較。regret/gain 1.026 の微差はサンプル変動の可能性があり、「中立〜微正/微負」の定性結論に留める。z/親 SE・複数 seedBase 反復・H 依存は Exp154b/Exp155b で再計算。
- aScale=2 高吸収・非立方 24×12×12（Exp157 で別途実施）・2D 64×64/1D・ρ≥1 の有限性未確認別表と certScan reject/undecided 時の f=0 MC ガードは Exp155b。chrono 個別 ms・厳密随伴 W=T・Amdahl/償却精密化は Exp154/Exp154b、Roofline 実ベンチマークは Exp156-analytics/Exp156b。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\158-barrier-position-periodic\src\main.cpp" -o "$root\build\exp158.exe"
& "$root\build\exp158.exe" | Tee-Object "$root\experiments\158-barrier-position-periodic\results\exp158-barrier-position.txt"
```

seed base `20261223`（exp070/Exp153–157 と同一。バリア位置 bx とラベルのみ変更）、S=5、H=10,000、3D 16×16×16 xyz 完全周期、点源 (8,8,8)、`m.bx=6, m.b=0.15`、窓 W=f [0.1,4]、ρ 証明閾値 0.95。トップレベル CMake に `add_subdirectory(experiments/158-barrier-position-periodic)` 追加済み（ターゲット `exp158-barrier-position-periodic`）。

## 6. 出典

- **GitHub Issue #4**（未使用係数場・見逃し/誤発動・同一精度総費用・効率上限）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp070 `experiments/070-end-to-end-3d/`、制御 Exp153（bx=10 b=0.15 gain 1.983）・Exp155（b=0.0 gain 0.994）・Exp156（b=0.30 gain 1.213）。
- Exp059（3D 複数バリア・重い裾事前検出、バリア位置/吸収の ρ・m_pos への影響小）、Exp061/063（xyz 周期・RR/分割）、Exp065（裾軽場で窓不発・analog 最良）、Exp067（ρ≤0.898 中立・粗い場で悪化）、Exp068（複合有効化ガード）、Exp070（重い裾 3D 周期 end-to-end）、Exp074/075（maxW の H 依存・pilot 閾値失敗・償却）。
