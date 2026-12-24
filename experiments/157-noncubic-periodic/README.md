# Exp157 — 非立方 24×12×12 xyz 完全周期場（Issue #4-3 形状スイープ）

- 日付: 2026-12-24
- 状態: 第3係数場 完了（3D 24×12×12 非立方・xyz 完全周期・標準バリア b=0.15、H=10k・S=5、窓 W=f [0.1,4]・複合判定）。
- ベース: `experiments/070-end-to-end-3d/` の認証付き end-to-end ハーネス。Model 初期化を `gx=24, gy=12, gz=12`・点源 `(gx/2, gy/2, gz/2)=(12,6,6)` に変更（b=0.15・a(y) 層状吸収・xyz 周期・+x 脱出・6 方向・ρ 証明・Welford・窓 RR/分割は exp070/Exp153–156 と同一）。stepResolve/nodeIndex/certScan は全て m.gx/gy/gz で動的に動く。
- 番号注記: 実ディレクトリ `157-noncubic-periodic` は Issue #4-3 の非立方係数場 MC に Exp157 番号を使用。`157-efficiency-ceiling-analysis/`（Issue #4 効率上限統合分析、計画 Exp156-analytics の実施）とは別成果物でディレクトリ名は共存する。roadmap の計画 Exp157/158 クロス項理論はラベルで実ディレクトリ未作成（次の理論/コード化時は空き番号を採番し対応を追記、Exp103/104・Exp156 注記と同じ運用）。
- 分類: 窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、MC の mean/vc/cost/maxW は実測。`mean/T=1.0071` は平均保存のサンプル変動でバイアスではない（z/親 SE は再計算していない）。

---

## 1. 目的と Issue #4-3 上の位置づけ

Issue #4-3「未使用の係数場で再検証し、稀な大寄与・経路長の裾・判定の見逃し/誤発動を記録。ρ≥1 の有限分散未確認設定は別表」の形状バリエーション。Exp106 で 24×12×12 完全周期・点源 (12,6,6)・m_pos=13・m_cert=35・ρ=[0.9315,0.9408]・窓 maxW 35.3→12.4・sd 比 0.815/0.813 が報告済みの場を、最新の複合判定・tighten 証明・Welford 集計・S=5×H=10k の exp070 系ハーネスで制御再実行し、非立方・gx 変化での証明停止・窓効率・判定 activate を確認する。

ρ≥1 の発散/有限性未確認別表、高吸収 aScale=2、2D 64×64/1D、certScan の reject/undecided 時 f=0 MC ガードは Exp155b として分離する。

## 2. 結果（生データ `results/exp157-noncubic.txt`、S=5 独立親 seed=20261223 × H=10,000）

証明・停止:

| m_pos | m_cert | 締めた ρ 区間 | tighten iters | scan iters | activate |
|---|---|---|---|---|---|
| 13（=gx/2+1、Exp106 と一致） | 35（Exp106 と同じ） | [9.2625e-01, 9.3553e-01] | 168 | 93 | yes（`ρLow>0.90` かつ `mCert≥1.25·mPos`） |

比較表（T_ref は analog 平均で正規化）:

| policy | mean/T_ref | maxW/T_ref | mean cost (step/履歴) | var×cost | regret | gain vs never |
|---|---|---|---|---|---|---|
| never (analog) | 1.0000 | 2.775e+01 | 39.7 | 1.4e-08 | 1.000 | 1.000 |
| always (window W=f [0.1,4]) | 1.0071 | 1.739e+01 | 49.8 | 1.5e-08 | 1.044 | 0.957 |
| criterion（activate=yes → window と同一） | 1.0071 | 1.739e+01 | 49.8 | 1.5e-08 | 1.044 | 0.957 |

## 3. 解釈（中立〜微負の境界結果）

- 非立方・gx=24 でも xyz 完全周期の +x 脱出・周期 wrap・nodeIndex・証明走査は動的に整合し、m_pos=gx/2+1=13、m_cert=35、ρ≈0.93 で Exp106 と整合する証明停止・activate=yes を得た。
- maxW/T は 27.8（窓 17.4）と Exp155 のバリアなし 12.1 より重く、単純な maxW 閾値では「窓が不要な軽い場」と識別できない（Exp066/074 の pilot maxW 閾値失敗と同じ教訓）。一方で var×cost は両者 ~1.4–1.5e-8 と 3D 16³ 周期場（1e-5 台）より 3 桁以上小さく、窓 RR/分割の介入・スタック/分岐による平均 step 増 39.7→49.8（**+25%**）が分散低減の余地を上回り、**gain 0.957 / regret 1.044（中立〜わずかに非効率）**となった。
- これは Exp155（b=0、gain 0.994）・Exp065（裾が軽い 64×64 で窓不発・analog 最良）・Exp067（ρ≤0.898 で中立、粗い場で悪化）と同じ境界パターンを、非立方・異なる gx でも再確認したもの。**「maxW/sd を下げる」ことと「RR/分割コスト込みの同一精度総費用 var×cost を下げる」ことは異なる**という Issue #4 の中心的な区別を、Exp106 の sd/maxW 評価（窓効果あり）と最新 var×cost/regret 評価（微負）の世代差としても記録する。Exp107 の窓 sd 比 0.813（H 不変）は分散 sd の話で、step +21–25% を含む総費用効率では相殺されるケースが Exp155/157 で示された。
- mean/T=1.0071 は平均保存 RR/分割のサンプル変動でバイアスではない（Exp153 0.9919・Exp154 0.9987・Exp155 0.9999・Exp156 0.9949 と同程度の揺れ）。z/親 SE・複数 seedBase 反復は Exp154b/155b で再計算。

## 4. 失敗・限界・次

- 1 seed（20261223）・H=10k・S=5 の制御比較。regret 1.044 の微差はサンプル変動の可能性があり、「効果なし〜微負」の定性結論に留める。
- aScale=2 高吸収・2D 64×64/1D・ρ≥1 の有限性未確認別表と certScan reject/undecided 時の f=0 MC ガードは Exp155b。chrono 個別 ms・厳密随伴 W=T・親 SE/反復 CV は Exp154b、Roofline 実ベンチマークは Exp156-analytics/Exp156b。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\157-noncubic-periodic\src\main.cpp" -o "$root\build\exp157.exe"
& "$root\build\exp157.exe" | Tee-Object "$root\experiments\157-noncubic-periodic\results\exp157-noncubic.txt"
```

seed base `20261223`（exp070/Exp153–156 と同一。形状 gx/gy/gz と点源のみ変更）、S=5、H=10,000、3D 24×12×12 xyz 完全周期、点源 (12,6,6)、b=0.15・a(y) 層状吸収・xyz 周期・+x 脱出は exp070 と同一、窓 W=f [0.1,4]、ρ 証明閾値 0.95。トップレベル CMake に `add_subdirectory(experiments/157-noncubic-periodic)` 追加済み（ターゲット `exp157-noncubic-periodic`）。

## 6. 出典

- **GitHub Issue #4**（未使用係数場・見逃し/誤発動・同一精度総費用・効率上限）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp070 `experiments/070-end-to-end-3d/`、制御 Exp153（16³ b=0.15 gain 1.983）・Exp155（b=0.0 gain 0.994）・Exp156（b=0.30 gain 1.213）。
- Exp106（24×12×12 完全周期・m_cert=35・ρ≈0.94・窓 maxW/sd 低減の既報）、Exp107（窓 sd 比 H 不変 0.815/0.813）、Exp065（裾軽場で窓不発・analog 最良）、Exp067（ρ≤0.898 中立・粗い場で悪化）、Exp068（複合有効化ガード）、Exp070（重い裾 3D 周期 end-to-end）、Exp074/075（maxW の H 依存・pilot 閾値失敗・償却）。
