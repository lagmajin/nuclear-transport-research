# Exp162 — z=4 オフセンター源 xyz 完全周期場（Issue #4-3/Exp161 境界・源頑健性の z 方向対照）

- 日付: 2026-12-24
- 状態: 源方向バリエーション 完了（3D 16³ xyz 完全周期、点源を中心 (8,8,8) から z=4 へ移動、b=0.15・H=10k・S=5、窓 W=f [0.1,4]・複合判定）。
- ベース: `experiments/070-end-to-end-3d/` の認証付き end-to-end ハーネス。点源初期化 `const int sx=g/2, sy=g/2, sz=g/2;` を `sz=4` に変更（sx=8, sy=8, g=16、b/bx/gx/gy/gz・a(y) 層状吸収・xyz 周期・+x 脱出・6 方向・ρ 証明・Welford・窓 RR/分割は exp070/Exp153–161 と同一）。
- 番号注記: 実ディレクトリ `162-zoffset-periodic` は Issue #4-3/Exp161 境界・源頑健性の z オフセット実 MC に Exp162 番号を使用。x オフセット Exp160、y オフセット Exp161 と対をなす。roadmap 計画 Exp162（窓パラメータと判定の総合）はラベルで実ディレクトリ未作成。総合分析は Exp162-analytics または次の空き番号でディレクトリ化し、Exp103/104・Exp156/157/158/160/161 と同様に本 roadmap に対応を追記する（履歴リネームは行わない）。
- 分類: 窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、MC の mean/vc/cost/maxW は実測。`mean/T=0.9919` は平均保存のサンプル変動でバイアスではない（z/親 SE は Exp154b/155b で再計算）。

---

## 1. 目的と Issue #4-3/Exp161 上の位置づけ

Exp160（x=4 源、gain 0.940・窓非効率）と Exp161（y=4 源、gain 1.332・窓効果あり）に続く源方向の制御。z=4 は a(y) 層状吸収に z 依存がなく（吸収は y のみ、z は周期 wrap のみ）、脱出も +x 面のみで y/z は周期境界上の対称な座標であるため、**純粋な周期 wrap 方向の源オフセット**が裾・窓効率に与える影響を分離する。y=4 は高吸収層 a=0.20 の上下 1/4 境界（`y<=hi or y>gy-hi`, hi=gy/4）に位置し、x=4 は +x 検出面からの距離・周期再侵入と脱出トポロジーに関わる。3 方向を同じ exp070 最新ハーネス（複合判定・tighten・Welford・var×cost/regret）で比較する。

ρ≥1 の発散/有限性未確認別表、高吸収 aScale=2、2D 64×64/1D、y/z 個別周期・非立方 24×12×12（Exp157 で xyz 完全周期版を実施）、certScan の reject/undecided ガードは Exp155b/Exp161b として分離する。

## 2. 結果（生データ `results/exp162-zoffset.txt`、S=5 独立親 seed=20261223 × H=10,000）

証明・停止（源は f/M2/rho に影響しないため Exp153/160/161 と同一決定論）:

| m_pos | m_cert | 締めた ρ 区間 | tighten iters | scan iters | activate |
|---|---|---|---|---|---|
| 9 | 24 | [9.4168e-01, 9.4987e-01] | 1 | 178 | yes（`ρLow>0.90` かつ `mCert≥1.25·mPos`） |

比較表（T_ref は analog 平均で正規化）:

| policy | mean/T_ref | maxW/T_ref | mean cost (step/履歴) | var×cost | regret | gain vs never |
|---|---|---|---|---|---|---|
| never (analog) | 1.0000 | 1.528e+02 | 27.4 | 3.2e-05 | 1.983 | 1.000 |
| always (window W=f [0.1,4]) | 0.9919 | 1.419e+01 | 33.1 | 1.6e-05 | 1.000 | 1.983 |
| criterion（activate=yes → window と同一） | 0.9919 | 1.419e+01 | 33.1 | 1.6e-05 | 1.000 | 1.983 |

## 3. 解釈 — 3 方向源オフセットの非等方対照

- z=4 源の MC は表示精度で Exp153 の中心源 (8,8,8) と同一（maxW/T 152.8→14.2、cost 27.4/33.1、var×cost 3.2e-5→1.6e-5、gain 1.983、mean/T 0.9919）。これは xyz 完全周期・a(y) 層状吸収（z 非依存）・+x のみ脱出のトポロジーでは、z 方向が一様周期で吸収層も脱出もなく、源を z=4 にずらしても経路分布が中心と統計的に同じになる対称性と整合する（決定論 seed でも z 初期位置以外の遷移が対称で、同じ RNG 系列が同じ分布を生成）。
- 3 方向の制御が揃った:
  - **x=4（Exp160）**: 脱出方向そのもの。検出面 x=16 からの距離・周期再侵入と吸収層の相互作用で裾が激減し maxW/T 7.3・gain 0.940（窓 ~6% 非効率）。
  - **y=4（Exp161）**: a=0.20 高吸収層の境界。x 方向の深い浸透経路は残しつつ吸収が経路を短くし、maxW/T 62.3・gain 1.332（窓に正の効果）。
  - **z=4（Exp162）**: 吸収・脱出の非等方がない純粋周期方向。中心源と同一で maxW/T 152.8・gain 1.983（窓が強く効く重い裾）。
- ρ/mCert の証明値は 3 実験とも源非依存で同一（ρ=[0.9417,0.9499], m_cert=24, activate=yes）。にもかかわらず MC の裾・var×cost・窓の総費用価値は源の方向と媒質・脱出トポロジーの相互作用で gain 0.940 / 1.332 / 1.983 と大きく変わる。これは「ρ 証明は有限性のゲートであって窓効率の予測器ではない」という Issue #4 の中心的な限界を、b 強度（Exp155/156）・バリア位置（Exp158）・非立方（Exp157）に加え、源方向の 3 点制御でも頑健に再確認するもの。Exp071/072/073 の源位置・分布源で T_src・裾・窓効果が変わり源側指標の予測が r=0.408/-0.108 と不能だった報告、Exp065/067/070 の裾依存・複合ガード、Exp066/074 の pilot 閾値失敗と整合する。mean/T=0.9919 は平均保存のサンプル変動でバイアスではない（z/親 SE は Exp154b/155b で再計算）。

## 4. 失敗・限界・次

- 1 seed（20261223）・H=10k・S=5 の制御比較。z=4 と中心源の「同一」は表示精度（maxW 3 桁・vc 1 桁）での一致で、完全な RNG 系列一致や全 z 位置での対称性証明ではない。z/親 SE・複数 seedBase 反復・H 依存は Exp154b/Exp155b。他の z 位置（z=1,12）・面源/体積源、y/z 個別周期・非立方・他媒質 aScale・2D/1D・ρ≥1 別表と certScan reject/undecided ガードは Exp155b/Exp161b。chrono 個別 ms・厳密随伴 W=T・Amdahl/償却精密化は Exp154/Exp154b、Roofline 実ベンチマークは Exp156-analytics/Exp156b、窓パラメータと判定の総合は計画 Exp162（Exp162-analytics/後続番号）。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\162-zoffset-periodic\src\main.cpp" -o "$root\build\exp162.exe"
& "$root\build\exp162.exe" | Tee-Object "$root\experiments\162-zoffset-periodic\results\exp162-zoffset.txt"
```

seed base `20261223`（exp070/Exp153–161 と同一。点源 sz のみ 8→4 に変更、sx=sy=8, b=0.15, gx=gy=gz=16, xyz 完全周期）、S=5、H=10,000、窓 W=f [0.1,4]、ρ 証明閾値 0.95。トップレベル CMake に `add_subdirectory(experiments/162-zoffset-periodic)` 追加済み（ターゲット `exp162-zoffset-periodic`）。

## 6. 出典

- **GitHub Issue #4**（未使用係数場・源・見逃し/誤発動・同一精度総費用・効率上限）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp070 `experiments/070-end-to-end-3d/`、制御 Exp153（中心源 gain 1.983）・Exp160（x=4 源 gain 0.940）・Exp161（y=4 源 gain 1.332）・Exp155（b=0 gain 0.994）・Exp156（b=0.30 gain 1.213）・Exp157（非立方 gain 0.957）・Exp158（bx=6 gain 1.026）。
- Exp071/072/073（分布源・体積源・源掃引と窓効果の源依存、予測指標 r=0.408/-0.108）、Exp074/075（源 x=4/8/12 の総時間・setup 償却）、Exp065/067/068（裾軽場の窓不発・中立・複合ガード）、Exp070（重い裾 3D 周期 end-to-end）、Exp101/102/106（周期・非立方・m_cert=gx 則）。
