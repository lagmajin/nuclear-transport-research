# Exp161 — y=4 オフセンター源 xyz 完全周期場（Issue #4-3/Exp161 境界・源頑健性）

- 日付: 2026-12-24
- 状態: 源方向バリエーション 完了（3D 16³ xyz 完全周期、点源を中心 (8,8,8) から y=4 へ移動、b=0.15・H=10k・S=5、窓 W=f [0.1,4]・複合判定）。
- ベース: `experiments/070-end-to-end-3d/` の認証付き end-to-end ハーネス。点源初期化 `const int sx=g/2, sy=g/2, sz=g/2;` を `sy=4` に変更（sx=8, sz=8, g=16、b/bx/gx/gy/gz・a(y) 層状吸収・xyz 周期・+x 脱出・6 方向・ρ 証明・Welford・窓 RR/分割は exp070/Exp153–160 と同一）。
- 番号注記: 実ディレクトリ `161-source-y4-periodic` は Issue #4-3/Exp161 境界・源頑健性の y オフセット実 MC に Exp161 番号を使用。x オフセットは Exp160。roadmap 計画 Exp161（y/z 周期・非立方・他媒質の頑健性）の第1制御データにあたり、残りの周期/媒質バリエーションは Exp161b/後続として継続する。
- 分類: 窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、MC の mean/vc/cost/maxW は実測。`mean/T≈1.0005` は平均保存のサンプル変動でバイアスではない（z/親 SE は再計算していない）。

---

## 1. 目的と Issue #4-3/Exp161 上の位置づけ

Issue #4-3「未使用の係数場・源で再検証し、見逃し/誤発動・稀な大寄与・経路長の裾・maxW を記録」および Exp161 計画（境界・媒質の頑健性、Exp101/102/106 延長）の源方向制御。Exp160 の x=4 オフセンター源が xyz 周期・+x 脱出トポロジーで検出面から遠く裾が軽くなり窓が非効率（gain 0.940）だったのに対し、y/z 方向のオフセットは x 方向の周期 wrap・+x 脱出経路に影響しにくいという非等方性を、同じ exp070 最新ハーネス（複合判定・tighten・Welford・var×cost/regret）で制御比較する。

ρ≥1 の発散/有限性未確認別表、高吸収 aScale=2、2D 64×64/1D、y/z 個別周期・非立方 24×12×12（Exp157 で xyz 完全周期版を実施）、certScan の reject/undecided ガードは Exp155b/Exp161b として分離する。

## 2. 結果（生データ `results/exp161-source-y4.txt`、S=5 独立親 seed=20261223 × H=10,000）

証明・停止（源は f/M2/rho に影響しないため Exp153/160 と同一決定論）:

| m_pos | m_cert | 締めた ρ 区間 | tighten iters | scan iters | activate |
|---|---|---|---|---|---|
| 9 | 24 | [9.4168e-01, 9.4987e-01] | 1 | 178 | yes（`ρLow>0.90` かつ `mCert≥1.25·mPos`） |

比較表（T_ref は analog 平均で正規化）:

| policy | mean/T_ref | maxW/T_ref | mean cost (step/履歴) | var×cost | regret | gain vs never |
|---|---|---|---|---|---|---|
| never (analog) | 1.0000 | 6.233e+01 | 26.5 | 1.3e-06 | 1.332 | 1.000 |
| always (window W=f [0.1,4]) | 1.0005 | 1.607e+01 | 30.6 | 1.0e-06 | 1.000 | 1.332 |
| criterion（activate=yes → window と同一） | 1.0005 | 1.607e+01 | 30.6 | 1.0e-06 | 1.000 | 1.332 |

## 3. 解釈

- y=4 オフセット源は x=4 源（maxW/T 7.3・cost 17.0・gain 0.940）と対照的に、maxW/T 62.3・cost 26.5 と x=8 中心源（Exp153: 152.8・27.4）に近い重い裾・経路長を保つ。xyz 完全周期では y/z 方向の移動は x 方向の周期 wrap と +x 脱出までの深い浸透経路を大きく変えない一方、x 方向のオフセット（Exp160）は検出面 x=16 からの距離・周期再侵入と吸収層（y=4 は a=0.20 の上下 1/4 境界）の相互作用で経路構造が変わり得る。源の x/y/z 位置と周期・吸収層・脱出の相互作用は単純ではなく、Exp071/072/073 の源位置・分布源で T_src・裾・窓効果が変わる報告と整合する。
- 重い裾が残る y=4 源では、窓は maxW を 62.3→16.1 に低減し、var×cost も 1.3e-6→1.0e-6、**gain 1.332 / regret 1.000** と明確な正の効果。cost は 26.5→30.6（+15%）だが分散低減が相殺する。これは Exp155（b=0, maxW12, gain0.994）・Exp157（非立方, maxW28, gain0.957）・Exp160（x=4, maxW7, gain0.940）の「裾が軽い/var*cost が極小な場では窓が中立〜微負」と対をなし、**窓 RR/分割の総費用効率が MC の裾の重さ・var×cost 絶対値に連動する**という Exp153/156 の b 強度スイープ・Exp065/067/070 の結論を、源方向の制御でも再確認した。
- 複合判定は ρLow=0.9417>0.90・mCert=24≥1.25·mPos=11.25 で activate=yes。x=4 源（Exp160、窓非効率でも activate）と同じく、ρ/mCert の証明値は源非依存で有限性を保証するが、窓の総費用価値は源・経路・MC の裾で変わる。ρ 証明は有限性のゲートであって窓効率の予測器ではない、という Issue #4 の中心的な限界を x/y 源オフセットの対で補強する。mean/T=1.0005 は平均保存のサンプル変動でバイアスではない（z/親 SE は Exp154b/155b で再計算）。

## 4. 失敗・限界・次

- 1 seed（20261223）・H=10k・S=5 の制御比較。regret/gain の微差・maxW の RNG/H 依存変動はサンプル変動を残し、z/親 SE・複数 seedBase 反復・H 依存は Exp154b/Exp155b。
- y/z 個別周期・非立方 24×12×12（xyz 完全周期版は Exp157 で実施）・他媒質 aScale・2D 64×64/1D・ρ≥1 別表と certScan reject/undecided ガードは Exp155b/Exp161b。chrono 個別 ms・厳密随伴 W=T・Amdahl/償却精密化は Exp154/Exp154b、Roofline 実ベンチマークは Exp156-analytics/Exp156b。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\161-source-y4-periodic\src\main.cpp" -o "$root\build\exp161.exe"
& "$root\build\exp161.exe" | Tee-Object "$root\experiments\161-source-y4-periodic\results\exp161-source-y4.txt"
```

seed base `20261223`（exp070/Exp153–160 と同一。点源 sy のみ 8→4 に変更、sx=8, sz=8, b=0.15, gx=gy=gz=16, xyz 完全周期）、S=5、H=10,000、窓 W=f [0.1,4]、ρ 証明閾値 0.95。トップレベル CMake に `add_subdirectory(experiments/161-source-y4-periodic)` 追加済み（ターゲット `exp161-source-y4-periodic`）。

## 6. 出典

- **GitHub Issue #4**（未使用係数場・源・見逃し/誤発動・同一精度総費用・効率上限）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp070 `experiments/070-end-to-end-3d/`、制御 Exp153（中心源 gain 1.983）・Exp160（x=4 源 gain 0.940）・Exp155（b=0 gain 0.994）・Exp157（非立方 gain 0.957）。
- Exp071/072/073（分布源・体積源・源掃引と窓効果の源依存、予測指標 r=0.408/-0.108）、Exp074/075（源 x=4/8/12 の総時間・setup 償却）、Exp065/067/068（裾軽場の窓不発・中立・複合ガード）、Exp070（重い裾 3D 周期 end-to-end）、Exp101/102/106（周期・非立方・m_cert=gx 則）。
