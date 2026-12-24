# Exp160 — オフセンター源 x=4 xyz 完全周期場（Issue #4-3/Exp074 源位置制御）

- 日付: 2026-12-24
- 状態: 源位置バリエーション 完了（3D 16³ xyz 完全周期、点源を中心 (8,8,8) から x=4 へ移動、b=0.15・H=10k・S=5、窓 W=f [0.1,4]・複合判定）。
- ベース: `experiments/070-end-to-end-3d/` の認証付き end-to-end ハーネス。点源初期化 `const int sx = g/2, ...` を `sx = 4` に変更（sy=sz=8、g=16 はそのまま。b/bx/gx/gy/gz・a(y) 層状吸収・xyz 周期・+x 脱出・6 方向・ρ 証明・Welford・窓 RR/分割は exp070/Exp153–158 と同一）。
- 番号注記: 実ディレクトリ `160-source-x4-periodic` は Issue #4-3/Exp074 源位置 MC に Exp160 番号を使用。roadmap の計画 Exp160（lognormal 尾の閾値 k 安定性）はラベルで実ディレクトリ未作成。lognormal k 検証コードのディレクトリ化は次の空き番号を採番し、Exp103/104・Exp156/157/158 と同様に roadmap へ対応を追記する。
- 分類: 窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、MC の mean/vc/cost/maxW は実測。`mean/T≈1.0002` は平均保存のサンプル変動でバイアスではない（z/親 SE は再計算していない）。

---

## 1. 目的と Issue #4-3/Exp073-075 上の位置づけ

Issue #4-3「未使用の係数場・源で再検証し、見逃し/誤発動・稀な大寄与・経路長の裾・maxW を記録」の源位置制御。Exp073 は 10 源掃引で窓が効くのは 5/10・幾何平均 0.944、源側の安い指標（T_src・相対分散・maxW）は便益を予測できない（r=0.408/-0.108）と報告。Exp074/075 は源 x=4/8/12 で窓 setup 償却を見積もり、x=4 が ~1,579 クエリで最も早く償却する一方、単発・少数クエリでは setup 20–24ms が MC を支配し窓は総時間で負とした。本 Exp160 は exp070 最新の複合判定・tighten 証明・var×cost/regret ハーネスで x=4 源を制御再実行し、源位置が ρ 証明（源非依存）と MC の裾・窓効率（源依存）を分離する対照を追加する。

ρ≥1 の発散/有限性未確認別表、高吸収 aScale=2、非立方 24×12×12（Exp157 で実施）、2D 64×64/1D、certScan の reject/undecided ガードは Exp155b として分離する。

## 2. 結果（生データ `results/exp160-source-x4.txt`、S=5 独立親 seed=20261223 × H=10,000）

証明・停止（源は f/M2/rho に影響しないため Exp153/070 と同一決定論）:

| m_pos | m_cert | 締めた ρ 区間 | tighten iters | scan iters | activate |
|---|---|---|---|---|---|
| 9 | 24 | [9.4168e-01, 9.4987e-01] | 1 | 178 | yes（`ρLow>0.90` かつ `mCert≥1.25·mPos`） |

比較表（T_ref は analog 平均で正規化）:

| policy | mean/T_ref | maxW/T_ref | mean cost (step/履歴) | var×cost | regret | gain vs never |
|---|---|---|---|---|---|---|
| never (analog) | 1.0000 | 7.276e+00 | 17.0 | 1.9e-04 | 1.000 | 1.000 |
| always (window W=f [0.1,4]) | 1.0002 | 1.105e+01 | 17.1 | 2.1e-04 | 1.063 | 0.940 |
| criterion（activate=yes → window と同一） | 1.0002 | 1.105e+01 | 17.1 | 2.1e-04 | 1.063 | 0.940 |

## 3. 解釈

- 源 x=4 は検出面 x=16 から周期的に離れ、x=8 中心源（Exp153/070）の maxW/T≈153・cost 27.4 と比べ、maxW≈7.3・cost 17.0 と短く軽い経路が多い。一方で var×cost は 1.9e-4（中心源 3.2e-5 の約 6 倍）で、T_src 正規化・源ごとの経路長/吸収・分散構造の違いが効いている（Exp071/072 の面源・体積源でも源で裾と T_src が変わる）。
- 裾が軽く RR/分割が介入する重みがないため、窓は maxW を 7.3→11.1 とむしろ増やし、var×cost も 1.9e-4→2.1e-4、**gain 0.940 / regret 1.063（窓が ~6% 非効率）**。Exp155（b=0 gain 0.994）・Exp157（非立方 gain 0.957）・Exp065/067 と同じ「証明上 finite・ガード通過でも MC の裾/分散が小さい場では窓のオーバーヘッドが相殺する」境界パターンを、源位置でも再確認した。
- 複合判定は ρLow=0.9417>0.90・mCert=24≥1.25·mPos=11.25 で activate=yes とするが、この源では窓の総費用便益は負〜中立。ρ(M2) の証明は源非依存で有限性を保証するが、**窓の総費用効率は源・経路・MC の裾に依存し、ρ/mCert の証明値や単純な maxW 閾値では予測できない**（Exp073 の r=0.408/-0.108、Exp066/074 の pilot 閾値失敗と整合）。Exp074/075 の償却 K（x=4 ~1,579 クエリ）は場・ρ 証明・setup を多数の源/クエリで共有する前提で成立し、単発・少数クエリでは窓 setup が総時間で負になる本結果と矛盾しない。
- mean/T≈1.0002 は平均保存 RR/分割のサンプル変動でバイアスではない（Exp153–158 と同程度の揺れ。z/親 SE は Exp154b/155b で再計算）。

## 4. 失敗・限界・次

- 1 seed（20261223）・H=10k・S=5 の制御比較。regret 1.063 の微差はサンプル変動の可能性があり、「中立〜微負」の定性結論。z/親 SE・複数 seedBase 反復・H 依存は Exp154b/Exp155b。
- 他の源位置（x=12/16）・面源 x=1・体積一様源、aScale=2、2D/1D、ρ≥1 別表と certScan reject/undecided ガードは Exp155b。chrono 個別 ms・厳密随伴 W=T・Amdahl/償却精密化は Exp154/Exp154b、Roofline は Exp156-analytics/Exp156b。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\160-source-x4-periodic\src\main.cpp" -o "$root\build\exp160.exe"
& "$root\build\exp160.exe" | Tee-Object "$root\experiments\160-source-x4-periodic\results\exp160-source-x4.txt"
```

seed base `20261223`（exp070/Exp153–158 と同一。点源 sx のみ 8→4 に変更、sy=sz=8、b=0.15、gx=gy=gz=16、xyz 完全周期）、S=5、H=10,000、窓 W=f [0.1,4]、ρ 証明閾値 0.95。トップレベル CMake に `add_subdirectory(experiments/160-source-x4-periodic)` 追加済み（ターゲット `exp160-source-x4-periodic`）。

## 6. 出典

- **GitHub Issue #4**（未使用係数場・源・見逃し/誤発動・同一精度総費用・効率上限）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp070 `experiments/070-end-to-end-3d/`、制御 Exp153（中心源 b=0.15 gain 1.983）・Exp155（b=0 gain 0.994）・Exp157（非立方 gain 0.957）・Exp158（bx=6 gain 1.026）。
- Exp071/072/073（分布源・体積源・源掃引と窓効果の源依存、予測指標 r=0.408/-0.108）、Exp074/075（源 x=4/8/12 の総時間・setup 償却 ~1,579/7,855・x=8 なし）、Exp065/067/068（裾軽場の窓不発・中立・複合ガード）、Exp070（重い裾 3D 周期 end-to-end）。
