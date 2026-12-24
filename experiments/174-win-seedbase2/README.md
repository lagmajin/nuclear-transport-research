# Exp174 — 親 seed CI 第2 seedBase 反復（win カテゴリ新命名・Issue #4 κ 提案2/Exp154c）

- 日付: 2026-12-24
- 状態: Exp173 親 seed CI ハーネスの**独立 seedBase 反復**。baseSeed 20261223→**20261224**、H=100k・S=5・窓 W=f [0.1,4]・alpha0.1/beta4.0・3D 16³ xyz 完全周期・中心源・b=0.15・chrono は Exp169/173 と同一。runMc/McOut 無改造・S=1 親 rerun 方式。
- ベース: `experiments/173-parent-seed-ci/`（Exp169 chrono＋親 seed ブロック）。変更は baseSeed 定数・ラベル・ディレクトリ/ターゲット名のみ。
- **命名規則の最初の適用**: ディレクトリ名を `NNN-<cat>-<slug>` 形式にした初例。`win` = 3D 窓 RR/分割・ρ 証明・FOM/計時・親 seed 系。カテゴリ語彙と方針は `docs/04-naming-and-categories.md`。既存ディレクトリは履歴・Issue リンク・CMake/results パス・EOL diff 保護のため git mv 大量リネームせず、索引/roadmap でカテゴリを付与する（Exp103/104・156–173 の番号ずれ注記と同じ一貫方針）。
- 分類: 窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、FOM・親 seed ばらつき・chrono は実測。複数 seedBase 反復は独立 RNG による頑健性検証で、決定論的 rerun にバイアスはない。

---

## 1. 目的

Issue #4 κ 一般化提案2（複数の独立親 seed・親単位の分散/CI/上位重み/失敗率）と Exp154c の複数 seedBase 要件に対し、Exp173（base 20261223, S=5 親, H=100k）に続く第2 の独立 base で親 seed 表・summary を再計測し、pooled FOM・maxW 極値・親間 CV が seedBase をまたいで頑健か、base 依存するかを見る。

## 2. 結果（生データ `results/exp174-seedbase2.txt`、g++16.2.0 UCRT64 `-O2`、S=5×H=100,000、seedBase 20261224）

証明（base は MC のみで certScan/ρ 非依存、Exp153–173 と同一）: m_pos=9, m_cert=24, ρ=[9.4168e-01,9.4987e-01], tighten1/scan178, activate=yes。

pooled FOM（T_ref=analog 平均正規化）:

| policy | mean/T | maxW/T | cost | var×cost | regret | gain |
|---|---|---|---|---|---|---|
| never analog | 1.0000 | 80.17 | 27.4 | 1.9e-5 | 1.108 | 1.000 |
| window | 1.0024 | 22.02 | 33.3 | 1.7e-5 | 1.000 | 1.108 |

chrono: setup24.0ms、MC an670.7/win856.2ms、us-root1.341/1.712、total694.7/880.2ms。

親 seed（S=1×H=100k、maxW/T は analog pooled mean 正規化）:

| si | never maxW/T | never vc | window maxW/T | window vc | window cost |
|---|---|---|---|---|---|
| 0 | 45.5 | 1.8e-5 | 22.0 | 1.7e-5 | 33.4 |
| 1 | 31.3 | 1.8e-5 | 21.8 | 1.7e-5 | 33.2 |
| 2 | 33.8 | 1.8e-5 | 16.2 | 1.7e-5 | 33.2 |
| 3 | 49.2 | 1.9e-5 | 21.7 | 1.6e-5 | 33.2 |
| 4 | 52.9 | 1.7e-5 | 16.7 | 1.6e-5 | 33.1 |

summary: window mean 親間 CV=**0.265%**、vc mean=1.683e-5・SD=2.23e-7・**CV=1.33%**、maxW 平均=0.01958（正規化前生スコア参考値）、**nonPos=0**、rerun MC an646/win797ms。never mean CV=**0.292%**。

## 3. Exp173（base A=20261223）との比較・解釈

| 指標（H=100k, S=5） | Exp173 base20261223 | Exp174 base20261224 |
|---|---|---|
| gain vs never | 1.327 | 1.108 |
| vc never / window | 2.2e-5 / 1.6e-5 | 1.9e-5 / 1.7e-5 |
| maxW/T never / window | 153.5 / 22.26 | 80.2 / 22.02 |
| never maxW/T 親範囲 | 82–153（si=2 が極値） | 31–53（極端なし） |
| window maxW/T 親範囲 | 14.3–22.3 | 16.2–22.0 |
| window vc 親間 CV | 3.06% | 1.33% |
| mean 親間 CV never/win | 0.277% / 0.334% | 0.292% / 0.265% |
| nonPos | 0 | 0 |

- 両 base で **window が全親の maxW を ~14–22 に安定抑制**し、regret=1.000・nonPos=0・mean/T≈1.000–1.0024（平均保存）を再現。窓 RR/分割の尾抑制・非負性は seedBase をまたいで頑健。
- 一方で pooled の gain と analog 側 maxW は base/RNG で動く: base A は親 si=2 が稀な重み 153.5 を引いて analog vc 2.2e-5・gain1.327 に寄与、base B は analog maxW 最大53・vc1.9e-5・gain1.108。pooled の最大値・gain が1 seedBase の極端な親に依存し得ること、window vc の親間 CV も base A 3.06%/B 1.33% と変動することを、2 base×5 親で実測。Issue κ 提案2・Exp154c の「複数独立 seedBase・親 CI・上位重み・失敗率」の必要性を裏打ちする。
- mean 自体の親間 CV は両 base とも 0.27–0.33% と小さく、平均推定は親 seed に強く依存しない。効率指標（vc/gain/maxW 極値）のばらつきが平均より大きい、という Exp173 の傾向を第2 base でも確認。

## 4. 失敗・限界・次

- 2 seedBase・各 S=5 親・H=100k・1 反復。親 SD は標本ベースで形式 CI は未計算。base 数・親数増、z/CI 厳密化、失敗率の閾値条件、W=Tref 厳密参照、pooled/rerun 二重 MC 解消（runMc 親ループ改造）は Exp154c 後続。
- chrono wall ms は負荷・キャッシュで Exp173/174・pooled/rerun 間で変動（us/root 1.09–1.99）。決定論 FOM（vc/cost/maxW/mean）が主結果で、wall は参考。
- 並行 Exp166 は e917823 で統合、未完成 Exp167 WIP は `build/parallel-wip/` 退避・見切り済み。本 Exp174 は自分の新規パスで並行 docs/166/167 係争とは非干渉。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free・exit 0。main.cpp・CMakeLists・results は UTF-8/LF。

## 5. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\174-win-seedbase2\src\main.cpp" -o "$root\build\exp174.exe"
& "$root\build\exp174.exe"
```

seedBase `20261224`（Exp173 は 20261223）、S=5、H=100,000、窓 W=f [0.1,4]、alpha0.1/beta4.0、ρ 閾値0.95、b=0.15、gx=gy=gz=16、中心源。トップ CMake に `add_subdirectory(experiments/174-win-seedbase2)` 登録（ターゲット `exp174-win-seedbase2`）。

## 6. 出典

- **GitHub Issue #4**（lagmajin Exp165 κ 一般化提案2: 複数独立親 seed・親単位分散/CI/上位重み/失敗率、Exp154b/c 親 SE・W=Tref）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp173 `experiments/173-parent-seed-ci/`（base20261223, gain1.327, vc CV3.06%）・Exp169 chrono ハーネス・exp070 `experiments/070-end-to-end-3d/`（runMc S 親 rng `seedBase+101*(si+1)`、runHistory RR/分割 L277-292）。
- 制御 Exp153（1.983）・Exp155（0.994）・Exp160（0.940）・Exp161（1.332）・Exp162（1.983）・Exp168/170（H 計時・gain H 収束）・Exp171/172（窓 beta/alpha 感度）。
- 命名規則・カテゴリ語彙: `docs/04-naming-and-categories.md`。
