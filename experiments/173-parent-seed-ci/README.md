# Exp173 — 親 seed ごとの CI / 反復 CV 計測ハーネス（Issue #4 κ 提案2・Exp154c）

- 日付: 2026-12-24
- 状態: 計測ハーネス拡張 完了（Exp169 chrono/3D 16³ xyz 完全周期・中心源・b=0.15・H=100k・S=5・窓 W=f [0.1,4]・複合判定に、**親 seed 個別 rerun と親間 SD/CV・nonPos 集計**を追加）。
- ベース: `experiments/169-timing-h100k/`（Exp163 chrono・Exp168/169/170 の H 計時ハーネス）。runMc/McOut 関数は**無改造**。main の notes 出力直前に自己完結した親 seed 検証ブロックを挿入しただけで、既存の pooled FOM 表・chrono 計時表は Exp169 と同一出力を保つ。
- 番号注記: 実ディレクトリ `173-parent-seed-ci` は Issue #4 の κ 一般化提案2（複数独立親 seed・親単位の分散/CI/上位重み/失敗率）と Exp154b/c の親 SE/反復 CV 積み残しに Exp173 番号で対応。厳密 W=Tref 参照・複数 seedBase・CI の厳密化は Exp154c 後続。Exp160–163/168–172 の番号・計画ラベルずれ注記と同じ運用で、履歴リネームは行わない。
- 分類: 窓 RR/分割は平均保存の不偏分散制御 **B**、ρ(M2) Collatz 証明は **A 相当**、FOM・親 seed ばらつき・chrono は実測。親 rerun は決定論的 RNG 系列の再計算で追加 MC 時間は生むがバイアスは生まない。

---

## 1. 目的（Issue #4 κ 提案2 / Exp154b-c）

lagmajin の Exp165 κ 一般化提案の第2項「analog/IC/fixed κ/adaptive κ/exact を複数の独立親 seed で測り、平均 z だけでなく親 seed 単位の分散・信頼区間・上位重み・失敗率も報告する」に対応する計測基盤。Exp153–172 は S=5 親を runMc 内部で pooled した mean/vc/cost/maxW と Welford の全体 sd しか出しておらず、親 seed 間のばらつき・どの親が稀な大重みを引いたか・失敗（非正 mean）の有無が分からなかった。本 Exp173 は runMc を改造せず、`S=1` を親ごとに `seedBase+101*(si+1)` で個別呼び出しする main 側 rerun でこれを追加する。

## 2. 方式（runMc 非改造・決定論的親 rerun）

- runMc は内部で `for si<S: rng(seedBase + 101*(si+1))` の S 親を回す（Exp170 read L310-313 で確認）。`S=1, H, seedBase+101*(si+1)` で外部から5回呼べば、pooled S=5 の各親と同じ rng 初期化・同じ H 履歴数・同じ runHistory 列を決定論的に再現する。
- 各親について never(alpha=0,beta=0) と window(alpha=0.1,beta=4.0) を別々に呼び、`vector<McOut> pN,pA` に保存。pooled の一括 runMc（Exp169 と同じ L356/358）もそのまま残り、既存 FOM/計時表を出力。親 rerun はその後ろの追加ブロックで、同じ親系列を再計算する（計算は二重だが H=100k では wall 数秒、決定論的で不偏）。
- 追加出力: 親 si × policy の mean / maxW/T / cost / vc 表、window/never の親 summary（mean・標本 SD・CV、vc の mean/SD/CV、maxW 平均、`nonPos` 失敗数）、rerun の MC wall ms。

## 3. 結果（生データ `results/exp173-parent-seed.txt`、g++16.2.0 UCRT64 `-O2`、S=5×H=100,000、seedBase 20261223）

証明・pooled FOM（alpha/beta は MC のみで certScan/ρ 非依存、Exp153–172 と同一）:

| m_pos | m_cert | ρ 区間 | tighten/scan | activate |
|---|---|---|---|---|
| 9 | 24 | [9.4168e-01, 9.4987e-01] | 1 / 178 | yes |

pooled 表（Exp169 と同一再現）: never mean/T 1.0000・maxW/T 153.5・cost27.4・vc2.2e-5・gain1.000、window 1.0008・22.26・33.2・1.6e-5・gain1.327/regret1.000。chrono: setup17.4ms、MC an545.2/win673.0ms、us-root1.090/1.346。

親 seed 表（S=1×H=100k 各親、maxW/T は analog pooled mean で正規化）:

| si | never maxW/T | never vc | window maxW/T | window vc | window cost |
|---|---|---|---|---|---|
| 0 | 89.67 | 2.2e-5 | 22.26 | 1.6e-5 | 33.2 |
| 1 | 91.70 | 2.1e-5 | 16.61 | 1.7e-5 | 33.2 |
| 2 | **153.5** | 2.7e-5 | 14.25 | 1.7e-5 | 33.2 |
| 3 | 82.16 | 2.1e-5 | 20.41 | 1.6e-5 | 33.0 |
| 4 | 100.9 | 2.2e-5 | 19.20 | 1.7e-5 | 33.3 |

親 summary（追加ブロック出力）:

- window: mean=0.00100、mean 親間 CV=**0.334%**（SD は setprecision(5) 表示で 0.00000 に丸め。CV と vc の SD/CV は正しく出力）、vc mean=1.658e-5・SD=5.07e-7・**CV=3.06%**、maxW 平均=0.01843（正規化前の生スコア参考値）、**nonPos=0**、rerun MC ms an482.7/win621.4。
- never: mean=0.00099、mean 親間 CV=**0.277%**。

## 4. 解釈

- **maxW の親ばらつきと極値の所在**: never の maxW/T は親で 82–153 と大きくばらつき、pooled 表の maxW=153.5 は親 si=2 が引いた稀な重みに由来する。window は全親で 14.3–22.3 に抑えられ、pooled 22.26 は親 si=0 の上限側。pooled の最大値だけを見るのではなく親分布を出すことで、窓 RR/分割が極端な尾を親横断で安定して抑えていることと、analog 側の最大値が1親の極値に支配されることが分かる。Issue κ 提案2の「上位重み・失敗率」報告の意義を実測。
- **親間 CV**: 平均値（mean）の親 seed 間変動は never 0.277%/window 0.334% と小さいが、効率指標 vc の親間 CV は window で 3.06%。pooled S=5・H=100k の var×cost/gain の微差（Exp155–162,168–172 の 1.1–2.0 帯）には、この程度の親 seed 変動が乗る。regret/gain の有意な微差（vc 1.6 vs 1.7–1.9e-5 等）は親 SE/CI なしには確定できない、という Exp154c の中心的注意を計測基盤で裏打ちする。
- **nonPos=0**: 全親の window/never mean が正で、非負性・支持条件の健全性を S=5 親・H=100k で確認（ρ 証明の有限性ゲートとは別の MC 側健全性チェック）。
- 決定論的 S=1 rerun が pooled FOM を Exp169/170 と全桁一致で再現し、`seedBase+101*(si+1)` の等価性と runMc 非改造 rerun 方式の正しさも検証した。

## 5. 失敗・限界・次

- 1 seedBase（20261223）・S=5 親・H=100k・1 反復。親間 SD は標本 SD/(S-1) ベースで CI はまだ。複数 seedBase 反復・より多い親数・z/CI の厳密報告・失敗率の閾値（nonPos が出る条件）は Exp154c 後続。
- 表示上の既知の粗: mean の SD が `setprecision(5)` で 0.00000 に丸まる（CV と vc SD/CV は出力）。summary の maxW mean は正規化前の生スコアで、親表の maxW/T とスケールが異なる参考値。厳密 W=Tref 参照・chrono の pooled/rerun 二重計算解消（runMc 親ループ改造）は Exp154c の別項目。
- 並行セッションの Exp166 は統合（コミット e917823）、未完成 Exp167 WIP は `build/parallel-wip/` に退避して見切り済み（Issue #4 参照）。本 Exp173 は自分の新規パスで、並行 docs/166/167 係争とは非干渉。
- ビルド: `C:\msys64\ucrt64\bin` を PATH 先頭、g++ 16.2.0 `-std=c++17 -O2 -Wall -Wextra -Wpedantic -static-libgcc -static-libstdc++` warning-free・exit 0。main.cpp・CMakeLists・results は UTF-8/LF 保存。

## 6. 再現

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$root = "V:\dev\nuclear-transport-research"
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "$root\experiments\173-parent-seed-ci\src\main.cpp" -o "$root\build\exp173.exe"
& "$root\build\exp173.exe"
```

seed base `20261223`、S=5、H=100,000、窓 W=f [0.1,4]、alpha=0.1/beta=4.0、ρ 証明閾値 0.95、b=0.15、gx=gy=gz=16、中心源。トップレベル CMake に `add_subdirectory(experiments/173-parent-seed-ci)` 追加（ターゲット `exp173-parent-seed-ci`）。

## 7. 出典

- **GitHub Issue #4**（lagmajin の Exp165 κ 一般化提案2: 複数独立親 seed・親単位の分散/CI/上位重み/失敗率、Exp154b/c 親 SE・W=Tref）: https://github.com/lagmajin/nuclear-transport-research/issues/4
- ベース Exp169 `experiments/169-timing-h100k/`（H=100k chrono, gain1.327）・Exp163 chrono ハーネス・exp070 `experiments/070-end-to-end-3d/`（runMc L301-329・S 親 rng `seedBase+101*(si+1)`、runHistory RR/分割 L277-292）。
- 制御 Exp153（gain1.983）・Exp155（0.994）・Exp160（0.940）・Exp161（1.332）・Exp162（1.983）・Exp168/170（H 計時・gain H 収束）・Exp171/172（窓 beta/alpha 感度）。
