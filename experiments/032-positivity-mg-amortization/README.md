# Exp032 — 正値保持マルチグリッド残差補正（32×32）と setup 償却

- 日付: 2026-12-23
- 状態: 完了（16×16・32×32 非分離バリア媒質、32×32 で H=50,000 の MC 検証）。Exp031 の 2 つの課題（32×32 で MG 補正場が 384 ノード負値 → support FAIL、MG setup 1.5ms が単一フィールドで未償却）を扱う。
- 分類ラベル: 方向バイアス推定量は **B（不偏推定）**（`0.25/q` 補正）。MG-naive は意図的な **C（バイアス対照、FAILED）**。exact は B かつゼロ分散。

---

## 1. 目的と手法

Exp031 で最適化 MG は 32×32 のタイト許容で僅差勝利したが、(1) MG(1e-4) 場が 384 ノード負値で支持条件違反、(2) setup 1.5ms が単一フィールドで未償却、という課題が残った。本実験では 16×16/32×32 の非分離バリア媒質で:

1. **MG 補正場のサイクル別非負性**: c=1..8（および最大 32）の min / 非負ノード数。
2. **正値修復戦略の比較**（32×32 の MG(1e-4) 場に対して）:
   - naive 0 クランプ（バイアス対照）
   - 固定 floor `f·max(MG)`（f=0.1%, 1%, 5%）
   - 減衰 line search: `I0 + α·(MG−I0)`、`ε=min(0.001 maxI0, 0.5 minI0)` で α を決定
   - 保守的サイクル `cpos`: `c ≤ cNeed(1e-4)` で最後に strictly positive なサイクル（なければ 0=I0）
   - 比較: Jacobi(1e-4) 場（正値のままか）
3. **setup 償却**: `T_MG(K)=setup + K·(cNeed·V-cycle)`, `T_Jac(K)=K·(mNeed·step)` から crossover フィールド数 K を算出。
4. **32×32 MC 検証**（H=50,000, source (16,16)）: IC / yavg / MG-naive / floor 0.1% / floor 1% / damped / cpos / Jacobi(1e-4) / exact。

## 2. 結果（生データ `results/exp032-positivity-mg.txt`）

### 2.1 MG サイクル別の非負性（決定論的）

**16×16**: c=1 err 3.33e-3 min 2.95e-5 **np0**、c=2..4 は負値 (np 20/18/6)、c=5 err 6.35e-5 **min 1.33e-7 np0**、以降正値。`cpos=5`（= MG(1e-4) と同一）。Jacobi(1e-4) も正値。

**32×32**:
```
c=1 err=1.50e-3 min= 1.90e-6 np=0
c=2 err=4.99e-4 min=-4.07e-6 np=360
c=3 err=1.81e-4 min=-1.43e-6 np=492
c=4 err=6.73e-5 min=-4.15e-7 np=384
c=5 err=2.53e-5 min=-8.19e-8 np=106
c=6 err=9.59e-6 min=-2.82e-10 np=2
c=7 err=3.66e-6 min=-8.71e-11 np=10
c=8 err=1.40e-6 min=-9.77e-11 np=36
```
- **32×32 では有用な収束域 (c=2..8) の全域で負値ノードが存在**。`cpos=1`（err 1.50e-3）。
- **一方 Jacobi(1e-4) (m=30) は min 2.50e-13, np0, err 9.07e-5 で正値**。MG の粗格子補正だけが低重要度ノードでオーバーシュートする。

### 2.2 正値修復の場診断（32×32）

| field | max\|I−T\| | minRaw | nonpos | support |
|---|---|---|---|---|
| yavg(I0) | 8.641e-03 | 2.107e-13 | 0 | OK |
| MG(1e-4) | 6.729e-05 | -4.148e-07 | 384 | **FAIL** |
| Jacobi(1e-4) | 9.066e-05 | 2.500e-13 | 0 | **OK** |
| MG-floor0.1% | 5.194e-04 | 5.194e-04 | 0 | OK |
| MG-floor1% | 5.194e-03 | 5.194e-03 | 0 | OK |
| MG-floor5% | 2.597e-02 | 2.597e-02 | 0 | OK |
| MG-damped (α=0.003050) | 8.615e-03 | 1.054e-13 | 0 | OK |
| MG-cpos (c=1) | 1.497e-03 | 1.902e-06 | 0 | OK |

16×16 では MG(1e-4)/Jacobi(1e-4)/cpos(c=5) すべて正値・support OK（damped は α=1 で MG と同一）。

### 2.3 償却 crossover（本実行の計測値）

32×32: setup 1267.6 us, Jacobi step 4.1462 us, V-cycle 30.103 us (7.26 step 相当)。

| target | Jacobi m | Jacobi us/field | MG c | MG us/field | crossover K |
|---|---|---|---|---|---|
| 1e-3 | 13 | 53.90 | 2 | 60.21 | -1（MG が遅い） |
| 1e-4 | 30 | 124.39 | 4 | 120.41 | **319** |
| 1e-6 | 66 | 273.65 | 9 | 270.93 | **466** |

16×16: setup 99.32 us, step 0.9856 us, V-cycle 6.0115 us (6.10 step 相当) → 全閾値で crossover -1（MG が遅い）。

- **実行間変動が大きい**: 同日の別実行では 32×32 の V-cycle 比が 5.93 のとき crossover は 1e-3: 321 / 1e-4: 58 / 1e-6: 29。16×16 も比 4.36 の実行では crossover 8–54、比 6.1–7.6 の実行では -1。**V サイクル「1 回のコスト比」が 6 を超えると MG の per-field 利得はほぼ消え、setup 償却には数百フィールドが必要**。
- 結論: 最適化 MG の実用的優位は「V-cycle 比 ≲6 かつ同一階層を数十〜数百フィールドで再利用できる大規模反復計算」に限定される。

### 2.4 MC 検証（32×32, H=50,000, source (16,16)）

| method | mean | SE | z | coll/root | us/root | FOM |
|---|---|---|---|---|---|---|
| ImplicitCapture | 0.000009 | 1e-6 | 0.873 | 322.21 | 4.898 | 2.285e2 |
| DirBias-yavg | 0.000008 | ~0 | -1.478 | 51.30 | 1.284 | 7.620e6 |
| DirBias-MG-naive | 0.000008 | ~0 | **-4.743** | 50.30 | 1.208 | 9.831e6 | **CHECK FAILED** |
| DirBias-MG-floor0.1% | 0.000008 | ~0 | 0.823 | 551.09 | 13.515 | **5.981e3** |
| DirBias-MG-floor1% | 0.000008 | ~0 | 0.964 | 867.90 | 32.332 | **6.219e2** |
| DirBias-MG-damped | 0.000008 | ~0 | 0.044 | 51.37 | 1.615 | 6.128e6 |
| DirBias-MG-cpos | 0.000008 | ~0 | 0.153 | 76.07 | 2.431 | 3.366e5 |
| DirBias-Jacobi(1e-4) | 0.000008 | ~0 | 1.308 | 50.70 | 2.615 | **5.016e8** |
| DirBias-exact | 0.000008 | 0 | inf | 50.82 | 3.292 | **inf** |

- **naive 0 クランプは z=-4.74 で有意なバイアス**（支持条件違反の実証を 32×32 でも再確認）。
- **固定 floor は不偏だが FOM 崩壊**（0.1%: 5.98e3, 1%: 6.22e2）。32×32 では重要度のダイナミックレンジが ~12 桁あり、max 比例の絶対 floor が低重要度領域を埋めて分散を爆発させる（coll/root 551/868 vs 51）。
- **減衰 line search は α=0.00305 で補正がほぼ消え**、FOM 6.13e6 ≈ yavg 7.62e6（利得なし）。
- **cpos(c=1) は最大誤差を改善するのに FOM は yavg より悪い**（3.37e5 vs 7.62e6; coll 76, us/root 2.43）。残差の重み分散が max 誤差より支配的。
- **正値のままの Jacobi(1e-4) が最良の実用フィールド**（FOM 5.02e8, z=1.31, support OK）。MG の精度利得は正値修復下で保持できなかった。
- 全手法 |z|≤3 の検証: naive のみ意図的に FAILED、他は ALL OK。

## 3. 解釈

- **正値性の非対称性 (H1)**: 32×32 で MG 補正は c=2..8 で負値ノードを持つが、**同精度の Jacobi(1e-4) は正値**。粗格子補正によるオーバーシュートが低重要度ノードで顕在化する。MG を実用化するには非負制約付き粗補正（monotone MG / 非負 prolongation / log-domain 補正など）が必要。
- **固定 floor の限界 (H2)**: 32×32 のダイナミックレンジ ~12 桁では max 比例 floor は不適切。floor は不偏性は守るが FOM を 3–4 桁悪化させる（負の結果）。
- **線形減衰の限界 (H3)**: 負値が低重要度ノード（I0 ~1e-13）で起きるため、全体一律の α は α=0.003 に制限され、補正の利得が消える（Exp030 CaseB と同じ現象）。
- **cpos の限界 (H4)**: 早期停止 c=1 は非負だが FOM が yavg より悪い。max 誤差と分散は別物。
- **setup 償却 (H5)**: crossover K は V-cycle コスト比に極めて敏感（比 ~5.9 → K≈29–321、比 ~7.3 → K≈319–466、比 >6 の中格子では -1）。**数十〜数百フィールドの再利用がなければ最適化 MG の総時間優位は出ない**。
- **総合**: 32×32 非分離バリアでは、正値・高精度フィールドが欲しい場合 **Jacobi 残差補正（正値のまま、FOM 5e8）が MG より実用的**。MG は反復数で勝つが、正値性と setup で負ける。MG の逆転には (a) V-cycle 比の更なる低減（双一次 prolongation/W-cycle/より良い smoother）、(b) 非負制約付き粗補正、(c) setup の大幅な再利用（多数ソース/エネルギー群/フレーム）が必要。

## 4. 失敗・限界・未解決

- **32×32 で MG 補正は有用域全体で負値** → naive は有意バイアス (z=-4.74)。正値修復（floor/damping/cpos）はすべて FOM 利得を失う。
- **固定 floor は大ダイナミックレンジで不適切**（FOM 3–4 桁悪化）。相対的・局所的な floor、非負 MG、log 空間補正は未実装。
- **タイミング変動が大きい**（同日で V-cycle 比 5.93–7.26 @32×32、4.36–7.63 @16×16）。crossover K は実行ごとに 1 桁変わりうる。決定論的な反復数・非負性は安定。
- **2D・単一バリア・ω=0.7/ν=1 固定・最大 32×32**。3D 非分離、64×64、W-cycle/双一次 prolongation、非負 MG は未検証。
- MC は 32×32 のみ（H=50k）。16×16 の正値修復は Exp031 の MC を参照。
- **Jacobi(1e-4) は正値だが FOM 5e8**、真の exact (inf) には遠い。より高精度な正値場（例: Jacobi m=66 で err~1e-6 が正値か？）は今回未評価（m=66 で正値なら FOM さらに改善の可能性）。→ 次実験候補。

## 5. 次のアクション

- 32×32 で Jacobi を m=30→66→128 と進めたときの非負性と FOM（正値のまま高精度化できるか、exact にどれだけ近づくか）。
- 非負制約付き MG（monotone V-cycle / 非負 prolongation / log-domain 補正）の設計と検証。
- V-cycle 比低減（双一次 prolongation、W-cycle、ω/ν tuning）で比 ≲5 を目指し crossover K を数十以下へ。
- 多数フィールド再利用（多数ソース/エネルギー群/フレーム）の実測総時間。
- 64×64・3D 非分離 scaling、大規模 3D total-time crossover。
- 流体/DSMC は Exp013 で D 判定のため当面保留。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\032-positivity-mg-amortization\src\main.cpp" -o "build\exp032.exe"
& "build\exp032.exe"
```

トップレベル CMakeLists に `exp032` を追加済み。seed `baseSeed=20261223` + 手法オフセット、H=50,000。

## 7. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3] <https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 先行実験: Exp031 [../031-optimized-multigrid-scaling/README.md]（最適化 MG scaling）、Exp030 [../030-positivity-preserving-residual/README.md]（正値保持）、Exp029（MG vs Jacobi）、Exp027（支持条件の実証）。
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 本実験でも `web_search` は `502 upstream error`（新規引用の追加なし）。
