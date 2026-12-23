# Exp066 — RR/分割窓の安い有効化判定（pilot maxW vs ρ 余裕）

- 日付: 2026-12-23
- 状態: 完了（3 場 × 2 判定、main は各 50,000 履歴、pilot は各 10,000 履歴 × 2）。
- 分類ラベル: 方向バイアス推定量は **B（不偏推定）**。RR/分割は平均保存で、有効化判定はバイアスを変えない。

---

## 1. 目的と手法

Exp065 で窓（W=f, [0.1,4]）の効果は裾の重さに依存し、maxW/T_ref が 153 の 3D 周期場では var×cost 半減、10.45 の線源場では悪化、1.38 では不発だった。本実験は「窓を有効化する安い判定」を 2 種類試す。

- 対象の 3 場（いずれも m_cert の場）:
  - 3D 16³ xyz 周期（ρ=0.9465、全 50k の maxW/T_ref=153）
  - 2D 64×64（ρ=0.9419、maxW=1.38）
  - 2D 32×32 線源 aScale=2（ρ=0.8223、maxW=10.45）
- 判定 1（pilot）: 独立な pilot 2 回（各 S=5×H=2,000 = 10,000 履歴、analog）の maxW/T_ref が**両方とも θ=30 を超えたら**窓を有効化。pilot のコストは判定の var×cost に計上。
- 判定 2（ρ 余裕）: 停止証明で既に得られている `ρ(m_cert) > 0.93` なら窓を有効化（追加コスト 0）。
- main は S=5×H=10,000 = 50,000 履歴。never（analog）/ always（窓）と各判定の var×cost を比較。

## 2. 結果（生データ `results/exp066-window-activation.txt`）

| case | ρ(m_cert) | pilot maxW/T（2 回） | pilot 判定 | ρ 判定 | never | always | pilot 判定 var×cost（対 never） | ρ 判定 var×cost（対 never） |
|---|---|---|---|---|---|---|---|---|
| 3D 16³ xyz 周期 | 0.9465 | 28.5, 39.6 | **no** | **yes** | 2.044e-05 | 1.550e-05 | 2.86e-05（0.71） | **1.55e-05（1.32）** |
| 2D 64×64 | 0.9419 | 1.14, 1.13 | no | yes | 4.588e-22 | 4.59e-22 | 6.43e-22（0.71） | 4.59e-22（1.00） |
| 2D 32×32 線源 aScale=2 | 0.8223 | 8.69, 13.3 | no | **no** | 3.728e-27 | 4.08e-27 | 5.22e-27（0.71） | **3.73e-27（1.00）** |

- **pilot 判定は失敗**: 10k 履歴の maxW は 28–40 で、全 50k の 153 を大きく過小評価する（重い裾では max が H とともに伸びる）。唯一窓が効く 3D 場で「no」と判定してしまう。
- **pilot のコスト（main の 40%）が大きい**: 仮に判定が完璧でも、3D 場の利得 1.32 倍は 1.32/1.40 = 0.94 倍に目減りする。
- **ρ 判定は無料で有効**: ρ は停止証明が既に計算している。3D 場で有効化して利得 1.32 倍、64×64 では有効化するが窓が中立（1.00）、線源場では無効化して悪化（0.91 倍）を避ける。
- 全 main 実行で mean は T_src と整合（|z|≤2.8。線源場 analog の z=−2.80 は境界的だが 3σ 以内）。

## 3. 解釈

- **窓の有効化は ρ の余裕で決めるのが良い**: ρ→1 で二次モーメント（分散）が発散し裾が重くなるため、ρ が 1 に近い場ほど分割が効く。ρ は停止則の副産物としてタダで得られる。
- **pilot maxW は判定に使えない**: (i) H 依存的で全実行の max を予測しない、(ii) それ自体が高コスト。
- 閾値 0.93 は 3 点（0.9465: 有効、0.9419: 中立、0.8223: 有害）で弱くしか制約されず、(0.82, 0.94) のどの値でも同じ結論になる。0.93 は保守側。

## 4. 失敗・限界・未解決

- **pilot-based 判定は失敗**（3D 場で誤判定 + コスト過大）。
- ρ 判定の閾値 0.93 は 3 点での経験値で、過適合の可能性がある。64×64（ρ=0.9419）でも有効化するが窓は中立で、ρ だけでは「効く/効かない」を完全には分けない。
- 3 場のみ。窓設定は W=f [0.1,4] 固定。
- var×cost は重い裾のため標本不確かさが大きい。
- 実時間の総コストは測っていない（var×cost で近似）。

## 5. 次のアクション

- ρ 判定をより多くの場（中間の ρ）で検証し、閾値の根拠を固める。
- 窓の有効化を停止則の出力として自動化（m_stop と同時に ρ が得られる）。
- 窓のパラメータ（α, β）を ρ に応じて適応化。
- PR #3 リベース後レビュー。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\066-window-activation\src\main.cpp" -o "build\exp066.exe"
& "build\exp066.exe"
```

トップレベル CMakeLists に `exp066` を追加済み。実行時間は約 9 秒。main seed は Exp042 と同じ `20261223 + 101·(si+1)`、pilot seed は `777 + 1000·(pi+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp058 [../058-distributed-source-absorption/README.md]、Exp062 [../062-periodic-3d-mc/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp064 [../064-rr-window-approximate/README.md]、Exp065 [../065-rr-window-fields/README.md]。
- PR #3（抽象二択過程の支持と二次モーメント）: https://github.com/lagmajin/nuclear-transport-research/pull/3。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
