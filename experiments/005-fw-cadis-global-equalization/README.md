# Exp005 — FW-CADIS 的「大域的均一相対誤差」の 1D 多検出器検証

- 日付: 2026-12-23
- 状態: 完了（H=200,000 根履歴、overflow=0）。FW-CADIS の本来の主張（全領域/多応答の相対誤差均一化）を 1D 2 検出器で検証。
- 分類ラベル: 全手法 **B（不偏推定）**（WW-CADIS-left の右検出器は退化 `meanR≈0`、z=inf で無効）。決定論的三項対角参照解は **A**。

---

## 1. 目的

Exp002/003 で CADIS/weight window の中核（局所重要度 `I=T`）と raw `T/Φ` の D を検証した。FW-CADIS の本来の主張は「前進フラックスで随伴源を逆重み付けし、領域全体の相対誤差を均一化する」こと。これを 1D の 2 検出器（右脱出=透過、左脱出=反射）で検証し、(1) 単一検出器 CADIS（右/左）の多検出器挙動、(2) naive な global 重要度 `(T+R)/2`、(3) 正則化された FW 重要度（随伴解 with source `1/Φ`）を比較する。CG 側の ADRRS [R6] は局所重要度寄りであり、画像適応サンプリングはオンライン誤差指標を使う。FW-CADIS 型の前進+随伴ハイブリッドが CG で未開拓かは [P4] で未確認（検索 502）。

## 2. モデルと参照解

Exp002 と同じ不均質 1D スラブ（`L=16`, a=0.05/0.20/0.05, 源ノード 3）。2 検出器:

- 右脱出（透過）確率 `T_ref = T_3 = 0.000903`（随伴 `T_0=0, T_{L+1}=1`）。
- 左脱出（反射）確率 `R_ref = R_3 = 0.356525`（随伴 `R_0=1, R_{L+1}=0`）。
- 吸収確率 `A_ref = 1 - T - R = 0.642572`。

両方とも三項対角直接解。各根は右脱出で右スコア `w`、左脱出で左スコア `w` を加算（IC/WW は吸収を抑制するが、期待値は `T`/`R` で不偏）。

重要度バリエーション:

- `I=T`（CADIS 右検出器）、`K=T[source]`
- `I=R`（CADIS 左検出器）、`K=R[source]`
- `I=(T+R)/2`（naive global、前進重みなし）、`K=I[source]`
- `I=Ψ`（FW-smooth: 随伴解 with source `1/Φ`）、`K=Ψ[source]`。`Φ` は源注入の前進フラックス。`Ψ` は `1/Φ` を随伴グリーン関数で平滑化したもので、raw `T/Φ` の極端なピークを避ける。

## 3. 不偏性

各検出器のスコアは対応する脱出確率の不偏推定量（IC の期待スコア `w T_i` / `w R_i` は Exp001 と同様）。RR/分割は Exp002 §3 と同様に重みを保存するため、**I の選択に依らず** 各検出器の平均は `T_ref`/`R_ref` に一致する。重要度は分岐制御にのみ影響する。

## 4. 数値結果（H=200,000、生データ `results/exp005-H200000.txt`）

`T_ref=0.000903`, `R_ref=0.356525`。`relErr = SE/mean`、`unif = relErr_R/relErr_L`（1.0 に近いほど均一）。FOM は検出器あたり `mean²/(SE²·sec)`。

| method | meanR | SE_R | z_R | meanL | SE_L | z_L | relR | relL | unif | coll/root | us/root | FOM_R | FOM_L |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Analog | 0.001000 | 0.000071 | +1.37 | 0.356655 | 0.001071 | +0.12 | 0.0707 | 0.00300 | 23.53 | 9.03 | 0.123 | 8,154 | 4.52M |
| ImplicitCapture | 0.000901 | 0.000015 | -0.13 | 0.355588 | 0.000761 | -1.23 | 0.0166 | 0.00214 | 7.76 | 42.28 | 0.279 | 64,942 | 3.91M |
| WW-CADIS-right | 0.000890 | 0.000006 | -2.09 | 0.358123 | 0.002287 | +0.70 | 0.00688 | 0.00639 | **1.08** | 27.52 | 0.342 | 309,059 | 358,550 |
| WW-CADIS-left | ~0.000000 | — | inf | 0.357022 | 0.000983 | +0.51 | 0 | 0.00275 | 0 | 7.82 | 0.118 | 0 | 5.58M |
| WW-naive-global | 0.000999 | 0.000093 | +1.04 | 0.358077 | 0.000977 | +1.59 | 0.0928 | 0.00273 | 34.04 | 7.90 | 0.118 | 4,923 | 5.71M |
| WW-FW-smooth | 0.000910 | 0.000009 | +0.76 | 0.356151 | 0.001768 | -0.21 | 0.0102 | 0.00496 | 2.06 | 16.17 | 0.200 | 240,371 | 1.02M |

checks: Analog/IC/WW-CADIS-right/WW-naive-global/WW-FW-smooth は両検出器とも `|z|≤3` で整合。WW-CADIS-left の右検出器は `meanR≈0`、`z=inf`（退化、無効）。

## 5. 解釈

- **WW-CADIS-right が最良の均一化**: `unif=1.08`（右 relErr 0.00688 vs 左 0.00639）と FOM_R 309k。右検出器最適化の窓が左検出器の分散も同時に制御した（RR が低重要領域の徘徊を早期終了し、分割が高重要領域を細分化する構造の副作用）。
- **WW-CADIS-left は右検出器を餓死させる**（`meanR≈0`, z=inf）: 単一検出器重要度は他の検出器を破壊する。多検出器問題では単一検出器 CADIS をそのまま使うと D（無効）になる。
- **WW-naive-global `(T+R)/2` は明確に悪い**: 右 relErr 0.093（analog 0.071 より悪化）、unif 34.0。重要度を単純平均すると希少検出器の分散低減が失われる。重要度の設計が支配的。
- **WW-FW-smooth（随伴 with source `1/Φ`）は unbiased・well-behaved だが CADIS-right に及ばない**: FOM_R 240k（CADIS-right 309k より低い）、unif 2.06（CADIS-right 1.08 より悪い）。raw `T/Φ` の D（Exp003 の runaway）は、随伴解で平滑化することで消失した（coll 16.17、us 0.200、overflow 0）—FW-CADIS の**実装**は可能。しかし**大域的均一化の優位性**はこの 1D 2 検出器玩具では示されなかった。FW-CADIS の本来の利点は 2D 多検出器・遮蔽ジオメトリで発揮されると考えられる。
- **IC** は右 relErr を analog の 0.071 → 0.0166 に改善するが、左 relErr は 0.0030 → 0.00214 と微改善にとどまり、unif 7.76。窓なし IC では希少検出器の分散低減が不十分。

## 6. 失敗・限界・未解決

- **FW-CADIS の大域的優位性は未実証**: 正則化 FW（WW-FW-smooth）は unbiased・well-behaved だが、CADIS-right の unif 1.08 / FOM_R 309k に及ばなかった。naive global は明確に悪い（unif 34）。FW-CADIS の CG 転用の主張（大域的均一相対誤差）は 1D 2 検出器では支持されず、2D 多検出器・遮蔽問題で再検証が必要。raw `T/Φ` は D（Exp003 runaway）。
- **WW-CADIS-left の右検出器餓死**（meanR≈0, z=inf）: 単一検出器重要度を多検出器問題にそのまま使うと他の検出器が破壊される。多検出器では応答重み付きの重要度（FW-CADIS）または複数検出器の和が必要。
- **随伴求解コスト**: FOM は MC 履歴あたりの時間のみ。end-to-end では前進+随伴 solve のコストを含める必要がある。
- **CLT/歪み**: RR ブーストによる歪み。H=200k と z チェックは被覆を支持。
- **1D 玩具モデル・2 検出器**: 実際の CADIS/FW-CADIS は 3D 多群・遮蔽ジオメトリで有用。CG 側の新規性確認 [P4] は検索障害で未完。

## 7. 次の研究方向

- **Exp006 候補 A**: 2D 格子モデルで FW-CADIS の空間的均一化を検証（1D では示されなかった優位性が 2D で出るか）。
- **Exp006 候補 B**: source biasing（CADIS biased source）+ weight window の組合せで深浸透（T~9e-4）の希少事象性を改善。方向バイアス（Exp003/004）と組み合わせる。
- **Exp006 候補 C**: トラッキング（残差比/重み付きデルタ）+ 随伴窓の組合せ（レンダリング体積分野）。
- **Exp006 候補 D**: 流体/DSMC（長期・高リスク）。

## 8. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++、標準 C++17）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\005-fw-cadis-global-equalization\src\main.cpp" -o "build\exp005.exe"
& "build\exp005.exe"
```

トップレベル CMakeLists に `exp005` サブディレクトリを追加済み。seed `baseSeed=20261223` + 手法オフセット、H=200,000。overflow=0（CAP=1024 安全帽不発）。

## 9. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3]（hrcak 全文・参考文献で確認）<https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 追加リトライも `web_search` 502 で阻塞。
