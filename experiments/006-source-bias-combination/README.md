# Exp006 — CADIS 源バイアス + 方向バイアス + weight window の組合せ（深浸透 VR）

- 日付: 2026-12-23
- 状態: 完了（H=200,000 根履歴、overflow=0）。CADIS の源バイアス（biased source sampling）と方向バイアス・窓の組合せを検証。
- 分類ラベル: 全 6 手法 **B（不偏推定）**。決定論的三項対角参照解は **A**。

---

## 1. 目的

Exp003/004 で方向バイアス（指数変換）が最高 FOM を示したが、源バイアス（CADIS biased source）は未実装だった。本実験では (1) 源を左領域（ノード 1–5）に分布させ、随伴重要度で源をバイアスする CADIS 源バイアスを実装し、(2) 源バイアス単独・方向バイアスとの組合せ・窓との組合せの効率を比較し、(3) 粗い随伴での不偏性を確認する。深浸透（T~1e-3）に対する源バイアスの効果を検証する。

CG 側ではパスガイディング [R8] が源/方向重要度サンプリングを担う。本実験は CADIS の源バイアス + 重み窓 + 方向バイアスの一貫した組合せの厳密性検証であり、新規性は主張しない。

## 2. モデルと参照解

- 左領域ノード 1–5 に一様分布する源（`P_i=1/5`）、右境界への透過確率を推定。
- 領域 a: 1–5: 0.05、6–11: 0.20、12–16: 0.05（Exp002/003/004 と同じ）。
- 参照 `T_src = (1/5) Σ_{i=1}^5 T_i = 0.001000`（随伴解の平均）。`T_i` はノード `i` からの透過確率（三項対角）。

源バイアス: 随伴重要度 `I_i` に比例して源ノードをサンプル（`q_i = I_i / Σ I_j`）、重み `w0 = P_i/q_i = ΣI_j/(5 I_i)`。CADIS 源バイアスの基本形。`I` が exact T のとき SourceBias-exact、`I=i/(L+1)` のとき SourceBias-approx。

## 3. 手法

1. **Analog**: 一様源、吸収終端、等方方向。
2. **ImplicitCapture**: 一様源、暗黙的捕獲。
3. **SourceBias-exact**: バイアス源（`I=T`）、暗黙的捕獲、等方方向、窓なし。
4. **SourceBias+DirBias**: バイアス源 + 随伴駆動方向バイアス（`q=I_{pos+1}/(I_{pos-1}+I_{pos+1})` クリップ）、窓なし。
5. **SourceBias+DirBias+WW**: バイアス源 + 随伴駆動方向バイアス + 窓 `I=T`。
6. **SourceBias-approx**: バイアス源（`I=i/(L+1)`、粗い）、暗黙的捕獲、等方方向、窓なし。

## 4. 不偏性の証明

- **源バイアス**: バイアス源分布 `q_i` でサンプルし重み `w0=P_i/q_i` を付ける。期待スコアは `Σ_i q_i (P_i/q_i) T_i = Σ_i P_i T_i = T_src`。I の選択に依存しない（q_i>0 が必要）。**B（不偏）**。
- **方向バイアス**: Exp004 と同様、期待重み `s` を保つ。**B**。
- **窓（RR/分割）**: Exp002 §3 と同様、平均保存。**B**。
- **組合せ**: 源バイアス・方向バイアス・窓はすべてアナログ遷移（生存 `s`、方向 1/2）の重要度サンプリング/平均保存操作であり、補正が正しければ不偏性は合成される。近似 I は効率のみを変える（不偏性は保たれる）。

## 5. 数値結果（H=200,000、生データ `results/exp006-H200000.txt`）

`T_src=0.001000`。SE は根スコアの標本分散に基づく平均の標準誤差、`z=(mean-T_src)/SE`、FOM=`mean²/(SE²·sec)`。

| method | mean | SE | z | coll/root | rrKill | rrSurv | splitEv | daug/root | us/root | FOM |
|---|---|---|---|---|---|---|---|---|---|---|
| Analog | 0.000990 | 0.000070 | -0.14 | 7.84 | 0 | 0 | 0 | 0.000 | 0.114 | 8,691 |
| ImplicitCapture | 0.000995 | 0.000017 | -0.28 | 40.12 | 0 | 0 | 0 | 0.000 | 0.350 | 50,388 |
| SourceBias-exact | 0.000980 | 0.000016 | -1.26 | 48.96 | 0 | 0 | 0 | 0.000 | 0.424 | 44,585 |
| SourceBias+DirBias | 0.001000 | <5e-7 | +0.35 | 28.34 | 0 | 0 | 0 | 0.000 | 0.352 | 240,739,208 |
| SourceBias+DirBias+WW | 0.001000 | <5e-7 | +1.10 | 28.30 | 0 | 0 | 0 | 0.000 | 0.383 | 228,104,878 |
| SourceBias-approx | 0.001017 | 0.000016 | +1.06 | 47.41 | 0 | 0 | 0 | 0.000 | 0.413 | 48,585 |

判定（`|z|≤3`）: 全 6 手法が `T_src` と整合。SourceBias+DirBias と SourceBias+DirBias+WW の SE は 6 桁分解能以下（推定 ~2.4e-7）。

解釈:

- **SourceBias+DirBias が最高効率**: FOM 2.41e8、SE ~2.4e-7、coll/root 28.3。Exp004 の DirBias-adjoint（1.97e8）を上回る。源バイアス（スタート位置の重要度サンプリング）と方向バイアス（歩行の重要度サンプリング）の組合せが、希少事象分散をさらに下げる。
- **SourceBias+DirBias+WW は FOM がやや低下**（2.28e8 vs 2.41e8）: 方向バイアス単独で十分に分散が下がっており、窓のオーバーヘッドが上回る（Exp003/004 と同様の傾向）。窓を加える利点はこのモデルでは小さい。
- **SourceBias-exact 単独は IC よりやや悪い**（FOM 44.6k vs 50.4k、SE 1.6e-5 vs 1.7e-5）: 源バイアス単独では FOM が IC を下回る。源領域がすでに低吸収（a=0.05）で一様なため、源位置のバイアス効果が限定的。SourceBias-approx も同程度（48.6k）。**源バイアス単独はこのモデルでは弱い**。
- **SourceBias-approx は不偏（z=1.06）**: 粗い随伴でも源バイアスの不偏性は保たれる（平均保存 `Σ P_i T_i`）。効率は exact と近い（48.6k vs 44.6k）。
- **方向バイアスが主役**: SourceBias-exact（44.6k）から SourceBias+DirBias（2.41e8）への飛躍は方向バイアスによるもの。源バイアスは方向バイアスと組み合わせて初めて大きな効果を発揮する（組合せの相乗効果）。

## 6. 失敗・限界・未解決

- **源バイアス単独は IC よりやや悪い**（FOM 44.6k vs 50.4k）: 源領域が低吸収・一様なため、源位置のバイアス効果が限定的。源領域が不均質・深部にまたがる場合（例: 体積光源、分布源）では効果が大きくなる可能性がある。このモデルでは方向バイアスが主役。
- **窓の追加は FOM をやや下げる**（2.28e8 vs 2.41e8）: 方向バイアス単独で十分に分散が下がっており、窓の RR/分割オーバーヘッドが上回る。窓は方向バイアスと組み合わせる意味がこのモデルでは薄い。
- **随伴解は oracle（exact T）**: 実 CADIS では S_N 等の近似随伴を使う。Exp004-approx と本実験の SourceBias-approx がその影響を部分的に示した（FOM ~45-49k vs exact+dirbias 241M）。end-to-end では決定論求解コストと近似随伴誤差を含める必要がある。
- **CLT/歪み**: SE 極小（~2.4e-7）のため z が seed 変動に敏感。H=200k は deep penetration の希少事象に対して十分とは言えない。
- **1D 玩具モデル**: 2D・多群・実ジオメトリへの拡張は未着手。

## 7. 次の研究方向

- **Exp007 候補 A**: 2D 格子モデルで窓・方向バイアス・源バイアスの空間的挙動を検証。1D では示されなかった空間的効果が出る可能性。
- **Exp007 候補 B**: source biasing の効果が大きい条件（不均質・深部にまたがる分布源）での検証。
- **Exp007 候補 C**: トラッキング（残差比/重み付きデルタ）+ 随伴窓の組合せ（レンダリング体積分野）。
- **Exp007 候補 D**: 流体/DSMC（長期・高リスク）。

## 8. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++、標準 C++17）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\006-source-bias-combination\src\main.cpp" -o "build\exp006.exe"
& "build\exp006.exe"
```

トップレベル CMakeLists に `exp006` サブディレクトリを追加済み。seed `baseSeed=20261223` + 手法オフセット、H=200,000。overflow=0（CAP=1024 安全帽不発）。

## 9. 出典

- ADRRS [R6] <https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm>, DOI <https://doi.org/10.1145/2897824.2925912>
- CADIS [R1]、FW-CADIS [R2][R3]（hrcak 全文・参考文献で確認）<https://hrcak.srce.hr/en/file/293970>
- パスガイディング [R8] <https://jannovak.info/publications/PathGuide/index.html>
- 検索失敗・要一次確認 [P1] DSA、[P4] FW-CADIS-in-rendering 新規性: [../../docs/references.md](../../docs/references.md) §C/§D。2026-12-23 追加リトライも `web_search` 502 で阻塞。
