# Exp069 — 複合有効化判定の走査ループへの自動統合（2D 32×32/64×64）

- 日付: 2026-12-24
- 状態: 完了（2D A/B/C × 32×32/64×64、各 variant 50,000 履歴）。
- 分類ラベル: **ρ の判定は A 相当の厳密計算**（Collatz–Wielandt 両側不等式）。方向バイアス推定量は **B（不偏推定）**。判定則の評価は経験的ヒューリスティック。

---

## 1. 目的と手法

Exp068 で「`ρ>0.90 かつ m≥1.25·m_pos`」という複合判定が 3D 周期ラダーで完全一致した。本実験はこれを **証明付き走査ループに自動で組み込み**、2D 32×32/64×64 の A/B/C で end-to-end のコスト・便益を always/never 窓と比較する。

- 走査: 2D 証明付き則（delay 1.25×、間隔 ×1.25、probe 40（直前上界 <1.20）、accept 条件 `ρHigh≤0.95`）。
- accept 後、判定用に ρ の両側上界を 1% ギャップまで追加反復して締める（`ρLow` を使う保守的判定）。そのコストも記録。
- 判定: `ρLow > 0.90 かつ m_cert ≥ 1.25·m_pos` なら窓（W=f [0.1,4]）を有効化。
- 比較: never（窓なし）/ always（窓）/ criterion（判定に従う）。指標は var×cost（50k）と regret = criterion / min(never, always)。

## 2. 結果（生データ `results/exp069-auto-activation-2d.txt`）

| case | m_pos | m_cert | 締めた区間 | 締めコスト（反復） | activate | maxW/T | vc never | vc always | vc criterion | regret |
|---|---|---|---|---|---|---|---|---|---|---|
| 2D 32×32 A | 32 | 79 | [0.9143, 0.9235] | 439 | yes | 1.718 | 2.769e-12 | 2.769e-12 | 2.769e-12 | 1.000 |
| 2D 32×32 B | 32 | 79 | [0.9137, 0.9229] | 490 | yes | 1.568 | 1.031e-11 | 1.031e-11 | 1.031e-11 | 1.000 |
| 2D 32×32 C | 32 | 79 | [0.9144, 0.9235] | 403 | yes | 2.033 | 2.913e-12 | 2.913e-12 | 2.913e-12 | 1.000 |
| 2D 64×64 A | 64 | 157 | [0.9325, 0.9419] | 883 | yes | 1.275 | 4.442e-22 | 4.442e-22 | 4.442e-22 | 1.000 |
| 2D 64×64 B | 64 | 157 | [0.9326, 0.9419] | 901 | yes | 1.214 | 1.774e-21 | 1.774e-21 | 1.774e-21 | 1.000 |
| 2D 64×64 C | 64 | 157 | [0.9326, 0.9419] | 850 | yes | 1.177 | 4.208e-22 | 4.208e-22 | 4.208e-22 | 1.000 |

- **判定は 6/6 で activate**（真の ρ は 0.923 / 0.942、m_cert ≈ 2–2.5·m_pos）。m のガードは実際の停止点では常に満たされる。
- **窓は 6/6 で不発**: 停止場の maxW/T は 1.18–2.03 で β=2 以下（ほぼ全経路で分割/RR が起きない）。そのため never / always / criterion の MC は同一の値になった。
- **regret は全ケース 1.000**: 判定は無害（良くも悪くもしない）。
- **締めコストは 403–901 反復**（m_cert の 5–6 倍）。ただし `ρHigh>0.90`（上限のみ、無料）を使えば同じ判定になる（停止時の上界は ≈0.95）。

## 3. 解釈

- 2D の停止場は裾が軽く、窓の余地がない。判定則は正しく activate するが、効果はゼロ。**窓の便益は 3D 周期の重い裾（maxW=153）に限られる**という Exp065–068 の結論と整合する。
- `ρLow>0.90` の保守的判定は 1% ギャップまで締めるコストがかかるが、`ρHigh>0.90`（無料）と同じ結論になる。厳密性が必要な場合以外は上限のみで十分。
- `m≥1.25·m_pos` のガードは、実際の停止点（m_cert ≥ 2·m_pos）では自動的に満たされる。Exp068 の m_pos 異常ケースを除くためのガードとしては妥当だが、停止点だけを見る限り冗長。

## 4. 失敗・限界・未解決

- **2D では end-to-end の便益がゼロ**（窓が不発）。効果が確認できたのは 3D 周期のみ。
- 締めコスト（403–901 反復）は無視できない。上限のみの判定で代替できる。
- 2D 32²/64² の A/B/C のみ。分布源・周期 2D は未検証。
- var×cost は 50k 履歴の重い裾の不確かさを含む（今回は窓が不発のためばらつきなし）。

## 5. 次のアクション

- 3D 周期停止場（m_cert=24、maxW=153）で判定付きの end-to-end 比較（窓の便益が実測できる唯一のケース）。
- 上限のみの判定（無料）を標準化し、締めは必要時のみ。
- 周期 2D・分布源への適用。
- 窓パラメータ（β）を停止場の maxW/T に応じて適応化。

## 6. 再現方法

検証済み（Windows + MSYS2 UCRT64 g++ 16.2.0、標準 C++17、warning-free）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\069-auto-activation-2d\src\main.cpp" -o "build\exp069.exe"
& "build\exp069.exe"
```

トップレベル CMakeLists に `exp069` を追加済み。実行時間は約 1.4 秒。seed は Exp042 と同じ `20261223 + 101·(si+1)`。

## 7. 出典

- **GitHub Issue #2**（残差・二次モーメント方針の提案元）: https://github.com/lagmajin/nuclear-transport-research/issues/2
- 先行実験: Exp041 [../041-second-moment-equation/README.md]、Exp046 [../046-integrated-stopping-rule/README.md]、Exp047 [../047-certified-scan-loop/README.md]、Exp063 [../063-rr-splitting/README.md]、Exp065 [../065-rr-window-fields/README.md]、Exp068 [../068-window-activation-guard/README.md]。
- ADRRS [R6] https://cgg.mff.cuni.cz/~jaroslav/papers/2016-adrrs/index.htm, DOI https://doi.org/10.1145/2897824.2925912
- CADIS [R1]、FW-CADIS [R2][R3] https://hrcak.srce.hr/en/file/293970
