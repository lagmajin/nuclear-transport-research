# nuclear-transport-research

原子力工学・放射線輸送分野で発展した数学的手法・高速化技術を、CG・レンダリング・流体シミュレーションに転用する研究リポジトリ。

随伴輸送、Weight Windows、CADIS、FW-CADIS、DSA、Implicit Capture、決定論的輸送法、分散低減法などを調査し、これらに限定せず有望な技術を自律的に探索する。既存 CG 分野で普及していない技術、異なる手法の組合せ、新しい数学的な計算省略手法の考案を重視する。数学的証明・誤差上界・数値検証・既存手法との性能比較を行い、**厳密同値・不偏推定・近似** を明確に区別する。C++17 を優先し、将来的な CUDA・HLSL 移植を考慮する。外部論文は出典と URL を記録し、検索できなかった場合はその理由を残す。研究結果は実験ごとに整理し、失敗や未解決課題も記録する。

## 区別規則（最重要）

- **A. 厳密同値**: 方程式・測度・推定子が数学的に同一。
- **B. 不偏推定**: 正しい重み・尤度比・RR ブースト・等重分割の補正により期待値が不変。近似随伴は効率にのみ影響し、補正が正しければ不偏性は保たれる。
- **C. 近似・バイアス**: 補正欠落、クランプ、早期打ち切り、決定論的離散化誤差など。意図的近似と誤りは区別する。

FOM（分散・時間の効率指標）は不偏推定に対してのみ意味があり、バイアスのある手法は bias/z で判定する。

## ディレクトリ構成

```
docs/
  01-survey.md        # 手法サーベイ、A/B/C 分類、重複判定、有望な組合せ（仮説）
  02-roadmap.md       # 実験バックログと継続方針
  03-second-moment-thread.md # 二次モーメント・停止則・分散制御スレッドのまとめ
  references.md       # 出典・URL・一次/二次/要確認・検索失敗ログ
experiments/
  README.md           # 実験管理ルール
  _template/README.md # 実験雛形
  001-implicit-capture-rr/  # 完了: 暗黙的捕獲/RR/補正欠落バイアスの検証
    src/main.cpp
    results/
```

## 現在の状況

- **Exp034** の補助検証は [支持と二次モーメント](experiments/034-support-and-second-moment/README.md) を参照。抽象過程では正値混合だけで分散は保証されない。


- **Exp001 完了（2026-12-23, H=2,000,000）**: 1D スラブ輸送でアナログ・暗黙的捕獲・IC+RR が解析参照解 `T_ref=0.037866` と `|z|≤2` で整合。重み補正を外した対照は吸収なしギャンブラー値 `0.461538` に一致し強いバイアス（z≈1202）。IC+RR は衝突数 42→25、FOM 改善。初回 H=400k で IC+RR の z=-2.71（95% CI がわずかに参照解を外れる）を H=2M で収束確認した経緯も記録。詳細は `experiments/001-implicit-capture-rr/README.md`。
- **文献調査**: CADIS [Wagner & Haghighat 1998]、FW-CADIS [Wagner/Blakeman/Peplow 2007; Wagner/Peplow/Mosher 2014]、ADRRS [Vorba & Křivánek, ACM TOG 2016]、残差比トラッキング [Novák/Selle/Jarosz, TOG 2014]、パスガイディング、ゼロ分散理論、ORNL ハイブリッド法などの書誌・URL を `docs/references.md` に記録。
- **重要な重複判定**: 随伴重要度による weight window・RR/分割・ゼロ分散理論の核→CG 橋渡しは ADRRS が既に実施済み。「CADIS/窓/随伴 RR&S を CG に新規導入する」という主張は行わない。新規性の候補は FW-CADIS 的大域的均一誤差、決定論ハイブリッド/DSA 的前処理、トラッキングとの組合せ、流体/DSMC 橋渡しに絞り、専用 related-work と証明・数値検証の後に主張する（`docs/01-survey.md` §4–§5、`docs/02-roadmap.md`）。
- **検索障害**: `web_search` の 502、arXiv HTML の 504、ORNL の 521 により DSA/暗黙的捕獲専用一次/DSMC/FW-CADIS-in-rendering 新規性確認が一部未了。理由と回避策・取得 URL は `docs/references.md` §C/§D。

## ビルドと実行

検証済み（Windows + MSYS2 UCRT64 g++、標準 C++17 のみ）:

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
& "C:\msys64\ucrt64\bin\g++.exe" -std=c++17 -O2 -Wall -Wextra -Wpedantic `
  -static-libgcc -static-libstdc++ `
  "experiments\001-implicit-capture-rr\src\main.cpp" -o "build\exp001.exe"
& "build\exp001.exe"
```

トップレベルと実験ディレクトリに CMakeLists も同梱（CMake は `C:\Program Files\CMake\bin\cmake.exe`、MSVC 18 Community も導入済み。`cl` は PATH 上にないため vcvars 経由が必要）。CUDA/HLSL 移植は未着手だが、状態遷移を RNG/パラメータから分離した pure な関数構造で移植しやすい形にしている。

## 継続的な研究・コミット・プッシュ

実験単位で証明・数値検証・失敗記録・出典を整えてコミットする。ロードマップは Exp000（文献フォローアップ）→ Exp002（2D 随伴窓/分割の再現検証）→ Exp003（FW-CADIS 的大域化、新規性確認後）→ Exp004/005/006 の順。現在このリポジトリには git リモートが未設定（`git init` 済み、`git remote -v` は空）。リモート URL が提供され次第 `git remote add origin <url>` とプッシュを行う。
- **Exp067 (2026-12-24)**: Exp066 の窓有効化則を2D 32×32線源、吸収倍率6条件で再検証。m=160 の rho(M2)=0.7895–0.9406<1。rho>0.93 は1件を有効化したが、窓あり/なし var×cost は全件同一で利得なし。pilot maxW判定は全件OFFで40%費用を使い、効率0.71倍。初回 m=63 では3条件が rho≥1 で比較不適切、m=160 に直して再実行。rho単独の汎用有効化則は未支持。詳細は `experiments/067-window-activation/README.md`。
- **Exp068 (2026-12-24)**: 3D 16³ xyz 周期場で m=24..48 を掃引し、q clampを除いた平均保存RR/分割の窓効果を再評価。rho(M2)=0.8779–0.9465、min q≥0.0255、support fail=0。窓のvar×cost利得はm24/26/28で1.32/1.08/1.15倍、m32以降は中立。**rho>0.93 は利得3例中2例を見逃し、一般閾値にはならない**。pilot判定は全件外し、40%費用で効率0.71倍。rho≈0.91を候補とするが同一モデル内の探索値であり、別形状で固定検証が必要。詳細は `experiments/068-window-rho-sweep/README.md`。
- **Exp069 (2026-12-24)**: 3D 16³ xyz周期、barrier x=6/10/14、m=26/28の6条件を追加検証。rho=0.915–0.937、min q≥0.0262、支持違反0。窓のvar×cost改善は1.02–1.27倍と小さく、rho>0.93 は1/6件のみON（そのケースも1.05倍）、pilotは全件OFFで費用込み0.71倍。**Exp068の候補rho≈0.91は再現されず、rho単独の閾値則を停止**。詳細は `experiments/069-window-rho-shapes/README.md`。
- **Exp070 (2026-12-24)**: 3D 16³ periodic m=26で窓幅を比較。alpha=0.05/0.1/0.2, beta=4は探索seedで同じ1.08倍。beta=4は独立3 seedでも1.08/1.19/1.02倍で改善方向が一致。beta=2は0.90/1.06/0.88倍と不安定。min q=0.02627/support fail=0。窓幅効果は主にbetaに見えるが、同一場3 seedに限る。次はm=24/28へ外部検証。詳細は `experiments/070-window-width-sweep/README.md`。
- **Exp071 (2026-12-24)**: beta=4をm=24/26/28で3独立seed検証。var×cost利得はm24: 1.12–1.26倍、m26: 1.06–1.17倍、m28: 1.00–1.10倍（9件中8件改善、1件は中立）。beta=2は探索seedで0.92–0.99倍。min q≥0.0255、支持違反0、|z|<2.5。beta=4はこの3D周期場で再現したが、別媒質では未確認。詳細は `experiments/071-window-width-fields/README.md`。
- **Exp072 (2026-12-24)**: 3D 16³周期場で線源を x=1,y=8..24,z=1 に変更。m=24/26/28、beta=4窓を比較。min q≥0.0255、支持違反0、全|z|<0.4。窓が作動せずvar×cost gainは全て1.00倍。pilot全件不発。**Exp071のbeta4利得は今回の面線源には移らず、source依存**。詳細は `experiments/072-window-source-robustness/README.md`。
- **Exp073 (2026-12-24)**: 3D 16³周期、m=26で点源x=4/8/12を比較。beta=4窓のvar×cost利得は1.01–1.03倍（Exp071中心源1.06–1.17倍から縮小）。rhoは全て0.9282でsource非依存、min q=0.02627、support fail=0、|z|<1.8。pilot判定は不発。窓の小さな統計効率差が総時間で残るか、次に測定する。詳細は `experiments/073-window-source-position/README.md`。
- **Exp074 (2026-12-24)**: Exp073のm=26 point-source3点でsetup込み同一1%相対誤差時間を実測/外挿。window setup（m Jacobi+M2+rho）21.9–23.9ms、windowなし総時間0.126–3.96ms、windowあり22.1–27.8ms。窓のvar×costは1–3%改善したが単発query総時間は120×/7×/190×悪化。HはMC分散から外挿、wall-clockは単一試行。複数sourceでsetupを再利用する償却を次に検証。詳細は `experiments/074-window-total-time/README.md`。
- **Exp075 (2026-12-24)**: Exp074実測値から同一fieldを再利用するK source queryのbreak-evenを算出。source x=4は1,579 query、x=12は7,855 queryでsetup償却、x=8はwindow per-queryが遅くbreak-evenなし。単発sourceでは常にwindowが遅い。MC外挿と単発setup計時に基づく。詳細は `experiments/075-window-setup-amortization/README.md`。
- **Exp076 (2026-12-24)**: 3D periodic deterministic setup (Jacobi m=2L + M2 + rho), 5 repeats per L. L=16/20/24 setup mean 31.5/85.0/155.3ms; N grew 3.4× while setup grew 4.9×. min q≥0.0273, support failures=0. Dense solves and MC excluded, so no total-time conclusion. Detail: `experiments/076-window-setup-scaling/README.md`.
