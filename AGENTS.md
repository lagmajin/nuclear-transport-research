# AI Agent 基本ルール（このリポジトリ）

このリポジトリで作業する AI エージェントは、以下を基本ルールとして従う。

## 研究の厳密さ

- 数値結果は必ず生データ (`results/`) と README を一致させ、数学的根拠・誤差/CI・既存手法との比較を示す。
- **A 厳密同値 / B 不偏推定（正しい重み・尤度比・RR ブースト補正）/ C 近似・バイアス** を明確に区別する。FOM は不偏推定に対してのみ意味がある。
- 不偏性の主張は MC 検証で `|z| ≤ 3`、非負性は `min(I) > 0` / `nonpos = 0`、サンプリングの支持条件は正ペイオフ領域の全ノードで `q > 0` を確認する。
- 前処理込み同一精度総実行時間 (`T = setup + H_needed × us/root`) を既存手法と比較する。
- 失敗・負の結果・未解決課題も省略せず README と docs に記録する。`web_search` 失敗時は `docs/references.md` §D に理由を記録する。

## 実装・検証・記録

- C++17 標準のみ、pure な遷移関数 + RNG として書き、将来の CUDA/HLSL 移植を考慮する。
- MSYS2 UCRT64 g++ (`C:\msys64\ucrt64\bin\g++.exe`、`-std=c++17 -O2 -Wall -Wextra -Wpedantic`) で warning-free ビルドを確認する。
- 実験ごとに `experiments/NNN-*/`（`src`, `CMakeLists.txt`, `results/`, `README.md`）を作成し、トップレベル `CMakeLists.txt` に登録する。README は 目的 / 数学 / 分類 / 結果 / 失敗 / 次 / 出典 を記載する。
- `docs/references.md` §D と `docs/02-roadmap.md` を更新し、commit + push する（コミットメッセージ末尾に `Co-authored-by: CommandCodeBot <noreply@commandcode.ai>`）。

## GitHub Issue / PR の扱い

- 作業開始時や適宜、`gh issue list --repo lagmajin/nuclear-transport-research --state all` と `gh pr list --repo lagmajin/nuclear-transport-research --state all` で Issue/PR を確認する。
- 内容を精査し、無害なフィードバック（研究提案・質問・誤記/バグ指摘など）は `docs/02-roadmap.md` の「フィードバック（GitHub Issue/PR）バックログ」とタスクリストに「やること」として追加する。有害・不明・スコープ外は対応せず、判定理由を記録する。
- **Issue/PR を確認した場合は、対応方針・研究計画・保留理由を GitHub の該当 Issue/PR にコメントで返信する。**
- **検証完了時には、実験番号・コミット・結論を GitHub の該当 Issue/PR にコメントで報告する。**
- Issue/PR 由来の提案も、通常の実験と同じく A/B/C 分類・不偏性/非負性/支持条件・前処理込み同一精度総実行時間・失敗記録の基準で検証する。
