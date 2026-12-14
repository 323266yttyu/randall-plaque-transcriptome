# GitHub 推送记录（r10 定稿轮）

- 仓库：`323266yttyu/randall-plaque-transcriptome`，分支 `main`
- 通道：MCP `mcp__github_oauth__push_files`（文本通道）；本机无 git/gh CLI、无凭据
- 日期：2026-12-14
- 范围：仅推送 docs/ 下文档类交付件；data/ CSV、R/Python 脚本、原始分析数据一律未动，未覆盖任何历史文件

## 提交清单

| 笔次 | commit hash | 分支 | 推送文件（docs/） | commit message |
|---|---|---|---|---|
| A | `6912d040f6f69902f8b1a6e8dff3a3c6af7e536b` | main | B1_B2_check_r10.md；P1-P11_checklist_r10.md；r9_to_r10_changelog.md | docs: r10 二修定稿交付件（B1/B2 对照、P1-P11 核对表、r9→r10 修订说明；数值与科学结论锁定未动） |
| B | `c589a45ce57750802eaa729472d6ecda5185f1df` | main | review_r7_glm_r7_05_clean.txt；review_r7_glm_fix_confirm_clean.txt | docs: add R7 WorkBuddy(GLM-5.4) final block + fix-confirm transcripts for r10 定稿（致命=0，可投稿，阻断项无） |
| C | 本笔 | main | R10_final_decision_report.md；github_push_record_r10.md | docs: r10 最终定稿判定报告 + GitHub 推送记录 |

## 推送前核对

- 已 `get_file_contents` 列出 docs/ 现存 8 文件（R8_final_decision_report.md、图3A补注版 docx、WorkBuddy 图1重绘意见、r7_to_r8_change_log.md、reproduction.md、review_r5/r6 clean txt、回测md5明细），新文件名均不冲突；根目录 data/、R/、Python/、results/、figures/、v2.4_fix/、README.md、DEPRECATIONS.md、.gitignore 未触碰。
- 推送后已 `get_file_contents` 回读 A 笔首文件，编码与正文一致。

## 未推送（留本地，不硬推）

| 文件 | 本地路径 | 原因 |
|---|---|---|
| Randall_manuscript_EN_final_20261213_r10.docx | delivery_final/（MD5 433F119014E93F412AA70E2077BA80A5，6,744,259 B） | docx 二进制，MCP 文本通道无法安全上传 |
| Fig2C_bulk_DE_volcano.png（447,732 B） | 项目根 | PNG 二进制 |
| Fig2D_GOS_running_score.png（881,935 B） | 项目根 | PNG 二进制 |
| review_r7/glm_r7_01..04.txt 及 clean 版 01–04 | review_r7/、delivery_final/clean_push/ | 中间块送审记录，非定稿交付件，留本地 |

待本地配置 git 凭据后补传 docx/PNG，不影响定稿判定（致命=0、P1–P11 全过、可投稿）。