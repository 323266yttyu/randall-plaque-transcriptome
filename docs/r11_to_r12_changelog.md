# r11 → r12 两组处理对照（投稿信确认项 + 校样四项 + r12 回归修复）

- 稿件：An exploratory appraisal of plaque-associated transcriptional signals in the human renal papilla: paired-bulk, single-nucleus and spatial transcriptomics
- 目标刊：Renal Failure（Taylor & Francis，ISSN 0886-022X）
- 定稿候选：delivery_final/Randall_manuscript_EN_final_20261213_r12.docx（r10/r11 原件未动）
- 锁定口径：数值与科学结论一字未动；本轮只改表述、文献、排版、图注。

## A 组：投稿信确认项

### A1. 结构式摘要标签（Background/Methods/Results/Conclusions）

- 刊规调研：官方 instructions 页（tandfonline.com/action/authorSubmission?show=instructions&journalCode=irnf20）被合规拦截，web.archive.org 不支持。旧版作者指南 PDF（files.taylorandfrancis.com/lrnfauth.pdf）写："Abstract: One paragraph (250 words maximum)… Do not include headings, abbreviations, footnotes, or acronyms. Do not cite references, figures, or tables"（旧版证据，要求单段无标题）。现行在刊实证（web_fetch 直取成功）：2026-10 文章 10.1080/0886022X.2026.2728524 用 Background/Methods/Results/Conclusions；2026-06 ELISA 文章 10.1080/0886022X.2026.2679793 用 Background/Methods/Results；2025 GBD 文章 10.1080/0886022X.2025.2508296 用 "Background and Aims"/Methods；2020 文章 10.1080/0886022X.2020.1847723 用 Background；另 2026 文章 2719962、2687235、2577839 用无标签单段摘要。
- 结论：结构式标签被现行在刊文章接受、非强制；主流首标签为 Background（非 Objective）。官方现行页无法确认，遗留一句写入投稿信草稿请编辑部确认。
- 改法：r11 将摘要首标签 Objective: 改为 Background:（纯措辞，词数不变）；四标签 Background/Methods/Results/Conclusions 保留；摘要 243 词 ≤250，无引用号、无图表号。
- 证据：dbg_abstract.py 扫描 p7–p10：243 词、四标签齐全、无引用号/图表号；GLM r12 清单 1 通过。

### A2. 参考文献 [7] 全称与缩写（Basic Clin Med.）

- 现状：条目 7：Yang X, Jin XX, He WQ. Renal epithelial cell injury and Randall plaque formation in kidney stone disease. Basic Clin Med. 2022;42(9):1454–1458. [in Chinese].
- 取证：《基础医学与临床》官方英文名 "Basic and Clinical Medicine"，ISSN 1001-6325，CN 11-2652/R（国家科技期刊平台 opaj.napstic.cn/periodical/jcyxylc；官网 jcyxylc.pumc.edu.cn）。
- 改法：参考文献条目保持 Vancouver 缩写体例（Basic Clin Med.）不动；全称与缩写对应、ISSN/CN 写入投稿信草稿与参考文献说明，正文保持一致。
- 证据：dbg_refs.py 转储 p228 条目原文；投稿信草稿 cover_letter_draft.md。

## B 组：校样阶段四项（r11 落地，r12 复核保持）

### B1. 图 2B(b) 两条校正虚线视觉区分
- 问题：两校正范围共用一条虚线，读者无法区分 KEGG-library BH 全库范围与六程序 BH。
- 改法：overlay_fig2b.py 重出 Fig2B_overlay.png（2400×2672）：红虚线 = FDR=0.05 under KEGG-library BH（whole-library scope）；蓝点划线 = FDR=0.05 under six-focus BH；swap_fig2b.py 换入 docx；图注 p71 重写逐条映射。
- 证据：figures_new/Fig2B_overlay.png；p71 新图注；GLM r12 修复 4 判定"到位"。

### B2. P 值小数位与科学计数法全文统一
- 问题：讨论 P=0.0038/P=0.0058 四位小数、个别 e 计数法残留。
- 改法：patch_pdecimal.py 12 处映射统一为两位小数（0.004/0.006 等）；正文无 e 计数法、无 4 位小数 P。
- 证据：verify_r12.py / verify_r12b.py 扫描通过；GLM r12 修复 5"到位"，舍入方向正确未改显著性。

### B3. 参考文献破折号/连字符体例统一
- 改法：页码区间统一 en dash（如 1454–1458、1315–1326），作者截断统一（et al.），Vancouver 首现 1–20 递增。
- 证据：dbg_refs.py 转储 p222–p241 全部 20 条；GLM r12 清单 2 通过。

### B4. 讨论句 HLA 斜体
- 改法：HLA 基因/分子名按规范斜体（p129/p131）。
- 证据：dbg_r12_final.py 斜体检查完好；本轮未改动。

## C 组：r12 回归修复（GLM r11 终审指出，r12 清零）

| # | 位置 | 问题 | 改法 | 证据 |
|---|---|---|---|---|
| C1 | p86 正文 + p125 讨论，近端小管 | "95% CI -0.025–0.005, P=0.006"（全局 to→en dash 替换丢右侧负号，误读为跨零） | "-0.025 to -0.005, P=0.006" | 表 S9 [−0.0253, −0.0048]；GLM r12 修复 1 到位 |
| C2 | p86 + p125，T/NK | "95% CI -0.037–0.0003, P=0.046" | "-0.037 to -0.0003, P=0.046" | 表 S9 [−0.0371, −0.0003]；GLM r12 修复 2 到位 |
| C3 | p181 表 S9 表注，pericytes | "about -0.008–0.012" | "about -0.008 to -0.012" | GitHub results/n3_composition_diff.csv（SHA b6084ced…）Pericyte mean −0.007995、median −0.01076 双负；GLM r12 修复 3 到位 |
| C4 | p71 图注 | 红虚线/蓝点划线与浅/深柱全局映射错误 | 重写：红虚线=KEGG-library BH（面板 a 浅/深柱、面板 b 浅柱）；蓝点划线=六程序 BH（面板 b 深柱、面板 c 两柱） | GLM r12 修复 4 到位 |
| C5 | 讨论 P 值 | P=0.0038/0.0058 四位小数 | r11 已统一为 0.004/0.006，r12 扫描无残留 | verify_r12b.py；GLM r12 修复 5 到位 |

## D. GLM r12 意见三分类复核

| GLM 意见 | 分类 | 复核结论 |
|---|---|---|
| 修复 1–5 全部到位、无新引入问题 | 真问题已清零 | 与表 S9、GitHub CSV、图注逐条一致，机器扫描复核通过 |
| 提醒①：内部文件名不要写进稿件 | 误判（针对送审消息） | verify_r12c.py 扫描 r12.docx：本地盘符路径 0、.csv 0、results/ 0、workspace/agent_mode 0、.py 0、内部文件名 0；仅含公开 GEO 编号（GSE73680/GSE231569/GSE206306）。稿件正文只写 "archived in the code repository"。 |
| 提醒②：表 3.3/表 S2 用 e 计数法、表 S7 用 ×10⁻ⁿ | 可降级（校样阶段项，非阻断） | 表格保留精确值做法无问题；verify_r12c.py 统计：e 计数法单元格 125、×10⁻ⁿ 单元格 6（表 8/S7）。校样阶段再统一，不影响投稿。 |

## E. 机器自检记录（r12）

- verify_r12.py：残留 "-num–num" 扫描仅剩跨零区间（-0.335–0.767 等 5 处负→正，en dash 正确保留）；固定串存在；正文无 e 计数法、无 4 位小数 P；摘要 243 词。
- verify_r12b.py：表格单元格无负-负 en dash；正文无 4 位小数 P。
- verify_r12c.py：内部路径/文件名 0 命中；表格 e 计数法 125 格、×10⁻ⁿ 6 格（校样项）。
- dbg_abstract.py：摘要 243 词、四标签、无引用。
- dbg_r12_final.py：p71/p86/p125/p181 转储核对；p129/p131 HLA 斜体完好。
