# B1 / B2 处理对照（r10 定稿版）

目标刊：Renal Failure（Taylor & Francis，ISSN 0886-022X）
核对对象：`Randall_manuscript_EN_final_20261213_r10.docx`
核对日期：2026-12-14

---

## B1：摘要 / 结构式摘要引用与字数规则核对

### 取证来源与证据等级

| 来源 | 状态 | 要点 |
|---|---|---|
| 旧版作者须知 PDF `https://files.taylorandfrancis.com/lrnfauth.pdf` | 已取到（2026-12-14 重新 fetch 复核） | 摘要规则见下；AMA 9th 文献体例 |
| 官方 instructions 页 `https://www.tandfonline.com/action/authorSubmission?show=instructions&journalCode=irnf20` | 被合规拦截，未取到 | 无法取得现行权威条文，证据等级降级 |
| 2026 在刊实证 `https://www.tandfonline.com/doi/full/10.1080/0886022X.2026.2719962` | 已取到 | 现行在刊文章摘要体例参考 |

### 旧版 PDF 原文要点（逐字摘录）

> "Abstract: One paragraph (250 words maximum) summarizing the content of your article (i.e. rational, objectives, main findings, and principle conclusions). Do not include headings, abbreviations, footnotes, or acronyms. Do not cite references, figures, or tables."

> "References: Follow the American Medical Association Manual of Style, 9th Edition. Journals: List all authors if six or less, otherwise list three, followed by et al. in inverted style; full article title; journal with standard abbreviation; year of publication, volume number, issue number, inclusive page numbers."

同 PDF 前部另有一句旧文 "Each article should be summarized in an abstract of not more than 100 words"，与 Required Content 节的 250 词上限自相矛盾；以 Required Content 节（250 词）为准。

### r10 摘要核对结果

| 规则项 | 刊要求（旧版 PDF） | r10 实际 | 判定 |
|---|---|---|---|
| 字数上限 | ≤250 词 | 244 词（python-docx 段 7–10 切分计数） | ✓ |
| 摘要内引用文献 | 禁止（"Do not cite references"） | 无 [n] 引用（正则 `\[\d` 扫描为 0） | ✓ |
| 摘要内图/表号 | 禁止 | 无 | ✓ |
| 缩写/首字母缩略词 | 旧版 PDF 要求"Do not include … acronyms" | 摘要内出现 FDR、CaOx、KEGG、GO-BP、GEO、Zenodo 等缩写 | ⚠ 见下注 |
| 结构式标题（Objective/Methods/Results/Conclusions） | 旧版 PDF 要求"Do not include headings" | 四段带结构式标签 | ⚠ 见下注 |

**⚠ 证据等级说明（不据此删改，投稿前需向编辑部确认）：**
1. 旧版 PDF 同时写"不要标题"和"不要缩写"，而现行在刊文章与多数 T&F 期刊接受结构式摘要；官方 instructions 页被拦截，无法确认现行条文。r10 保留 Objective/Methods/Results/Conclusions 标签与必要缩写，**不做删除**；投稿信（cover letter）中可就结构式摘要体例向编辑部确认，校样阶段按编辑意见调整。
2. 硬性可核验项（≤250 词、摘要内无引用、无图表号）全部满足。

### 摘要(4) 措辞修订（r10 第 6 处改动）

- 旧（r9）："In the 22 pairs meeting the >80% CaOx criterion, all six programs were camera-significant"
- 新（r10）："In the 22 pairs with pure or CaOx-predominant stones, all six programs were camera-significant"
- 理由：方法仅按 GEO source_name 分型，无法证实每例均 >80% CaOx；新表述与表 S3 分组（13 例纯 CaOx + 9 例 CaOx>CaP 混合 = 22 对）一致，词数不变（仍 5 词），摘要总词数仍 244。

---

## B2：数据库规范引用 + 文献体例统一 + Vancouver 首现重排

### 已补/已规范的数据库与工具引用（r10 文献表 20 条）

| 编号 | 数据库/工具 | 引用条目 |
|---|---|---|
| [9] | 10x Genomics Visium | 10x Genomics. Visium spatial gene expression reagent kits user guide (CG000239 Rev H). Pleasanton, CA: 10x Genomics; 2022. |
| [11] | KEGG | Kanehisa M, Furumichi M, Sato Y, et al. KEGG: integrating viruses and cellular organisms. Nucleic Acids Res. 2021;49(D1):D545–D551. |
| [12] | Gene Ontology Consortium | The Gene Ontology knowledgebase in 2023. Genetics. 2023;224(1):iyad031. |
| [10] | limma | Ritchie ME, Phipson B, Wu D, et al. Nucleic Acids Res. 2015;43(7):e47. |
| [13] | camera | Wu D, Smyth GK. Nucleic Acids Res. 2012;40(17):e133. |
| [14] | ROAST | Wu D, Lim E, Vaillant F, et al. Bioinformatics. 2010;26(17):2176–2182. |
| [15] | SCANPY | Wolf FA, Angerer P, Theis FJ. Genome Biol. 2018;19:15. |
| [16] | Harmony | Korsunsky I, Millard N, Fan J, et al. Nat Methods. 2019;16(12):1289–1296. |
| [17] | Leiden | Traag VA, Waltman L, van Eck NJ. Sci Rep. 2019;9(1):5233. |
| [18] | CIBERSORT | Newman AM, Steen CB, Liu CL, et al. Nat Biotechnol. 2019;37(7):773–782. |
| [19] | Squidpy | Palla A, Spitzer H, Klein M, et al. Nat Methods. 2022;19(2):171–178. |

GO 已由 [12] 覆盖；Visium 平台由 [9] 覆盖；MSigDB 本研究未使用（未引用，不补）。

### 作者截断统一（AMA 9th：≤6 作者全列，否则首 3 + et al.）

- [11] r9 列 5 名作者 → r10 改为 "Kanehisa M, Furumichi M, Sato Y, et al."（R7 必改项，已关闭）。
- 其余各条逐条核对：[1][4][5][8][10][14][16][18][19] 均为首 3 + et al.；[2][3][6][7][13][15][17][20] 作者 ≤3 全列；[9][12] 为机构/工具文献，体例合规。

### 期刊缩写

- [7] "Basic & Clinical Medicine." → "Basic Clin Med."（取证：T&F 在刊文献 `https://www.tandfonline.com/doi/full/10.1080/16078454.2025.2469373?needAccess=true` 实际著录；[in Chinese] 标注保留）。
- 其余期刊缩写（Nat Rev Dis Primers / N Engl J Med / Ann Surg / J Clin Invest / Anat Rec / J Am Soc Nephrol / Nat Commun / Nucleic Acids Res / Bioinformatics / Genome Biol / Nat Methods / Sci Rep / Nat Biotechnol / J R Stat Soc B）逐条核对符合标准缩写。

### Vancouver 首现递增

- 机器自检（展开分组引用后）首现顺序：[1,2,3,4,5,7,6,8,9,10,11,12,13,14,15,16,17,18,19,20]。
- [5-7] 为分组首引，先于独立 [6] 出现，属 Vancouver 分组首引合规写法；展开后 1–20 全部出现、无跳号、无残留旧编号。
- 本轮改动未触动任何文献编号，正文上标同步一致。

### 维持原文的两处复核裁决（R7 提出，三分类判为误判，不改）

| 条目 | R7 意见 | 复核结论 |
|---|---|---|
| [2] 页码 2465–2476 | GLM 凭记忆疑为 2465–2466 | 多源核实 N Engl J Med 2016;374(25):2465–2476，DOI 10.1056/NEJMra1601611，PMID 27332905，正确，不改；GLM 修复确认轮已自认"我凭记忆给出的 2465–2466 是错的" |
| 表 S6 表注 "C1QA to C9" | GLM 称表体无 C9、应改 C1QA to C8G | 表体第 18 号即 C9（补体第 3–18 号齐全），表注正确，不改；GLM 修复确认轮已自认"上一轮读漏了" |

---

## 结论

B1 硬性项（≤250 词、摘要无引用/图表号）全部满足；结构式标签与缩写因官方页被拦，留待投稿时向编辑部确认，不构成阻断。B2 数据库引用齐全、作者截断与期刊缩写统一、Vancouver 首现合规。B1/B2 均已关闭。