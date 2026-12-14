# r9 → r10 修订说明（二修定稿）

源文件：`Randall_manuscript_EN_final_20261213_r9.docx`（原件未动）
产出文件：`Randall_manuscript_EN_final_20261213_r10.docx`（MD5 433F119014E93F412AA70E2077BA80A5，6,744,259 B）
改稿脚本：`build_r10.py`；自检：`verify_r10_final.py / verify_r10_report.py / verify_r10_ctx.py / verify_r10_t.py / verify_r14.py`
日期：2026-12-14

## 改动性质

仅改表述、文献、排版；数值与科学结论一字未动。R7（GLM-5.4 五块终审）提出的三处必改 + 两处建议改全部落地；两处经复核维持原文的裁决已获 GLM 修复确认轮认可。

## 九处改动清单

| # | 位置 | 旧（r9） | 新（r10） | 类别 | R7 来源 |
|---|---|---|---|---|---|
| 1 | 文献 [11] | Kanehisa M, Furumichi M, Sato Y, Ishiguro-Watanabe M, Tanabe M. KEGG… | Kanehisa M, Furumichi M, Sato Y, et al. KEGG… | 必改·作者截断（AMA 9th：>3 人首 3+et al.） | R7 块5 B |
| 2 | 文献 [7] | Basic & Clinical Medicine. 2022;42(9):1454–1458. [in Chinese]. | Basic Clin Med. 2022;42(9):1454–1458. [in Chinese]. | 必改·期刊标准缩写（取证自 T&F 在刊著录） | R7 块5 B |
| 3 | 文末 Supplementary material | 重复的 Figure S1、Figure S2 图注两段 | 删除，保留正文内联版（[64]/[84]），每图注仅一版 | 必改·P3 图注单一版本 | R7 块4 B1 |
| 4 | 讨论段 | only antigen presentation (*HLA-DRB1*) and SLE (*HLA-DRA/DRB1/DRB3/DRB4/DRB5*) contain HLA-D leading genes | only antigen presentation (HLA-DRB1) and SLE (HLA-DRA/DRB1/DRB3/DRB4/DRB5) contain HLA-D leading genes | 必改·去基因名星号 | R7 块5 B |
| 5 | 表 S2b（table index 3，r4c1/r6c1） | *HLA-DRB1*、*HLA-DRB4*、*HLA-DRB5*、*HLA-DRA*、*HLA-DRB3* 带星号 | 去星号，基因名真斜体；表 3.3、表 S4 的 FDR<0.05 显著性星号按表注保留 | 必改·去基因名星号 | R7 块5 B |
| 6 | 摘要 Results (4) | In the 22 pairs meeting the >80% CaOx criterion, all six programs were camera-significant | In the 22 pairs with pure or CaOx-predominant stones, all six programs were camera-significant | 建议改·措辞（与表 S3 分组一致，不断言每例 >80%） | R7 块5 建议4 |
| 7 | 表 S9 表注 Wilcoxon 句 | 原句混淆"符号一致"与"显著性不同"，"except for T/NK"不完整 | The Wilcoxon paired signed-rank test (two-sided) agrees with the paired t test on the sign of every paired difference; nominal significance differs for T/NK (paired t P=0.046, signed-rank P=0.056, the latter not nominally significant) and pericytes (signed-rank P=0.0094 versus paired t P=0.0555). The pericyte proportion difference itself is only about -0.008 to -0.012 (on the order of one percentage point), so pericytes are not used as a basis for the main conclusion. | 建议改·表注澄清（四个 P 值与表体一致，数值不动） | R7 块4 B2 / 块5 建议5 |
| 8 | Fig4C 图注 [120] | F59 1,386, F63 1,376（降序） | F63 1,376, F59 1,386（升序，与图内排序一致） | 排版·图注排序 | 本轮自检发现 |
| 9 | 局限性 (3) [137] | neither power loss nor compositional substitution can be fully excluded | neither power loss nor compositional confounding can be fully excluded | 英文统一（compositional substitution 全文独现 → confounding） | R7 块4 C |

## 维持原文（三分类判为误判，GLM 修复确认轮认可）

| 条目 | R7 意见 | 复核 |
|---|---|---|
| 文献 [2] 页码 2465–2476 | GLM 凭记忆疑为 2465–2466 | DOI 10.1056/NEJMra1601611、PMID 27332905 多源核实正确；GLM 自认记忆有误 |
| 表 S6 表注 "C1QA to C9" | GLM 称表体无 C9 | 表体第 18 号即 C9，补体第 3–18 号齐全；GLM 自认上一轮读漏 |

## 机器自检结果（r10）

- 摘要 244 词，无 [n] 引用，无图表号。
- 文献 20 条；首现展开顺序 [1,2,3,4,5,7,6,8,9,10,11,12,13,14,15,16,17,18,19,20]，1–20 全在。
- 15 张表与 r9 仅 t3 r4c1/r6c1 两处差异（即改动 #5 的预期差异）。
- 锁定数字 missing=[]（26 对/52 样本、22,644 基因、2,613/1,132、最小 FDR 0.186、PC1 31.0%/PC2 10.3%、130/320、285/5,406、22/320、22/5,406、5/320、16/5,406、37,352 核、334→329、9,258 spot、1,433/1,180、六个 z 均值差、1,983/720、9,999、五个未映射基因、三个 GEO、两个 Zenodo DOI 全部在场）。
- 无内部文件名；prove/demonstrate 全部对冲否定式；gold standard 6 处均为局限语境。