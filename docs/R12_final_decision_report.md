# r12 最终定稿判定报告

- 稿件：An exploratory appraisal of plaque-associated transcriptional signals in the human renal papilla: paired-bulk, single-nucleus and spatial transcriptomics
- 目标刊：Renal Failure（Taylor & Francis，ISSN 0886-022X）
- 定稿候选：delivery_final/Randall_manuscript_EN_final_20261213_r12.docx
- 判定日期：2026-12-14

## 判定结论

| 项目 | 结论 |
|---|---|
| 致命错误 | 0 |
| 是否达到出版标准 | 是，P1–P11 全部通过 |
| 能否投稿 | 可以投稿 |

## 依据

1. WorkBuddy GLM-5.4 r12 确认轮（review_r12_glm_confirm_clean.txt）：五处修复全部到位、无新引入问题，明确"致命错误为 0，稿件达到出版标准，可以投稿"；出版标准 9 项全通过。
2. 本机机器自检：verify_r12.py / verify_r12b.py / verify_r12c.py / dbg_abstract.py / dbg_r12_final.py 全部通过（摘要 243 词四标签无引用；正文无 e 计数法、无 4 位小数 P；表格无负-负 en dash；内部路径/文件名 0 命中；HLA 斜体完好）。
3. GLM 两条提醒三分类：①内部文件名=误判（稿件干净，机器扫描 0 命中）；②表格 e 计数法/×10⁻ⁿ 不统一=可降级校样阶段项，非阻断。

## 非阻断遗留（校样阶段处理）

- 表 3.3/表 S2 e 计数法（125 格）与表 S7 ×10⁻ⁿ（6 格）写法，校样阶段统一。
- 结构式摘要标签是否强制，官方页被拦截无法确认，投稿信草稿已列一句请编辑部确认。

## 锁定口径复核

26 对=52 样本；22,644 基因；2,613 名义 P<0.05/期望 1,132/最小 FDR 0.186；无基因 FDR<0.05；PC1 31.0%/PC2 10.3%；全校正 38 参数/14 残差自由度；1,983 标志基因/720 holdout；置换 20 次、roast 9,999、邻域 500、Moran's I 200；五未映射基因 PSMB11、FCGR2C、HLA-DRB3、HLA-DRB4、KIR2DL5A；单一作者 Yicheng Tao；无基金无 ORCID。本轮数值与科学结论一字未动。
