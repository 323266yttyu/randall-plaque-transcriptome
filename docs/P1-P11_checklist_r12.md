# r12 出版标准逐条核对表（P1–P11）

目标刊：Renal Failure（Taylor & Francis，ISSN 0886-022X）
定稿候选：Randall_manuscript_EN_final_20261213_r12.docx
复核方式：WorkBuddy GLM-5.4 确认轮（review_r12_glm_confirm_clean.txt）+ 本机机器扫描（verify_r12/r12b/r12c、dbg_abstract、dbg_r12_final）。

| # | 检查项 | 结果 | 证据 |
|---|---|---|---|
| P1 | 结构式摘要 ≤250 词、四标签、无引用/图表号 | 通过 | 243 词；Background/Methods/Results/Conclusions；dbg_abstract.py；GLM 清单 1 |
| P2 | Vancouver 首现递增（1–20）、作者截断统一 | 通过 | dbg_refs.py p222–p241；GLM 清单 2 |
| P3 | 数据库引用齐全（KEGG/GO/Visium；MSigDB 未使用不需引） | 通过 | 条目 9 Visium、11 KEGG、12 GO；GLM 清单 2 |
| P4 | 图注与 legends 单一版本；图 2B 两校正线区分 | 通过 | p71 图注重写；Fig2B_overlay.png；GLM 清单 3 |
| P5 | log2 / z 分数 / 排序标注齐全 | 通过 | 前几轮已核，本轮未改动；GLM 清单 4 |
| P6 | 表题表注完整（表 S9 负号恢复） | 通过 | p181；GLM 清单 5 |
| P7 | 数据可用性声明（三 GEO + GitHub + Zenodo DOI） | 通过 | p220：GSE73680/GSE231569/GSE206306；github.com/323266yttyu/randall-plaque-transcriptome；10.5281/zenodo.25055088；GLM 清单 6 |
| P8 | 无内部文件名、无过度断言 | 通过 | verify_r12c.py 0 命中；GLM 清单 7 |
| P9 | 数值正文/图/表一致，无残留旧值 | 通过 | 三区间正文/表 S9/图 S4 一致；GLM 清单 8 |
| P10 | 本轮五项修复全部到位 | 通过 | GLM 修复 1–5 逐条"到位"；见 r11_to_r12_changelog.md C 组 |
| P11 | 伦理/利益/基金声明完整 | 通过 | p214 无竞争利益；p216 无基金；p218 致谢（陈天忠仅致谢，非作者）；p195 公共数据二次分析伦理说明 |

## 非阻断记录（校样阶段处理，不影响投稿）

- 表 3.3 / 表 S2 用 e 计数法（125 格），表 S7 用 ×10⁻ⁿ（6 格），校样阶段统一写法；表格保留精确值。
- 结构式摘要标签是否为刊强制要求，官方页无法确认，已在投稿信草稿请编辑部确认。

结论：P1–P11 全部通过，无阻断项。
