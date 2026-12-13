# Randall 斑块转录组英文稿 · 最终定稿判定报告（r8）

- **定稿候选**：`delivery_final/Randall_manuscript_EN_final_20261213_r8.docx`（MD5 `de23e104164ce7374c00615eb5b8720e`，6,744,576 B）
- **审稿链**：r4→r5（R2 报告 20 条必改）→ R3 五块复审 → r6 二修 → R4 五块送审（带 P1–P11 出版标准）→ r7 → R5 确认轮 → r8 → R6 定稿确认轮
- **审稿工具**：桌面 WorkBuddy（GLM-5.4），cu 通道逐块送审；每条意见回 r8 原文逐字核对，数值争议回 GitHub 仓库 CSV 与 scipy 复核
- **审稿原文落盘**：`review_r4/glm_r4_01..05.txt`、`review_r5/glm_r5_confirm.txt`、`review_r6/glm_r6_confirm.txt`；清洗版已入库 `docs/review_r5_glm_confirm_clean.txt`、`docs/review_r6_glm_confirm_clean.txt`

---

## 一、最终结论（先行）

> **真致命清零；P1–P11 出版标准实质全部通过；判定：达到投稿标准，可以投稿。**
> 剩余 6 项均为 B 类投稿前/校样事项（文献体例、摘要引用号、图面虚线、补充表可选、缩写展开、重复局限性），不阻断投稿，GLM R6 终审明确"无阻断投稿的致命项，这两项（P7 体例、图2B(b)）完成后可以投稿"。

- **(1) 还缺什么**：无阻断性缺项；投稿前待办见第四节 B-1～B-6。
- **(2) 有没有致命问题**：没有。R5 唯一真数字错误（图2D P≈0.55）已在 r8 改正为精确二项 P≈0.33（two-sided），R6 GLM 独立重算 0.3269 复核确认；其余历史致命项（parsimonious 校正范围混口径、髓系归因过强、0.935 中位争议）均已解决或被 GLM 撤回。
- **(3) 能不能达到出版标准**：能。P1–P11 逐条核对见第三节，11 项中 10 项全过、P7 为可投稿前补齐的体例项。

---

## 二、三分类总表（R5 + R6 全部 GLM 意见）

### A. 真致命 / 真问题（已修复，共 5 处改动）

| 轮次 | 意见 | 处理 | 证据 |
|---|---|---|---|
| R5-1 | 图2D图注 P≈0.55 数错（GLM R4 给错，作者照抄） | [81] 改 `exact binomial P≈0.33, two-sided` | scipy binomtest(16,26)=0.3269；R6 独立复核一致；`P≈0.55` 零命中 |
| R5-2 | 摘要 `[6]'s` 所有格语法 | [9] 改 `the >80% CaOx criterion of Taguchi et al. [6]` | R6 判语法正确；`[6]'s` 零命中 |
| R5-3 | [62] `indicating` 措辞越界（t-SD 不能排除少数极端基因） | [62] 改 `consistent with` | R6 判与证据相符 |
| R5-4 | 表S3 缺 † 图例 | [165] 补 `† = uncertain source annotation` | R6 判已补、与表内标记对应 |
| R5-5 | 结论句控词数压缩 | [10] 改 `gold-standard tissue-composition measures` | R6 判含义不变；摘要 249 词 ≤250 |

### B. 可降级（B 类投稿前/校样，不改）

| 轮次 | 意见 | 不改理由 |
|---|---|---|
| R5-12 / R6-4 | P7：KEGG/GO-BP 数据库无正式引用；作者截断不统一 | 体例项，投稿前补齐；GLM 认可非阻断 |
| R5-13 | 逐片 Moran's I z/P、邻域 z 仅在代码库 | 已归档 GitHub/Zenodo，补充表可选 |
| R5-14 | 局限性(7) 与(4) 重复 | 交叉引用，保留 |
| R6-5 | 摘要含 [6] 引用号 | 按 Renal Failure 须知决定，部分期刊摘要禁引 |
| R6-4 | 图2B(b) 两校正共用虚线 | 图层面，不影响结论，投稿前视觉区分 |
| 校样项 | 摘要 FDR/BH/NNLS 缩写未展开 | 校样阶段处理 |

### C. 误判（不改，附复核理由）

| 轮次 | GLM 意见 | 复核结论 |
|---|---|---|
| R5-6 | 结论段 `FDR≥0.05` 应改 `>0.05` | 全文无 `FDR≥0.05`；两处 `P≥0.05` 为火山图/表S7图例，FDR 均用 `>` |
| R5-7 | `the authors` 应改 Taguchi et al. | 原文已是 Taguchi et al. [6]；裸 `the authors` 零命中 |
| R5-8 | 表S9 Wilcoxon 句"符号不同"有误 | 原文为同符号、仅显著性不同，表述正确 |
| R5-9 | score 三种说法需统一 | 三面板三种得分，各自表注已定义，非同指标三名 |
| R5-10 | 表3.3 表体残留 `not in residual list` | r6 已清，零命中 |
| R5-11 / R6-2 | 中位 r 0.935 应为 0.939 | 表S12 第6/7位 0.933/0.937，中位=0.935 正确；R6 GLM 承认排序漏值并撤回 |

---

## 三、P1–P11 出版标准逐条核对表（r8 直读 + R4/R5/R6 终审）

| 项 | 标准 | 判定 | 证据 / 残留 |
|---|---|---|---|
| P1 | 结构式摘要 ≤250 词、数字与正文一致 | ✅ 通过 | [7]Objective [8]Methods [9]Results [10]Conclusions 四标签齐全；空白分词 249 词；26对/22,644/2,613/1,132/0.186/31.0%/10.3% 等与正文一致。残留 B-1（摘要[6]）、B-5（缩写） |
| P2 | Vancouver 引文首现递增 | ✅ 通过 | [13] 含 [1,2][3,4][5-7]，[14] 首引 [6]，正文首现 1..17 递增（早期脚本区间拆错的假跳号已核实非真违规） |
| P3 | 图注与 Figure legends 单一版本，无重复 | ✅ 通过 | 子图注 [59][70][71][73][81][103-106][118-120] 单一版本；R4 所指图2B重复句、表3.3注重复已在 r6 删除 |
| P4 | 图内 log2 底数 / z 参照系 / 排序依据标注齐全 | ✅ 通过 | [73] 火山图注写明 log2 fold change；[81] 写明 z units 与排序依据；[120] 写明 z/150µm/500 permutations；[103-106] 标注 row-wise z。残留 B-4（图2B(b) 虚线） |
| P5 | 表题表注完整 | ✅ 通过 | 表3.3 与表S1–S12 均有表题表注；[159] S2 † 注、[165] S3 † 注各自定义；R4 表内术语/格式问题已修 |
| P6 | 数据可用性声明 | ✅ 通过 | [222] 三 GEO（GSE73680/GSE231569/GSE206306）+ GitHub main + Zenodo 概念 DOI 10.5281/zenodo.25055088 / 版本 DOI 10.5281/zenodo.25093161 |
| P7 | 参考文献体例统一（作者截断、数据库引用） | ⚠ B类待办 | 17 条文献作者截断不统一；KEGG 2021/GO-BP 2023 仅 [29] 文字提及无正式引用。投稿前补齐，非阻断 |
| P8 | 无内部文件名/脚本名/工作语言 | ✅ 通过 | `.py/.R/build_/verify_/results/` 零命中；XY01_462→KRP462、"repository CSV"、"not in residual list" 全清 |
| P9 | 无过度断言措辞 | ✅ 通过 | prove/demonstrate 三处均为否定式对冲（[15] does not attempt to prove；[98] cannot prove；[115] cannot demonstrate） |
| P10 | 数值正文/图/补充表一致 | ✅ 通过 | 0.935 中位争议 R6 撤回；表与 r7 逐格 identical；锁定数字 missing=[] |
| P11 | 无残留旧值 | ✅ 通过 | 扫描命中均为误报（[52]/[222] 的 10.5 来自 Zenodo DOI 10.5281；[120] 的 939 是 KRP449 有效 spot 计数） |

**汇总：P1 ✅ / P2 ✅ / P3 ✅ / P4 ✅ / P5 ✅ / P6 ✅ / P7 ⚠(B类) / P8 ✅ / P9 ✅ / P10 ✅ / P11 ✅。**

---

## 四、投稿前待办清单（B 类，不阻断）

1. **B-1** 摘要 [6]：查 Renal Failure 作者须知，摘要禁引则改为 `the original cohort's >80% CaOx criterion`。
2. **B-2（P7）** 补 KEGG/MSigDB 数据库引用与版本；统一 17 条文献作者截断规则。
3. **B-3** 可酌补逐片 Moran's I z/P、邻域 z 补充表（已归档代码库/Zenodo）。
4. **B-4** 图2B(b) 两校正范围加文字说明或视觉区分共用虚线。
5. **B-5** 摘要 FDR/BH/NNLS 缩写按期刊要求展开。
6. **B-6** 局限性(7) 重复句外审若提再删。

---

## 五、锁定口径复核（未动一字）

26对=52样本；22,644基因；2,613名义P<0.05/期望1,132/最小FDR0.186；无基因FDR<0.05；PC1 31.0%/PC2 10.3%；未校正 camera KEGG 130/320、GO-BP 285/5,406（125 up,5 down）；full 22/320、22/5,406；parsimonious 5/320、16/5,406；单核37,352核/12类/334→329；2v2（KRP429/KRP473；K2100055/K2200020）；空间9片9,258 spot、9负/7片<-1.96；火山1,433上调/1,180下调；Fig2D 六均值差 z（Lys+0.226、Prot+0.281、Phag+0.185、APC+0.120、NETs+0.097、SLE+0.106；P>N 18/26、18/26、17/26、20/26、16/26、16/26）；全校正38参数/14残差自由度；1,983标志基因/720 holdout；置换20次、roast 9,999、邻域500、Moran's I 200；五未映射基因 PSMB11/FCGR2C/HLA-DRB3/HLA-DRB4/KIR2DL5A；单一作者 Yicheng Tao，陈天忠仅致谢；无基金无 ORCID。

## 六、GitHub 提交记录（main 分支，owner=323266yttyu, repo=randall-plaque-transcriptome）

本次仅经 MCP 文本通道推送文档类交付件；仓库 data/ CSV、R/Python 脚本、原始分析数据一律未动。

| commit | 推送文件 |
|---|---|
| `291bfa7ddaf4771a4b73dcd03c435259945b1953` | docs/review_r5_glm_confirm_clean.txt；docs/review_r6_glm_confirm_clean.txt |
| `77b59bd52693f5594a99a3598ea45ba8359b318b` | docs/r7_to_r8_change_log.md |
| 本次（R8_final_decision_report.md） | docs/R8_final_decision_report.md |

未推送（本机无 git/gh CLI、无凭据，MCP 通道仅支持纯文本，二进制无法安全上传）：定稿 docx `Randall_manuscript_EN_final_20261213_r8.docx`（本地 delivery_final/，MD5 de23e104164ce7374c00615eb5b8720e），以及两张图 Fig2C_bulk_DE_volcano.png、Fig2D_GOS_running_score.png。待本地配置 git 凭据后补传，不影响定稿判定。
