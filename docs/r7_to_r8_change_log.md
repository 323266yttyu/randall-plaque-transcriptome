# r7 → r8 逐条修改对照（R5/R6 两轮 WorkBuddy 意见 → 处理 → 证据）

- **修订前**：`Randall_manuscript_EN_final_20261213_r7.docx`（MD5 `8d0b4da4c26e59a6d5fa5f1e23fccbe2`，6,744,563 B，只读未动）
- **修订后**：`Randall_manuscript_EN_final_20261213_r8.docx`（MD5 `de23e104164ce7374c00615eb5b8720e`，6,744,576 B）
- **修订原则**：只改表述/语法/图注/图例；**数值、基因名、统计量、科学结论一字未动**。仅当发现新真数字错误才动数（本轮仅图2D图注一个数）。
- **机器校验（verify_r8.py / evidence_r8.py）**：段落 diff 仅 [9][10][62][81][165] 五处；15 张表与 r7 逐格 identical=True；锁定数字 missing=[]；`P≈0.55`、`indicating a mild`、`[6]'s`、`FDR≥0.05`、内部文件名 `XY01_462` 全部零命中；strictest 校验 True；摘要空白分词 249 词（≤250）。
- **审稿原文**：R5 `docs/review_r5_glm_confirm_clean.txt`（1,942 字符）；R6 `docs/review_r6_glm_confirm_clean.txt`（2,119 字符，已剥离"共消耗/GLM-5.4"噪声）。

---

## 一、R5（第5轮确认轮）意见三分类处理

| # | GLM 意见（R5） | 定性 | 处理 | 证据 / 复核 |
|---|---|---|---|---|
| R5-1 | 【真数字错误·唯一】图2D图注 `compatible with chance (binomial P≈0.55)` 数错，应为 16/26 精确二项双侧 P≈0.33（GLM 自认 R4 给错的数，作者照抄） | **真致命（数字错误，不影响结论）→ 已修复** | [81] 图2D图注改为 `(exact binomial P≈0.33, two-sided)`；18/26=0.0755、17/26=0.1686、20/26=0.0094 均不变，"与随机相容、不作方向性超额"结论不变 | scipy `binomtest(16,26,0.5)` two-sided=0.3269≈0.33；R6 GLM 独立重算确认 0.3269，并复核另外三值一致。`P≈0.55` 全文零命中 |
| R5-2 | 摘要 `Taguchi et al. [6]'s >80% CaOx criterion` 所有格写法不妥 | **真问题（语法）→ 已修复** | [9] 改为 `matching the >80% CaOx criterion of Taguchi et al. [6]`；`[6]'s` 零命中 | R6 判"语法正确"。摘要仍含引用号 [6]，属 B 类（见 B-1） |
| R5-3 | [62] `indicating a mild genome-wide shift rather than a few extreme genes`，t 的 SD 偏大本身不能排除少数极端基因，应改 `consistent with` | **真问题（措辞越界）→ 已修复** | [62] 改为 `consistent with a mild genome-wide shift rather than a few extreme genes`；判断依据（直方图/Q-Q）句保留在本段末 | R6 判"措辞与证据相符" |
| R5-4 | 表S3 加了 ST 前缀与 † 标记后，表注须写明 †=成分标注不确定 | **真问题（图例缺失）→ 已修复** | [165] 表S3注补 `(† = uncertain source annotation)`，对应 ST27†/ST40†/ST44†/ST45† | R6 判"已补上，与表内标记对应" |
| R5-5 | 结论句为控词数压缩，含义不变 | **已配合（非问题）→ 已改** | [10] `with a gold-standard measure of tissue composition` → `with gold-standard tissue-composition measures` | R6 判"语法正确，含义不变"；摘要 249 词 ≤250 |
| R5-6 | 结论段两处 `FDR≥0.05` 应改 `>0.05` | **误判 → 不改** | 回原文复核：全文无 `FDR≥0.05`；两处 `P≥0.05` 是火山图[73]/表S7[176]图例，FDR 表述均为 `>0.05` | 脚本扫描 `FDR≥0.05` 零命中；R6 接受我方复核结论 |
| R5-7 | 局限性(1) 与表S3注 `the authors` 应改 `Taguchi et al.` | **误判（已用）→ 不改** | 回原文：局限性(1) 与 [165] 表S3注均已是 `Taguchi et al. [6]`；裸 `the authors` 全文零命中 | R6 接受 |
| R5-8 | 表S9 注 Wilcoxon 句写成"T/NK 符号不同"，实为显著性不同 | **误判 → 不改** | 回原文：该句为同符号、仅显著性不同的正确表述，无方向错误 | R6 接受 |
| R5-9 | score 在 2.4 节、表S10注、图2D图注三种说法，建议统一 | **误判（三面板三种得分）→ 不改** | 三个面板各自定义自己的 score（[81] 已写明 score=集成员逐基因 z 均值），表注已区分，非同一指标三名 | R6 接受 |
| R5-10 | 表3.3 表体残留 `not in residual list` | **误判（r6 已清）→ 不改** | 回原文：表体已无该内部语；属术语非文件名 | 脚本 `not in residual list` 零命中；R6 接受 |
| R5-11 | 半半验证中位 r=0.935 按表S12 应为 0.939 | **误判 → 不改，R6 已撤回** | 表S12 十二值排序第 6、7 位为 0.933/0.937，中位=(0.933+0.937)/2=0.935，正文正确；GLM R6 承认自己排序漏值，P10 改判通过 | R6 原文："我在第4、5轮算成0.939是排序时漏了一个值，这一条不再算问题" |
| R5-12 | P7：KEGG/GO-BP 2023 无正式数据库引用；参考文献作者截断不统一 | **B 类投稿前事项 → 本轮不动文献表** | 按既定计划投稿前补齐数据库引用并统一作者截断；本轮不改文献体例（GLM 认可非阻断） | 见 B-2 |
| R5-13 | 每片 Moran's I z/P、邻域 z 只在代码库，建议补补充表 | **B 类 → 不改（已归档）** | 逐片 z/P 已在代码仓库与 Zenodo 10.5281/zenodo.25055088 归档；投稿前可酌补补充表 | 见 B-3 |
| R5-14 | 局限性(7) 与(4) 重复，可删可留 | **B 类 → 保留** | 内容为交叉引用，保留不影响送审 | — |

## 二、R6（第6轮定稿确认）意见处理

| # | GLM 意见（R6） | 定性 | 处理 | 证据 |
|---|---|---|---|---|
| R6-1 | (a) P≈0.33 正确，独立重算 16/26=0.3269；18/26=0.0755、17/26=0.1686、20/26=0.0094 一致 | **确认通过** | 无需改动 | R6 原文确认 |
| R6-2 | 撤回 0.935→0.939 旧异议，P10 改判通过 | **误判撤回** | 无需改动 | R6 原文确认 |
| R6-3 | (b) 五处改动表格式核对全部"正确/语法正确/无新问题" | **确认通过** | 无需改动 | R6 核对表：①图2D P值正确 ②[62] consistent with 措辞与证据相符 ③摘要引述语法正确、约245–249词不超限 ④表S3 †图例已补 ⑤结论句语法正确含义不变 |
| R6-4 | (c) 无阻断投稿致命项；投稿前剩 P7 体例 + 图2B(b) 虚线两件事 | **终审结论采纳** | 不阻断，进入定稿判定 | R6 原文："这两项完成后，可以投稿" |
| R6-5 | 提醒：摘要仍含 [6]，部分期刊摘要不允许引用，投稿前查 Renal Failure 须知 | **B 类 → 投稿前处理** | 本轮保留；若期刊不允许，改为 `the original cohort's >80% CaOx criterion` | 见 B-1 |
| R6-6 | † 在表S2（排除清单不作生物学解读）与表S3（来源标注不确定）含义不同 | **可接受 → 不改** | 两表各自表注均已定义（[159] S2 注、[165] S3 注），R6 明确"各自表注都已定义，可以接受" | — |

## 三、B 类投稿前待办（不阻断本轮定稿/送审，投稿前处理）

| 编号 | 事项 | 位置 | 建议 |
|---|---|---|---|
| B-1 | 摘要内引用号 [6] | 摘要 [9] | 查 Renal Failure 作者须知；若摘要禁引，改为 `the original cohort's >80% CaOx criterion` |
| B-2 | P7 参考文献体例：KEGG 2021 / GO-BP 2023 数据库无正式引用；作者截断规则不统一（[1][4][8] 三位+et al.，[5][9][11][12][14] 全列，[13][15][16] 三位+et al.） | [29] 正文 / 文献表 17 条 | 投稿前补 KEGG/MSigDB 引用与版本，统一作者截断（建议全列或统一三位+et al.） |
| B-3 | 逐片 Moran's I z/P、邻域 z 值仅归档代码库/Zenodo | 补充材料 | 可酌补一张补充表，非必须 |
| B-4 | 图2B(b) 两种校正范围共用一条虚线（图层面） | Figure 2B(b) | 投稿前加一句说明或做视觉区分；不影响结论 |
| B-5 | 摘要内 FDR/BH/NNLS 缩写未展开定义 | 摘要 [8][9] | 校样阶段按期刊要求处理 |
| B-6 | 局限性(7) 与(4) 内容重复 | 局限性段 | 可留，外审若提再删 |

## 四、r7→r8 五处字符级 diff 清单

| 段 | 改前（r7） | 改后（r8） |
|---|---|---|
| [9] 摘要 Results | `matching Taguchi et al. [6]'s >80% CaOx criterion` | `matching the >80% CaOx criterion of Taguchi et al. [6]` |
| [10] 摘要 Conclusions | `with a gold-standard measure of tissue composition` | `with gold-standard tissue-composition measures` |
| [62] 正文 | `indicating a mild genome-wide shift rather than a few extreme genes` | `consistent with a mild genome-wide shift rather than a few extreme genes` |
| [81] 图2D图注 | `compatible with chance (binomial P≈0.55)` | `compatible with chance (exact binomial P≈0.33, two-sided)` |
| [165] 表S3注 | 无 † 图例 | 补 `(† = uncertain source annotation)` |

数值零改动：26对/52样本、22,644基因、2,613名义P<0.05/期望1,132/最小FDR0.186、PC1 31.0%/PC2 10.3%、未校正 camera KEGG 130/320、GO-BP 285/5,406、full 22/320、22/5,406、parsimonious 5/320、16/5,406、37,352核/12类/334→329、2v2、空间9片9,258 spot、火山1,433上调/1,180下调、Fig2D 六均值差 z 与 P>N 计数、全校正38参数/14残差自由度、1,983标志基因/720 holdout 等锁定口径全部在位。
