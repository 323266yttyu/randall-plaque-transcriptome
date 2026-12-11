# v2.4_fix — split-half 去卷积验证与表 S9/S12 派生数据

本目录对应稿件表 S12（split-half marker 稳定性）、表 S9（Wilcoxon 配对符号秩检验）以及正文 2.5 节去卷积验证段。所有随机过程均固定随机种子，可在 `validate_deconv.py` 中复现。

## 文件清单

| 文件 | 内容 |
|---|---|
| `validate_deconv.py` | 主脚本：按细胞类型 marker 随机对半（seed=20261211），分别做 NNLS 去卷积，输出两半比例与相关性 |
| `split_half_marker.csv` | 每个细胞类型在两半中的 marker 数与两半比例相关系数 r（12 类；中位 0.935；9 类中位 0.941） |
| `prop_full.csv` | 全 marker 集下的 4 例样本 × 12 类细胞比例（NNLS） |
| `prop_half1.csv` | 第一半 marker 集下的比例 |
| `prop_half2.csv` | 第二半 marker 集下的比例 |
| `summary.json` | 汇总：marker 总数 1,983（991／992 对半）、四个结论类型的配对差值 r 与方向一致率、两半差值幅度差 |
| `holdout_gene_validation.csv` | 留出基因反证结果（内皮 −0.297、成纤维 −0.335、闰细胞 −0.277）。**该反证方向与预期相反，方法不成立，未纳入稿件正文**，仅存档备查 |
| `tableS9_wilcoxon.csv` | 表 S9 的 Wilcoxon 配对符号秩 P 值（raw 口径，26 对） |
| `tableS12_rows_v2.md` | 表 S12 行数据（含两半差值均值、两半差值幅度差两列） |

## 关键数值

- marker 随机对半：991 / 992；12 类中位 r = 0.935，其中 9 类 r ≥ 0.884
- 偏低三类：厚升支粗段 0.569、周细胞 0.603、闰细胞 0.691（已在正文与局限性中说明）
- 四个结论类型配对差值 r：主细胞 0.955（方向一致 77%）、成纤维 0.973（100%）、近端小管 0.906（88%）、T/NK 0.855（85%）
- 两半差值幅度差 ≤ 0.0045

## 口径提醒

- `prop_*.csv` 的比例是 NNLS 解，单位为该细胞类型占总信号的**比例**（0–1），与结果表 `n3_proportions_qn.csv` 的 qn 口径一致。
- `tableS9_wilcoxon.csv` 是 **raw 口径**（与稿件表 S9 一致）；qn 口径的配对 t P 见 `results/n3_proportions_qn.csv`。
- 表 S9 表注已写明：raw 口径下名义 P<0.05 为 3 类，qn 口径下为 6 类，故"类别数"本身不是稳健结论。