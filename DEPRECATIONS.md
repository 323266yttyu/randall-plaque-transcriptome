# 已作废文件说明（DEPRECATIONS）

本文件记录仓库中曾用于内部核对、现已作废的中间结果表，避免误引用。

## 1. `results/m4_le_focus_delta_celltype.csv`

- **状态**：已作废，已移至 `results/deprecated/m4_le_focus_delta_celltype.csv`
- **作废日期**：2026-12-11
- **原因**：该表为早期版本的 leading-edge 基因集在各细胞类型的模块得分差，与稿件 3.4 节采用的 pseudobulk log2 CPM 口径不同源。二者曾导致同一指标出现两个数值（HLA-DRA 8.21 与 12.37），在审稿中容易被误判为前后矛盾。
- **替代文件**：
  - 稿件 3.4 节的跨层得分差 → `results/m4_le_score_celltype_group.csv`（模块得分口径，量纲不同，不可与 CPM 直接比较）
  - 细胞类型比例差 → `results/n3_composition_diff.csv`、`results/n3_proportions_qn.csv`
  - 六重点程序逐基因效应 → `results/10_focus_effect_qn.csv`
- **引用注意**：稿件正文（v3.0 起）已在 3.3 节显式说明两套口径不可直接比较，请以该说明为准。

## 2. `results/05_camera_by_model_focus.csv` 的旧列名

- **状态**：已更新（2026-12-11），非作废
- **变更**：`camera_P` → `camera_P_value`；`camera_FDR` → `camera_FDR_BH`；新增 `fdr_scope` 与 `model_note` 两列，逐行标明校正范围：
  - `baseline`：全库 BH（320 个 KEGG 集，未做构成校正）
  - `full`：全库 BH（纳入 11 类细胞比例校正）
  - `parsimonious`：六重点程序内 BH（纳入 6 类细胞比例校正）
- **原因**：旧表只有 `camera_FDR` 一列，未标明是"全集内校正"还是"六重点内校正"，是此前图 2B 轴标题与正文表述不一致的根源。