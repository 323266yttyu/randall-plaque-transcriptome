# Randall 斑三层转录组分析：bulk（GSE73680）+ 单核（GSE231569）+ 空间（GSE206306）

本仓库存放 *Renal Failure* 投稿论文的复现脚本、图版、中间结果表与基因集清单。全部分析基于公开 GEO 数据集，未产生新的原始数据。

> **投稿前待办**
> 1. 本仓库已公开于 GitHub，URL 已填入稿件“数据与代码可获得性”段。
> 2. 建议经 Zenodo 关联本仓库归档，获得持久 DOI 后一并补入稿件。
> 3. client R 脚本与权威 bulk 结果 CSV 已就位（2026-12-10，R 4.6.2 重跑，13 个结果 CSV 与存档逐项 maxDelta=0，零漂移）。
> 4. 图版已于 2026-12-11 补齐（`figures/`，12 个面板 PNG）；`results/bulk_ranked_t.csv` 与 Fig 3B/3C 源数据表同步入库。
> 5. 图 1A PCA 已于 2026-12-13 按权威 design.csv（52 样本 = Normal 26 / Plaque 26）与主分析 qn 矩阵（22,644 基因）重绘，PC1=31.0%、PC2=10.3%，生成脚本 `Python/redraw_fig1_v2.py`。

## 数据来源（公共领域，NCBI GEO）

| 数据集 | 内容 | 规模 |
|---|---|---|
| GSE73680 | bulk 转录组，斑块 vs 配对正常 | 26 对配对 |
| GSE231569 | 单核转录组（SuperSeries GSE231630 子系列） | 37,352 核，12 类，2 vs 2 |
| GSE206306 | 空间转录组（同 SuperSeries 子系列） | 9 张切片，9,258 spot |

均可按 GEO 编号在 https://www.ncbi.nlm.nih.gov/geo/ 检索下载。本仓库不分发原始数据。

## 目录结构（与仓库实际内容一致）

```
├── R/                          # limma 配对模型、camera/fry/roast、置换对照（零漂移权威脚本）+ 出图脚本
├── Python/                     # NNLS 去卷积、空间邻域富集、跨层打分、图版、单核流程（含 README）
├── data/gene_sets/
│   ├── set334_up_genes.txt          # 主分析 qn 配对模型上调并集（334 基因）
│   └── qn_focus_leading_edge_up.txt # 六重点 top12 上调 leading-edge 基因
├── figures/                    # 论文全部 12 个面板 PNG（主图 1A–4C 与补充图 S1/S2）
├── results/                    # bulk 权威结果（01–14）+ 全基因排序表 + 跨层/构成/空间/单核源表
├── docs/reproduction.md         # 复现说明与口径备注
└── README.md
```

未随仓库内联、但可一键再生的内容：
- **全基因结果表 `01b_genelevel_full_qn.csv`（22,644 基因）**：由 `R/export_genelevel_full.R` 从 qn 主分析导出再生；与之等价的排序统计量已以 `results/bulk_ranked_t.csv` 入库（gene, t, p, fdr），可支撑 Fig 2A / Fig S2 的 leading-edge 重算。
- **KEGG / GO-BP GMT 基因集**：由 `Python/prefetch_genesets.py` 经 Enrichr（gseapy）下载再生。
- **出版级矢量图（TIFF/PDF）**：按 `figures/` 同名面板由对应脚本重出，随稿件附件提交。

## 图版清单（`figures/`）

| 文件 | 面板 | 生成脚本 |
|---|---|---|
| `Fig1A_PCA.png` | 图 1A：26 对 PCA（qn，PC1 31.0% / PC2 10.3%） | `Python/redraw_fig1_v2.py` |
| `Fig2A_camera_kegg.png` | 图 2A：KEGG 全集 camera 竞争性检验 | `R/run_camera_kegg.R` → `R/plot_fig2A.R` |
| `Fig2B_selfcontained.png` | 图 2B：六重点 camera vs 自包含 fry/roast | `Python/make_figs_bc.py` |
| `FigS1_pvalue_diagnostics.png` | 图 S1：P 值诊断 | `Python/make_figs_bc.py` |
| `FigS2_leadingedge_jaccard.png` | 图 S2：leading-edge Jaccard 矩阵 | `Python/m2_selfcontained_overlap.py` → `Python/m2_plot_focus6_heatmap.py` |
| `Fig3A_UMAP.png` | 图 3A：37,352 核 12 类 UMAP | `Python/sc_step6_figures.py` |
| `Fig3B_module_baseline.png` | 图 3B：七模块基线活性（pseudobulk log2 CPM） | `Python/sc_step6_figures.py`（源表 `results/m4_module_baseline_by_celltype.csv`、`results/m4_pseudobulk_keygenes.csv`） |
| `Fig3C_keygene.png` | 图 3C：模块标志基因×细胞类型行 z 热图（实绘 18 基因） | `Python/sc_step6_figures.py`（源表 `results/m4_keygene_by_celltype.csv`） |
| `Fig3D_sc_score.png` | 图 3D：334 基因并集得分按细胞类型的结石−健康差 | `Python/m4_bulk_le_in_sc.py` / `Python/score_set334.py`（源表 `results/m4_set334_score_sample_level.csv`） |
| `Fig4A_representative.png` | 图 4A：代表性切片三面板空间评分 | `Python/redraw_fig4AB_v2.py` |
| `Fig4B_moran.png` | 图 4B：9 张切片髓系评分 Moran's I（200 次置换） | `Python/redraw_fig4AB_v2.py` |
| `Fig4C_nhood_z.png` | 图 4C：高髓系 vs 高主细胞邻域富集 z 值 | `R/plot_fig4C.R`（源表 `results/m6_nhood_enrichment.csv`） |

出图脚本的当前版本：`Python/redraw_fig1_v2.py`、`Python/redraw_fig4AB_v2.py`、`R/run_camera_kegg.R`、`R/plot_fig2A.R`、`R/plot_fig4C.R`、`Python/m2_plot_focus6_heatmap.py`。仓库中另存的 `Python/redraw_fig4ab.py`、`R/fig2a_camera_kegg.R`、`R/fig2a_plot_camera_kegg.R`、`R/fig4c_nhood_z.R` 为早期版本，仅作留档，不代表当前图版。

## 权威结果来源（重要）

主分析 bulk 侧（qn 配对 limma、camera/fry/roast、20 次置换）的权威结果由 client Windows 端 R 4.6.2 + limma 生成，脚本在 `R/`，权威结果表已拷入 `results/`：

- `R/recon_bulk.R`（主分析）、`R/recon_perm.R`（20 次置换）、`R/export_genelevel_full.R`（全基因表导出）
- `results/01_genelevel_baseline.csv`、`02_baseline_camera_focus.csv`、`03_baseline_fry_focus.csv`、`04_baseline_roast_focus.csv`
- `results/05_camera_by_model_focus.csv`、`06_adjusted_fry_roast_focus.csv`、`07_camera_hits_by_model.csv`
- `results/08_residual_full_qn.csv`、`09_validity_qn.csv`、`10_focus_effect_qn.csv`
- `results/11_subset_13vs22.csv`（13 对纯 CaOx / 22 对 CaOx）、`12_m10_seven_genes.csv`（七基因复现）
- `results/13_permuted_20rep.csv`（20 次置换对照，经验 P）、`14_camera_kegg_full.csv`（KEGG 全集 camera 结果）
- 排序统计量与 leading-edge：`results/bulk_ranked_t.csv`（gene, t, p, fdr）→ `results/m2_leadingedge_jaccard_focus6.csv`（六重点 top12 重叠矩阵）
- 单核源表：`results/m4_module_baseline_by_celltype.csv`、`results/m4_pseudobulk_keygenes.csv`、`results/m4_keygene_by_celltype.csv`、`results/m4_set334_score_sample_level.csv`
- 跨层/构成/空间：`m4_le_score_celltype_group.csv`、`m4_le_focus_delta_celltype.csv`、`n3_composition_diff.csv`、`n3_qn_sensitivity_compare.csv`、`m6_nhood_enrichment.csv`、`m6_radius_sensitivity.csv`、`m6_radius_sensitivity_pivot.csv`

2026-12-10 在 R 4.6.2 重新跑通，13 个结果 CSV 与存档逐项 maxDelta=0（零漂移）。脚本内 `dir`/`outdir` 为原机绝对路径，移植时按 `R/README.md` 改为本机目录。

## 分析口径（与稿件一致）

- **归一化**：主分析采用分位数归一化（qn）；raw / 中心化口径仅作对照。
- **bulk 检验**：limma 配对模型（26 对，df=25）；camera 双边、fry 双边解析、roast 双边方向（UpOrDown）。camera/fry FDR 在全集内 BH，roast FDR 仅在六重点内 BH，三者不可并列比较。
- **构成校正**：NNLS 估计 12 类比例后纳入协变量；full（11 类）与精简（6 类）两套模型分层。
- **置换对照**：比例向量样本置换 20 次，保留边际分布，经验 P 报告 k/n。
- **空间**：150 µm 邻域邻接图，高髓系/高主细胞信号区邻域富集 z 值；100/150/200/250 µm 半径敏感性。
- **leading-edge / Jaccard**：camera 集内 t>0、按 t 降序前 12 位；Jaccard=交集/并集，仅报告数值不作共享程度推断。

## 环境

- R 4.6.2，limma（bulk 主分析，client 端）
- Python 3.x，numpy/pandas/scipy/scikit-learn（NNLS）、squidpy（空间邻域）、matplotlib（图版）

## 许可

脚本与结果表以 CC BY 4.0 / MIT 发布（投稿前按期刊要求确定）；原始数据版权归原 GEO 作者，遵循 GEO 与原数据集许可。
