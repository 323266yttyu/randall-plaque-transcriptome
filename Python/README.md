# Python 复现脚本说明

本目录存放 bulk（GSE73680）、单核（GSE231569）、空间（GSE206306）分析的 Python 脚本。
主分析 bulk 侧的权威结果由 client 端 R 4.6.2 + limma 生成，以 `R/` 脚本与 `results/` 中 CSV 为准；
本目录脚本用于单核定位、去卷积、跨层打分、空间邻域与图版等探索/敏感性分析。

> 所有脚本内 `BASE`/`DATA`/`OUT` 为开发机绝对路径，移植时按本机 GEO 下载目录与输出目录替换。
> 原始数据全部来自公开 GEO（见根目录 README 数据来源表），本仓库不重新分发原始数据。

## 已直接收录的脚本

| 脚本 | 作用 |
|---|---|
| `prefetch_genesets.py` | 从 Enrichr 经 gseapy 下载 KEGG_2021_Human、GO_Biological_Process_2023 存为 GMT |
| `check_stones.py` | 核对 GSE73680 series_matrix 的 N/P 配对与结石成分标注 |
| `bulk_stage1.py` | M1：probe→gene 映射、配对 P−N、逐基因配对 t 检验、BH FDR、P 值/QQ/t 分布诊断 |
| `n3_deconvolution.py` | NNLS 组织构成去卷积（探索性，n=4 参考签名，仅作敏感性） |
| `m4_bulk_le_in_sc.py` | bulk leading-edge 基因在单核各细胞类型打分（跨层连接） |
| `m4_qn_sensitivity.py` | qn-camera 上调清单在单核打分，核对方向是否与旧 GSEA-LE 一致 |
| `m6_nhood_enrichment.py` | squidpy 150µm 邻域高髓系/高主细胞信号区邻域富集 z 值 |
| `m6_radius_sensitivity.py` | 100/150/200/250µm 半径敏感性 |
| `score_set334.py` | qn 口径 334 上调并集在单核样本级打分（严重2复核） |
| `sc_step2_cluster.py` | 单核归一化、HVG、PCA、Harmony 去批次、Leiden、UMAP |
| `sc_step3b_keygenes.py` | 打印标志基因簇均值，供人工定标签 |

## 其余脚本（同一工作流，可按此顺序从 GEO 原始数据再生）

| 脚本 | 作用 |
|---|---|
| `sc_step1_load.py` | 读入 5 个 10x 样本矩阵、QC、合并存 h5ad |
| `sc_step3_annotate.py` | 经典标志基因打分矩阵，人工注释 |
| `sc_step4_modules.py` | 细胞类型命名 + 通路模块打分 + 分组对比 |
| `sc_step5_pseudobulk.py` / `sc_step5b_pseudobulk_full.py` | 全基因 pseudobulk（5b 修正只取 HVG 的漏洞） |
| `sc_step6_figures.py` | 模块活性/关键基因/分组差异热图 |
| `n3_qn_sensitivity.py` | qn 口径下构成校正敏感性对比 |
| `n6_normalization.py` | raw/中心化/qn 三种归一化全局偏移核查 |
| `bulk_stage2_m2.py` | 竞争性 preranked GSEA(10k 置换) + 自包含检验 + leading-edge Jaccard |
| `m2_selfcontained_overlap.py` | 自包含检验与 leading-edge 重叠复核 |
| `export_for_limma.py` / `export_matrices.py` | 导出 limma 输入矩阵与设计 |
| `make_figs_bc.py` | 图 2B 等出版级重绘 |

## 大文件与图片的处理说明

- **全基因结果表 `01b_genelevel_full_qn.csv`（22,644 基因）、GO-BP GMT、早期 legacy 中间表** 体积较大，
  未随仓库内联；可由 `R/export_genelevel_full.R`（全基因表）与 `prefetch_genesets.py`（GMT）一键再生，
  原始 GEO 数据公开可下载。主分析结论（六重点 camera/fry/roast FDR、置换经验 P、七基因）已固化在 `results/`。
- **正文与补充图 PNG** 为脚本输出；投稿用出版级 TIFF/PDF 随稿件附件提交，图版由上述脚本按同一口径重绘。

## 复现入口（建议顺序）

1. 按根 README 下载 GSE73680 / GSE231569 / GSE206306 原始数据。
2. `prefetch_genesets.py` 取基因集；`bulk_stage1.py` 出配对基因统计。
3. bulk 主分析以 R limma 脚本 `R/recon_bulk.R` 为准（零漂移权威结果）。
4. 单核：`sc_step1_load → sc_step2_cluster → sc_step3_annotate/sc_step3b_keygenes → sc_step4_modules → sc_step5b_pseudobulk_full`。
5. 跨层/构成/空间：`n3_deconvolution.py`、`m4_bulk_le_in_sc.py`、`m6_nhood_enrichment.py`。
