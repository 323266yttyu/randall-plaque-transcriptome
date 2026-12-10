# Randall 斑三层转录组分析：bulk（GSE73680）+ 单核（GSE231569）+ 空间（GSE206306）

本仓库存放 *Renal Failure* 投稿论文的复现脚本、中间结果表与基因集清单。全部分析基于公开 GEO 数据集，未产生新的原始数据。

> **投稿前必做（占位待填）**
> 1. 本仓库已 push 到 GitHub 公开仓库，复制仓库 URL 填入稿件"数据与代码可获得性"段。
> 2. 建议在 Zenodo 关联该 GitHub 仓库并归档，获得持久 DOI（https://doi.org/10.5281/zenodo.XXXXXXX），一并填入稿件。
> 3. 拷入 client R 脚本与权威 bulk 结果 CSV 已完成（2026-12-10，R 4.6.2 重跑，13 个结果 CSV 与存档逐项 maxDelta=0，零漂移）。

## 数据来源（公共领域，NCBI GEO）

| 数据集 | 内容 | 规模 |
|---|---|---|
| GSE73680 | bulk 转录组，斑块 vs 配对正常 | 26 对配对 |
| GSE231569 | 单核转录组（SuperSeries GSE231630 子系列） | 37,352 核，12 类，2 vs 2 |
| GSE206306 | 空间转录组（同 SuperSeries 子系列） | 9 张切片，9,258 spot |

均可按 GEO 编号在 https://www.ncbi.nlm.nih.gov/geo/ 检索下载。

## 目录结构

```
repo_archive/
├── R/                          # limma 配对模型、camera/fry/roast、置换对照（已就位，2026-12-10 重跑零漂移）
├── Python/                     # NNLS 去卷积、空间邻域富集、跨层打分、图版绘制、单核流程
├── data/gene_sets/
│   ├── kegg.gmt                # KEGG 基因集（320 集）
│   ├── go_bp.gmt               # GO-BP 基因集（5,406 集）
│   ├── set334_up_genes.txt     # 主分析 qn 配对模型上调并集（334 基因，329 可映射）
│   └── qn_focus_leading_edge_up.txt  # 六重点 top12 上调 leading-edge 基因
├── results/                    # bulk 权威结果（01b–13）+ 跨层/构成/空间结果表
│   └── legacy_vm_python/       # 旧 Python qn 口径（非主分析，仅留档，勿引用）
├── figures/                    # 正文与补充图 PNG 预览（投稿用 TIFF/PDF 见稿件附件）
└── docs/                       # 复现说明与口径备注
```

## 权威结果来源（重要）

主分析 bulk 侧（qn 配对 limma、camera/fry/roast、20 次置换）的权威结果由 client Windows 端 R 4.6.2 + limma 生成，脚本在 `R/`，权威 CSV 已拷入 `results/`：

- `R/recon_bulk.R`（主分析）、`R/recon_perm.R`（20 次置换）、`R/export_genelevel_full.R`（全基因表导出）
- `results/01b_genelevel_full_qn.csv`（22,644 基因，logFC/t/P/adj.P.Val，qn 主分析）
- `results/01_genelevel_baseline.csv`、`02_baseline_camera_focus.csv`、`03_baseline_fry_focus.csv`、`04_baseline_roast_focus.csv`
- `results/05_camera_by_model_focus.csv`、`06_adjusted_fry_roast_focus.csv`、`07_camera_hits_by_model.csv`
- `results/08_residual_full_qn.csv`、`09_validity_qn.csv`、`10_focus_effect_qn.csv`
- `results/11_subset_13vs22.csv`（13 对纯 CaOx / 22 对 CaOx）、`12_m10_seven_genes.csv`（七基因复现）
- `results/13_permuted_20rep.csv`（20 次置换对照，经验 P）

2026-12-10 在 R 4.6.2 重新跑通，13 个结果 CSV 与存档逐项 maxDelta=0（零漂移）。脚本内 `dir`/`outdir` 为原机绝对路径，移植时按 `R/README.md` 改为本机目录。

`results/legacy_vm_python/` 内的 n6_*、m2_selfcontained.csv 为早期 vm Python qn 实现，与 client R limma 模型不同，**不作为论文结果引用**，仅作开发留档。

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
