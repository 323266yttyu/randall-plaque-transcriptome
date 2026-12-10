# 复现说明（Reproduction Notes）

## 1. 数据下载

从 NCBI GEO 按编号下载，放入 `data/raw/`（本仓库不附带原始大文件，受 GEO 许可与体积限制）：

- GSE73680：bulk Agilent 表达矩阵（series_matrix / normalized signals）。
- GSE231569：单核 mtx + 注释（SuperSeries GSE231630 子系列）。
- GSE206306：空间 h5ad / mtx（同 SuperSeries 子系列）。

## 2. bulk 主分析（R，client 端权威，脚本已在 `R/`）

1. `export_for_limma.py`（Python/）：从 GSE73680 导出配对 design 与表达矩阵。
2. `R/recon_bulk.R`：qn 归一化 → 配对线性模型（26 对，df=25）→ camera / fry / roast（六重点 + 全集），含 full/parsimonious 构成校正、13/22 两子集、七基因复现。
3. `R/recon_perm.R`：20 次比例置换对照（seed=20261209），经验 P 用 (k+1)/(N+1) 平滑。
4. `R/export_genelevel_full.R`：导出全基因 qn 表（t/P/adj.P.Val）。
5. 权威输出：`results/01b_genelevel_full_qn.csv`、`02/03/04_*_focus.csv`、`13_permuted_20rep.csv` 等 13 个 CSV。

> R 脚本已在本仓 `R/`；2026-12-10 在 R 4.6.2 重跑，13 个结果 CSV 与存档 maxDelta=0。脚本内绝对路径按 `R/README.md` 改为本机目录。

## 3. 跨层与构成校正（Python）

- `n6_normalization.py`：三套归一化对照（raw / centered / qn）。
- `n3_deconvolution.py`：NNLS 估计 12 类比例；`n3_qn_sensitivity.py`：qn 下构成校正敏感性。
- `m4_bulk_le_in_sc.py`：bulk leading-edge 基因集在单核各类型打分。
- `m2_selfcontained_overlap.py`：leading-edge Jaccard（旧口径，留档）。

## 4. 空间邻域富集（Python / squidpy）

- `m6_nhood_enrichment.py`：150 µm 邻接图，高髓系/高主细胞信号区 z 值。
- `m6_radius_sensitivity.py`：100/150/200/250 µm 半径敏感性。

## 5. 图版

- `make_figs_bc.py`（vm 早期）；出版级图 2B/S1/S2 由 client `make_figs_pub.py` 生成，过面板对齐、PDF 字号、碰撞审计。

## 口径红线（勿改）

- camera 双边；fry 双边解析；roast 双边方向（UpOrDown）。
- camera/fry FDR 全集内 BH；roast FDR 仅六重点内 BH，不可并列。
- 不主张"斑块内程序协同激活"；自包含结论标注归一化依赖与检验力限制。
- 单核 2v2、空间 1 参考片不作组间/因果推断。
