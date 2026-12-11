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
5. 权威输出：`results/01_genelevel_baseline.csv`、`02/03/04_*_focus.csv`、`13_permuted_20rep.csv` 等。

> 2026-12-10 在 R 4.6.2 重跑，13 个结果 CSV 与存档一致。脚本内绝对路径按 `R/README.md` 改为本机目录；`RANDALL_BASE` 环境变量可覆盖输出根目录。

## 3. 图 2A：全 320 集 KEGG 竞争性检验

- `R/fig2a_camera_kegg.R`：qn 矩阵 + `~patient+group`（27 参数、残差 df=25），camera 跑全部 320 个 KEGG 集（**不做 size 过滤**；加 10–500 过滤会使 FDR 轻微偏移）。
- 输出 `results/14_camera_kegg_full.csv`（Term/Direction/NGenes/PValue/FDR，320 行）。
- 结果：FDR<0.05 共 **130/320**（Up 125、Down 5）；六重点 P 与 FDR 与 `results/02_baseline_camera_focus.csv` 逐位一致（Lysosome 4.170e-10 / 5.044e-08，Proteasome 4.729e-10 / 5.044e-08，Phagosome 8.634e-09 / 6.907e-07，Antigen processing 1.738e-04 / 2.06e-03，NET formation 7.826e-03 / 0.02545，SLE 3.83e-03 / 0.01571）。
- `R/fig2a_plot_camera_kegg.R`：图 2A（top18 + 六重点菱形标注）。

## 4. 跨层与构成校正（Python）

- `n6_normalization.py`：三套归一化对照（raw / centered / qn）。
- `n3_deconvolution.py`：NNLS 估计 12 类比例；`n3_qn_sensitivity.py`：qn 下构成校正敏感性。
- `m4_bulk_le_in_sc.py`：bulk leading-edge 基因集在单核各类型打分。
- `m2_selfcontained_overlap.py`：leading-edge Jaccard。集内按 bulk t 降序取 top-12，两集交集 / 并集。

### 图 S2 口径更正（2026-12-11）

按正文口径（集内 t 降序 top-12）重算六个重点程序的两两 Jaccard，**APC↔SLE 的正确值为 0.0909（9/99 … 即 2/22），不是早期版本图与正文里的 0.043**。原因：SLE 在实测基因中为 51 个（原始 gmt 135 个），含 HLA-DRA 与 HLA-DRB5，与 APC 的 top-12 共享 2 个基因。最高值仍为 Phagosome↔APC = 0.091（与 APC↔SLE 并列），其余非零对 Lys↔APC、Prot↔APC、Phago↔NET 各 0.043。

- 权威矩阵：`results/m2_leadingedge_jaccard_focus6.csv`；绘图：`Python/m2_plot_focus6_heatmap.py`。
- 旧脚本曾落盘一个 28 集（top25 + 六重点）矩阵，与图注口径不符，已更名为 `m2_leadingedge_jaccard_top25_plus_focus_28sets.csv` 仅作留档，**不要用于图 S2**。

## 5. 空间邻域富集（Python / squidpy）

- `m6_nhood_enrichment.py`：150 µm 邻接图，高髓系/高主细胞信号区 z 值 → `results/m6_nhood_enrichment.csv`。
- `m6_radius_sensitivity.py`：100/150/200/250 µm 半径敏感性。
- 图 4C：`R/fig4c_nhood_z.R`（九片 z 全负，7/9 低于 −1.96）。
- 图 4A / 4B：`Python/redraw_fig4ab.py`（图 4A 三面板的第三块为 “Immune-programme score”，不带 “(background)”；图 4B 为九片 Moran's I，200 次置换，P 下限 ≈ 1/201 ≈ 0.005）。

## 6. 图版

- `make_figs_bc.py`（vm 早期）；出版级图 2B/S1/S2 由 client `make_figs_pub.py` 生成，过面板对齐、PDF 字号、碰撞审计。
- 注意：`out/fig/Fig3_panel_ABCD.png` 为旧版复合图（C 面板仍含 PADI4/ELANE/MPO、D 面板为细胞构成比而非 334 基因跨层得分），**不可入稿**；图 3 以四张独立面板为准。

## 口径红线（勿改）

- camera 双边；fry 双边解析；roast 双边方向（UpOrDown）。
- camera/fry FDR 全集内 BH；roast FDR 仅六重点内 BH，不可并列。
- 不主张「斑块内程序协同激活」；自包含结论标注归一化依赖与检验力限制。
- 单核 2v2、空间 1 参考片不作组间/因果推断。
- 置换 seed=20261209；比例置换 seed=20261213；nrot=9999。
