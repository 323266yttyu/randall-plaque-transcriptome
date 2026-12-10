# R/ 复现脚本说明（bulk 主分析，GSE73680，qn 主分析）

本目录存放 client Windows（R 4.6.2 + limma）跑的 bulk 主分析脚本，与稿件 v1.8 的 qn 主分析口径一致。

## 脚本清单
- `recon_bulk.R`：主分析。~patient+group 配对线性模型（26 对，df=25），逐基因 + camera/fry/roast 六重点与全库，full/parsimonious 构成校正，13/22 两子集，七基因复现。
- `recon_perm.R`：20 次比例置换对照（full / parsimonious），经验 P 用 (k+1)/(N+1) 平滑。
- `export_genelevel_full.R`：导出全基因 qn 表（t, P, adj.P.Val）供 QQ/诊断图。

## 运行前置
脚本内 `dir <- '.../limma_pkg'` 与 `outdir <- '.../recon_run'` 为原机绝对路径，移植时改为本机对应目录：
- `matrices/design.csv`（26 对设计）
- `matrices/expr_qn.csv`（分位数归一化表达矩阵，主分析）
- `n3_proportions.csv`（NNLS 去卷积比例，构成校正输入）
- `kegg.gmt`（320 集）、`go_bp.gmt`（5406 集）

原始 GEO 文件（GSE73680）不在仓库内，按编号从 NCBI GEO 下载后自行归一化得到 qn 矩阵。

## 检验口径（勿改）
- camera 双边竞争；fry 双边解析自包含；roast/mroast 双边方向（UpOrDown），nrot=9999，seed=20261209。
- camera/fry FDR 全集内 BH；roast FDR 仅在事后选定的六重点内 BH；三者不并列比较。
- 权威输出见 `../results/`，2026-12-10 在 R 4.6.2 重跑，与存档逐项 maxDelta=0（零漂移）。
