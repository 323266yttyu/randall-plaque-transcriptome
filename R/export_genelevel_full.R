# Export full qn gene-level table (t, P.Value, adj.P.Val) for QQ/manhattan diagnostics.
# Reproduces recon_bulk.R module 01 exactly (~patient+group, qn matrix, eBayes).
suppressPackageStartupMessages(library(limma))
dir <- 'C:/Users/Administrator/WorkBuddy/limma_pkg'
matdir <- file.path(dir, 'matrices')
outdir <- 'C:/Users/Administrator/AppData/Local/Doubao/User Data/Default/.doubao/agent_mode/workspace/v1.8/recon_run'

design <- read.csv(file.path(matdir,'design.csv'), stringsAsFactors=FALSE)
design$patient <- factor(design$patient); design$group <- factor(design$group, levels=c('N','P'))
expr <- read.csv(file.path(matdir,'expr_qn.csv'), row.names=1, check.names=FALSE)
expr <- expr[, design$sample]
stopifnot(all(colnames(expr) == design$sample))

des0 <- model.matrix(~ patient + group, data=design)
coef_name <- grep('^group', colnames(des0), value=TRUE)
fit0 <- lmFit(expr, des0); fit0 <- eBayes(fit0)
tt <- topTable(fit0, coef=coef_name, number=Inf, sort.by='none')
tt$gene <- rownames(tt)
tt <- tt[!duplicated(tt$gene), c('gene','logFC','AveExpr','t','P.Value','adj.P.Val','B')]
write.csv(tt, file.path(outdir,'01b_genelevel_full_qn.csv'), row.names=FALSE)
cat('n_genes', nrow(tt), 'min_FDR', min(tt$adj.P.Val), 'nominal', sum(tt$P.Value<0.05), '\n')
cat('mean_t', mean(tt$t), 'sd_t', sd(tt$t), 't_pos', sum(tt$t>0), 't_neg', sum(tt$t<0), '\n')
