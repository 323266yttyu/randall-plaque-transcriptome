# Reproduce results/05b_full_camera_wholelibrary_focus.csv
# Full (11-type composition-adjusted) camera over all 320 KEGG sets; FDR = BH across the whole KEGG library.
# Inputs (local working copies, not redistributed in repo): qn expression matrix (expr_qn.csv),
# design.csv, n3_proportions.csv, kegg.gmt. Model: ~ patient + 11 cell-type proportions + group.
suppressPackageStartupMessages(library(limma))

read_gmt <- function(path) {
  ln <- strsplit(readLines(path, warn=FALSE), '\t')
  setNames(lapply(ln, function(x) x[-(1:2)]), sapply(ln, function(x) x[1]))
}
kegg <- read_gmt('kegg.gmt')
focus_terms <- c('Lysosome', 'Proteasome', 'Phagosome',
                 'Antigen processing and presentation',
                 'Neutrophil extracellular trap formation',
                 'Systemic lupus erythematosus')

design <- read.csv('design.csv', stringsAsFactors=FALSE)
design$patient <- factor(design$patient); design$group <- factor(design$group, levels=c('N','P'))
prop <- read.csv('n3_proportions.csv', row.names=1, check.names=FALSE)
expr <- read.csv('expr_qn.csv', row.names=1, check.names=FALSE)
design <- merge(design, prop, by.x='sample', by.y='row.names')
expr <- expr[, design$sample]
prop_cols <- colnames(prop); adj <- prop_cols[-1]

fml_full <- as.formula(paste('~ patient +', paste0('`', adj, '`', collapse=' + '), '+ group'))
desF <- model.matrix(fml_full, data=design)
coF <- grep('^group', colnames(desF), value=TRUE)

ck <- camera(expr, index=kegg, design=desF, contrast=coF)
out <- data.frame(model='full', Term=rownames(ck), NGenes=ck$NGenes, Direction=ck$Direction,
                  camera_P=ck$PValue, camera_FDR_wholelibrary_BH=ck$FDR,
                  FDR_scope='BH across all 320 KEGG sets; full = 11-type composition-adjusted model')
out <- out[out$Term %in% focus_terms, ]
out <- out[match(focus_terms, out$Term), ]
write.csv(out, 'results/05b_full_camera_wholelibrary_focus.csv', row.names=FALSE)
print(out)
