suppressPackageStartupMessages(library(limma))
dir <- 'C:/Users/Administrator/WorkBuddy/limma_pkg'
matdir <- file.path(dir, 'matrices')
outdir <- 'C:/Users/Administrator/AppData/Local/Doubao/User Data/Default/.doubao/agent_mode/workspace/v1.8/recon_run'

read_gmt <- function(path) {
  ln <- strsplit(readLines(path, warn=FALSE), '\t')
  setNames(lapply(ln, function(x) x[-(1:2)]), sapply(ln, function(x) x[1]))
}
kegg <- read_gmt(file.path(dir, 'kegg.gmt'))
gobp <- read_gmt(file.path(dir, 'go_bp.gmt'))
focus_terms <- c('Lysosome','Proteasome','Phagosome',
  'Antigen processing and presentation',
  'Neutrophil extracellular trap formation','Systemic lupus erythematosus')
focus <- kegg[focus_terms]

design <- read.csv(file.path(matdir,'design.csv'), stringsAsFactors=FALSE)
design$patient <- factor(design$patient); design$group <- factor(design$group, levels=c('N','P'))
prop <- read.csv(file.path(dir,'n3_proportions.csv'), row.names=1, check.names=FALSE)
expr <- read.csv(file.path(matdir,'expr_qn.csv'), row.names=1, check.names=FALSE)
design <- merge(design, prop, by.x='sample', by.y='row.names')
expr <- expr[, design$sample]
stopifnot(all(colnames(expr) == design$sample))

prop_cols <- colnames(prop); adj <- prop_cols[-1]
keep_pars <- c('Collecting duct principal','Fibroblast','Pericyte','Proximal tubule','Smooth muscle','T / NK')

coef_name <- function(des) grep('^group', colnames(des), value=TRUE)

## ---- 1. 逐基因 baseline (~patient+group) ----
des0 <- model.matrix(~ patient + group, data=design)
fit0 <- lmFit(expr, des0); fit0 <- eBayes(fit0)
tt <- topTable(fit0, coef=coef_name(des0), number=Inf, sort.by='none')
tt$gene <- rownames(tt)
tt <- tt[!duplicated(tt$gene),]
gene_stats <- data.frame(
  n_genes=nrow(tt),
  min_FDR=min(tt$adj.P.Val),
  nominal_lt05=sum(tt$P.Value<0.05),
  t_pos=sum(tt$t>0), t_neg=sum(tt$t<0),
  mean_t=mean(tt$t), sd_t=sd(tt$t)
)
write.csv(gene_stats, file.path(outdir,'01_genelevel_baseline.csv'), row.names=FALSE)
cat('=== 01 gene-level baseline ===\n'); print(gene_stats)

## ---- 2. baseline camera 六重点 + 全库命中计数 ----
ck0 <- camera(expr, index=kegg, design=des0, contrast=coef_name(des0))
cg0 <- camera(expr, index=gobp, design=des0, contrast=coef_name(des0))
base_focus <- data.frame(Term=focus_terms,
  camera_P=ck0[focus_terms,'PValue'], camera_FDR=ck0[focus_terms,'FDR'])
write.csv(base_focus, file.path(outdir,'02_baseline_camera_focus.csv'), row.names=FALSE)
cat('=== 02 baseline camera focus ===\n'); print(base_focus)
cat('baseline KEGG FDR<0.05:', sum(ck0$FDR<0.05), ' GO-BP:', sum(cg0$FDR<0.05), '\n')

## ---- 3. baseline fry 六重点（全集内 BH） ----
fk0 <- fry(expr, index=kegg, design=des0, contrast=coef_name(des0))
fry_focus <- data.frame(Term=focus_terms,
  fry_P=fk0[focus_terms,'PValue'], fry_FDR=fk0[focus_terms,'FDR'])
write.csv(fry_focus, file.path(outdir,'03_baseline_fry_focus.csv'), row.names=FALSE)
cat('=== 03 baseline fry focus ===\n'); print(fry_focus)

## ---- 4. baseline 双边 roast 六重点（nrot=9999, seed=20261209） ----
set.seed(20261209)
ro0 <- mroast(expr, index=focus, design=des0, contrast=coef_name(des0), nrot=9999)
ro0$FDR_focus <- p.adjust(ro0$PValue, method='BH')
roast_base <- data.frame(Term=focus_terms,
  roast_P=ro0[focus_terms,'PValue'], roast_FDR_focus=ro0[focus_terms,'FDR_focus'],
  Direction=ro0[focus_terms,'Direction'])
write.csv(roast_base, file.path(outdir,'04_baseline_roast_focus.csv'), row.names=FALSE)
cat('=== 04 baseline roast focus (UpOrDown) ===\n'); print(roast_base)

## ---- 5. full / parsimonious camera 六重点 ----
desF <- model.matrix(as.formula(paste('~ patient +', paste0('`',adj,'`',collapse=' + '), '+ group')), data=design)
desP <- model.matrix(as.formula(paste('~ patient +', paste0('`',keep_pars,'`',collapse=' + '), '+ group')), data=design)
cam_mod <- function(des, tag) {
  ck <- camera(expr, index=focus, design=des, contrast=coef_name(des))
  data.frame(model=tag, Term=focus_terms, camera_P=ck[focus_terms,'PValue'], camera_FDR=ck[focus_terms,'FDR'])
}
cam_models <- rbind(cam_mod(des0,'baseline'), cam_mod(desF,'full'), cam_mod(desP,'parsimonious'))
write.csv(cam_models, file.path(outdir,'05_camera_by_model_focus.csv'), row.names=FALSE)
cat('=== 05 camera by model focus ===\n'); print(cam_models)

## ---- 6. full / parsimonious fry+roast 六重点 ----
adj_mod <- function(des, tag) {
  fk <- fry(expr, index=focus, design=des, contrast=coef_name(des))
  set.seed(20261209)
  ro <- mroast(expr, index=focus, design=des, contrast=coef_name(des), nrot=9999)
  ro$FDR_focus <- p.adjust(ro$PValue, method='BH')
  data.frame(model=tag, Term=focus_terms,
    fry_P=fk[focus_terms,'PValue'], fry_FDR=fk[focus_terms,'FDR'],
    roast_P=ro[focus_terms,'PValue'], roast_FDR_focus=ro[focus_terms,'FDR_focus'])
}
adj_tbl <- rbind(adj_mod(desF,'full'), adj_mod(desP,'parsimonious'))
write.csv(adj_tbl, file.path(outdir,'06_adjusted_fry_roast_focus.csv'), row.names=FALSE)
cat('=== 06 adjusted fry/roast focus ===\n'); print(adj_tbl)

## ---- 7. 全库命中计数（baseline/full/parsimonious） ----
hit_count <- function(des, tag) {
  ck <- camera(expr, index=kegg, design=des, contrast=coef_name(des))
  cg <- camera(expr, index=gobp, design=des, contrast=coef_name(des))
  data.frame(model=tag, KEGG=sum(ck$FDR<0.05), GO_BP=sum(cg$FDR<0.05),
    n_kegg=nrow(ck), n_gobp=nrow(cg), df_resid=nrow(design)-qr(des)$rank)
}
hits <- rbind(hit_count(des0,'baseline'), hit_count(desF,'full'), hit_count(desP,'parsimonious'))
write.csv(hits, file.path(outdir,'07_camera_hits_by_model.csv'), row.names=FALSE)
cat('=== 07 camera hits by model ===\n'); print(hits)

## ---- 8. full 校正后残留清单 ----
ckF <- camera(expr, index=kegg, design=desF, contrast=coef_name(desF))
cgF <- camera(expr, index=gobp, design=desF, contrast=coef_name(desF))
res_k <- data.frame(Library='KEGG', Term=rownames(ckF), PValue=ckF$PValue, FDR=ckF$FDR)
res_g <- data.frame(Library='GO-BP', Term=rownames(cgF), PValue=cgF$PValue, FDR=cgF$FDR)
res_all <- rbind(res_k[res_k$FDR<0.05,], res_g[res_g$FDR<0.05,])
write.csv(res_all, file.path(outdir,'08_residual_full_qn.csv'), row.names=FALSE)
cat('=== 08 residual full: KEGG', sum(res_k$FDR<0.05), ' GO-BP', sum(res_g$FDR<0.05), '\n')

## ---- 9. 去卷积有效性 T/NK vs CD3 ----
tnk <- prop[design$sample, 'T / NK']
cd3 <- colMeans(expr[c('CD3D','CD3E','CD3G'), design$sample])
v1 <- cor.test(tnk, cd3, method='pearson')
pairs <- unique(design$patient)
diff_tnk <- sapply(pairs, function(pt){
  s <- design[design$patient==pt,]; n <- s$sample[s$group=='N']; p <- s$sample[s$group=='P']
  as.numeric(prop[p,'T / NK']) - as.numeric(prop[n,'T / NK'])
})
diff_cd3 <- sapply(pairs, function(pt){
  s <- design[design$patient==pt,]; n <- s$sample[s$group=='N']; p <- s$sample[s$group=='P']
  mean(expr[c('CD3D','CD3E','CD3G'),p]) - mean(expr[c('CD3D','CD3E','CD3G'),n])
})
v2 <- cor.test(diff_tnk, diff_cd3, method='pearson')
val <- data.frame(metric=c('T/NK prop vs CD3 sample-level','T/NK paired diff vs CD3 paired diff'),
  rho=c(v1$estimate, v2$estimate), p=c(v1$p.value, v2$p.value))
write.csv(val, file.path(outdir,'09_validity_qn.csv'), row.names=FALSE)
cat('=== 09 validity ===\n'); print(val)

## ---- 10. 六重点集内平均 log2 差（患者级） ----
eff_rows <- lapply(focus_terms, function(term) {
  g <- intersect(focus[[term]], rownames(expr))
  dset <- sapply(pairs, function(pt){
    s <- design[design$patient==pt,]; n <- s$sample[s$group=='N']; p <- s$sample[s$group=='P']
    mean(expr[g,p]) - mean(expr[g,n])
  })
  tt2 <- t.test(dset)
  data.frame(Term=term, n_genes=length(g), mean_log2diff=mean(dset),
    ci_lo=tt2$conf.int[1], ci_hi=tt2$conf.int[2], p=tt2$p.value)
})
eff <- do.call(rbind, eff_rows)
write.csv(eff, file.path(outdir,'10_focus_effect_qn.csv'), row.names=FALSE)
cat('=== 10 focus effect ===\n'); print(eff)

## ---- 11. 13 对纯 CaOx 子集 camera + roast ----
pure13 <- c(19,20,22,31,33,34,38,41,42,43,46,48,49)
mix9 <- c(18,29,35,47,50,52,53,54,56)
caox22 <- c(pure13, mix9)
run_sub <- function(pts, label) {
  ds <- design[design$patient %in% pts,]; ds <- droplevels(ds)
  es <- as.matrix(expr[, ds$sample])
  des_s <- model.matrix(~ patient + group, data=ds)
  ck <- camera(es, index=kegg, design=des_s, contrast=coef_name(des_s))
  ck$FDR <- p.adjust(ck$PValue, method='BH')
  set.seed(20261209)
  ro <- roast(es, index=focus, design=des_s, contrast=coef_name(des_s), nrot=9999)
  ro$FDR_focus <- p.adjust(ro$PValue, method='BH')
  data.frame(subset=label, Term=focus_terms,
    camP=ck[focus_terms,'PValue'], camFDR=ck[focus_terms,'FDR'],
    roastP=ro[focus_terms,'PValue'], roastFDR=ro[focus_terms,'FDR_focus'],
    n_pairs=length(pts), df_resid=nrow(des_s)-qr(des_s)$rank,
    kegg_sig=sum(ck$FDR<0.05))
}
sub13 <- run_sub(pure13, '13pure')
sub22 <- run_sub(caox22, '22caox')
write.csv(rbind(sub13, sub22), file.path(outdir,'11_subset_13vs22.csv'), row.names=FALSE)
cat('=== 11 subsets ===\n'); print(rbind(sub13, sub22))

## ---- 12. m10 七基因复现 ----
tag <- data.frame(gene=c('LCN2','IL11','PTGS1','GPX3','MMD','SLC12A1','NALCN'),
  orig_dir=c('Up','Up','Up','Up','Up','Down','Down'), stringsAsFactors=FALSE)
res <- merge(tag, tt[,c('gene','logFC','t','P.Value','adj.P.Val')], by='gene', all.x=TRUE)
res <- res[match(tag$gene, res$gene),]
write.csv(res, file.path(outdir,'12_m10_seven_genes.csv'), row.names=FALSE)
cat('=== 12 m10 seven genes; min FDR overall:', min(tt$adj.P.Val), '\n'); print(res)

cat('\nDONE\n')
