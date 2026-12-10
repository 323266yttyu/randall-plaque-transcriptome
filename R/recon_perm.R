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

design <- read.csv(file.path(matdir,'design.csv'), stringsAsFactors=FALSE)
design$patient <- factor(design$patient); design$group <- factor(design$group, levels=c('N','P'))
prop <- read.csv(file.path(dir,'n3_proportions.csv'), row.names=1, check.names=FALSE)
eqn <- read.csv(file.path(matdir,'expr_qn.csv'), row.names=1, check.names=FALSE)
eqn <- eqn[, design$sample]
dqn <- design

adj <- colnames(prop)[-1]
keep_pars <- c('Collecting duct principal','Fibroblast','Pericyte','Proximal tubule','Smooth muscle','T / NK')
mk <- function(d, extra=NULL){
  f <- as.formula(paste('~ patient', if(length(extra)) paste0('+ `',extra,'`',collapse=' '), '+ group'))
  model.matrix(f, data=d)
}
co <- function(m) grep('^group', colnames(m), value=TRUE)
prop_mat <- as.matrix(prop[dqn$sample, adj])

run_perm <- function(extra, nrep=20, seed=20261209){
  set.seed(seed)
  pk <- integer(nrep); pg <- integer(nrep)
  for (r in 1:nrep){
    perm <- prop_mat[sample(nrow(prop_mat)), , drop=FALSE]
    dperm <- dqn; dperm[, adj] <- perm
    dp <- mk(dperm, extra)
    ck <- camera(eqn, index=kegg, design=dp, contrast=co(dp))
    cg <- camera(eqn, index=gobp, design=dp, contrast=co(dp))
    pk[r] <- sum(ck$FDR<0.05); pg[r] <- sum(cg$FDR<0.05)
  }
  list(pk=pk, pg=pg)
}
pf <- run_perm(adj, seed=20261209)
pp <- run_perm(keep_pars, seed=20261213)

cat('FULL KEGG per-rep:', paste(pf$pk, collapse=','), '\n')
cat('FULL GO-BP per-rep:', paste(pf$pg, collapse=','), '\n')
cat('PAR KEGG per-rep:', paste(pp$pk, collapse=','), '\n')
cat('PAR GO-BP per-rep:', paste(pp$pg, collapse=','), '\n')

# 观测值（full=22 KEGG/22 GO-BP；par=5 KEGG/16 GO-BP）
obs <- data.frame(model=c('full','full','parsimonious','parsimonious'),
  test=c('KEGG','GO-BP','KEGG','GO-BP'),
  obs=c(22,22,5,16),
  min=c(min(pf$pk),min(pf$pg),min(pp$pk),min(pp$pg)),
  median=c(median(pf$pk),median(pf$pg),median(pp$pk),median(pp$pg)),
  max=c(max(pf$pk),max(pf$pg),max(pp$pk),max(pp$pg)),
  mean=c(round(mean(pf$pk),1),round(mean(pf$pg),1),round(mean(pp$pk),1),round(mean(pp$pg),1)))
obs$empP <- c((sum(pf$pk>=22)+1)/21, (sum(pf$pg>=22)+1)/21,
              (sum(pp$pk>=5)+1)/21, (sum(pp$pg>=16)+1)/21)
write.csv(obs, file.path(outdir,'13_permuted_20rep.csv'), row.names=FALSE)
cat('\n=== permuted summary ===\n'); print(obs)
