suppressMessages(library(limma))
d <- "/home/user/Doubao/chats/606101212221954/stone_sc"
ex <- read.csv(file.path(d,"v11/out/matrices/expr_qn.csv"), row.names=1, check.names=FALSE)
de <- read.csv(file.path(d,"v11/out/matrices/design.csv"), stringsAsFactors=FALSE)
stopifnot(all(de$sample %in% colnames(ex)))
ex <- as.matrix(ex[, de$sample])
storage.mode(ex) <- "double"
cat("matrix:", dim(ex), "\n")
de$group <- factor(de$group, levels=c("N","P"))
de$patient <- factor(de$patient)
design <- model.matrix(~ patient + group, data=de)
cat("design cols:", ncol(design), " resid df:", nrow(design)-qr(design)$rank, "\n")

# kegg.gmt
gmt <- readLines(file.path(d,"v11/data/gmt/kegg.gmt"))
sets <- lapply(strsplit(gmt,"\t"), function(x) x[-c(1,2)])
names(sets) <- sapply(strsplit(gmt,"\t"), `[`, 1)
sets <- lapply(sets, function(g) unique(intersect(g, rownames(ex))))
sz <- sapply(sets,length)
keep <- sz>=1
cat("KEGG sets total:", length(sets), " kept(all):", sum(keep), "\n")
idx <- sets[keep]

coef_name <- grep("^groupP$", colnames(design), value=TRUE)
cam <- camera(ex, idx, design, coef=coef_name, inter.gene.cor=0.01)
cam$Term <- rownames(cam)
cam$NGenes <- sz[rownames(cam)]
cam$FDR_all <- p.adjust(cam$PValue, method="BH")
cam <- cam[order(cam$PValue),]
write.csv(cam, file.path(d,"fig2A/camera_kegg_qn.csv"), row.names=FALSE)
cat("camera sig FDR<0.05:", sum(cam$FDR_all<0.05), "/", nrow(cam), "\n")
cat("direction Up:", sum(cam$Direction=="Up"), " Down:", sum(cam$Direction=="Down"), "\n")
print(head(cam[,c("Term","NGenes","PValue","FDR_all","Direction")], 12))

# 六重点核对
focus <- c("Lysosome","Proteasome","Phagosome","Antigen processing and presentation",
           "Neutrophil extracellular trap formation","Systemic lupus erythematosus")
cat("\n--- 六重点 vs 存档 02_baseline_camera_focus.csv ---\n")
old <- read.csv(file.path(d,"repo_archive/results/02_baseline_camera_focus.csv"))
for (t in focus) {
  r <- cam[cam$Term==t,]; o <- old[old$Term==t,]
  if (nrow(r)==1 && nrow(o)==1)
    cat(sprintf("%-42s newP=%.4g oldP=%.4g  newFDR=%.4g oldFDR=%.4g  size=%d\n",
        t, r$PValue, o$camera_P, r$FDR_all, o$camera_FDR, r$NGenes))
}
