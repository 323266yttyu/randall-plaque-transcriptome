# Fig. 2A: competitive camera test on the full KEGG collection (320 sets)
# Backbone: paired design ~patient+group on the quantile-normalised bulk matrix (26 pairs, 27 parameters, residual df = 25).
# Inputs are produced by Python/export_for_limma.py and R/recon_bulk.R (expr_qn.csv / design.csv).
# Adjust BASE to your local checkout; KEGG gmt is in data/gmt/kegg.gmt.

suppressMessages(library(limma))
BASE <- Sys.getenv("RANDALL_BASE", unset = ".")
ex <- read.csv(file.path(BASE, "data/matrices/expr_qn.csv"), row.names = 1, check.names = FALSE)
de <- read.csv(file.path(BASE, "data/matrices/design.csv"), stringsAsFactors = FALSE)
stopifnot(all(de$sample %in% colnames(ex)))
ex <- as.matrix(ex[, de$sample])
storage.mode(ex) <- "double"
cat("matrix:", dim(ex), "\n")

de$group <- factor(de$group, levels = c("N", "P"))
de$patient <- factor(de$patient)
design <- model.matrix(~ patient + group, data = de)
cat("design cols:", ncol(design), " resid df:", nrow(design) - qr(design)$rank, "\n")

gmt <- readLines(file.path(BASE, "data/gmt/kegg.gmt"))
sets <- lapply(strsplit(gmt, "\t"), function(x) x[-c(1, 2)])
names(sets) <- sapply(strsplit(gmt, "\t"), `[`, 1)
sets <- lapply(sets, function(g) unique(intersect(g, rownames(ex))))
sz <- sapply(sets, length)
# No size filter: the manuscript reports all 320 KEGG sets (a 10-500 filter shifts the FDR slightly).
cat("KEGG sets total:", length(sets), "\n")

coef_name <- grep("^groupP$", colnames(design), value = TRUE)
cam <- camera(ex, sets, design, coef = coef_name, inter.gene.cor = 0.01)
cam$Term <- rownames(cam)
cam$NGenes <- sz[rownames(cam)]
cam$FDR_all <- p.adjust(cam$PValue, method = "BH")
cam <- cam[order(cam$PValue), ]
write.csv(cam, file.path(BASE, "results/14_camera_kegg_full.csv"), row.names = FALSE)

cat("camera sig FDR<0.05:", sum(cam$FDR_all < 0.05), "/", nrow(cam), "\n")
cat("direction Up:", sum(cam$FDR_all < 0.05 & cam$Direction == "Up"),
    " Down:", sum(cam$FDR_all < 0.05 & cam$Direction == "Down"), "\n")

# Cross-check against the archived six-programme table
focus <- c("Lysosome", "Proteasome", "Phagosome", "Antigen processing and presentation",
           "Neutrophil extracellular trap formation", "Systemic lupus erythematosus")
old <- read.csv(file.path(BASE, "results/02_baseline_camera_focus.csv"))
for (t in focus) {
  r <- cam[cam$Term == t, ]; o <- old[old$Term == t, ]
  if (nrow(r) == 1 && nrow(o) == 1)
    cat(sprintf("%-42s newP=%.4g oldP=%.4g  newFDR=%.4g oldFDR=%.4g  size=%d\n",
                t, r$PValue, o$camera_P, r$FDR_all, o$camera_FDR, r$NGenes))
}
# Expected: 130/320 significant (125 Up, 5 Down); the six programmes reproduce the archive digit for digit.
