# Fig. 2A: -log10(competitive FDR) lollipop, top 18 sets plus the six focus programmes.
# Reads results/14_camera_kegg_full.csv from R/fig2a_camera_kegg.R.

suppressMessages(library(ggplot2))
BASE <- Sys.getenv("RANDALL_BASE", unset = ".")
cam <- read.csv(file.path(BASE, "results/14_camera_kegg_full.csv"), stringsAsFactors = FALSE)
cam$neglogFDR <- -log10(cam$FDR)
focus <- c("Lysosome", "Proteasome", "Phagosome", "Antigen processing and presentation",
           "Neutrophil extracellular trap formation", "Systemic lupus erythematosus")
cam <- cam[order(cam$PValue), ]
sel <- unique(c(head(cam$Term, 18), focus))
top <- cam[cam$Term %in% sel, ]
top$is_focus <- top$Term %in% focus
ord <- top$Term[order(top$neglogFDR)]
top$Term <- factor(top$Term, levels = ord)
top$Direction <- factor(top$Direction, levels = c("Up", "Down"))
nup <- sum(cam$FDR < 0.05 & cam$Direction == "Up")
ndn <- sum(cam$FDR < 0.05 & cam$Direction == "Down")

p <- ggplot(top, aes(x = neglogFDR, y = Term)) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "grey45", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = neglogFDR, y = Term, yend = Term), colour = "grey88", linewidth = 0.4) +
  geom_point(aes(size = NGenes, fill = Direction, shape = is_focus), colour = "grey25", stroke = 0.4) +
  scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 23), guide = "none") +
  scale_fill_manual(values = c(Up = "#B03A2E", Down = "#1F4E79"),
                    labels = c(sprintf("Up  (n=%d)", nup), sprintf("Down  (n=%d)", ndn)),
                    name = "Direction") +
  scale_size_continuous(range = c(1.5, 7.5), name = "Gene-set size") +
  labs(x = expression(-log[10] * " competitive FDR"), y = NULL,
       title = "Competitive camera test, KEGG (GSE73680, qn, n = 26 pairs)",
       subtitle = sprintf("%d/320 sets FDR<0.05. Dashed line FDR=0.05; diamonds mark the six focus programmes.",
                          sum(cam$FDR < 0.05))) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        plot.title = element_text(face = "bold", size = 12.5),
        plot.subtitle = element_text(size = 9.5, colour = "grey30"),
        axis.text.y = element_text(size = 9),
        legend.position = "right", legend.key.size = unit(0.45, "cm"),
        legend.title = element_text(size = 9.5), legend.text = element_text(size = 9)) +
  guides(fill = guide_legend(override.aes = list(shape = 21, size = 4, colour = "grey25")))
ggsave(file.path(BASE, "figures/Fig2A_camera_kegg.png"), p, width = 8.4, height = 6.8, dpi = 300, bg = "white")
ggsave(file.path(BASE, "figures/Fig2A_camera_kegg.pdf"), p, width = 8.4, height = 6.8, bg = "white")
cat("saved; sets plotted:", nrow(top), "\n")
