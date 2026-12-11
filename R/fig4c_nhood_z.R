# Fig. 4C: neighbourhood enrichment z (high-myeloid vs high-principal) across the nine slides.
# Input: results/m6_nhood_enrichment.csv (columns: slide, z_myeloid_principal, n).
# Slide labels use the same naming as Fig. 4B (e.g. XY04-F39, XY01_446).

suppressMessages(library(ggplot2))
BASE <- Sys.getenv("RANDALL_BASE", unset = ".")
x <- read.csv(file.path(BASE, "results/m6_nhood_enrichment.csv"), stringsAsFactors = FALSE)
names(x)[1] <- "slide"
x$label <- sub("^V10M09-035_|^V12Y24-346_|^V19S25-020_", "", x$slide)

x <- x[order(x$z_myeloid_principal), ]
x$label <- factor(x$label, levels = x$label)
x$below <- x$z_myeloid_principal < -1.96
p <- ggplot(x, aes(z_myeloid_principal, label)) +
  geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.4) +
  geom_vline(xintercept = -1.96, colour = "#B03A2E", linetype = "dashed", linewidth = 0.5) +
  geom_col(aes(fill = below), width = 0.62) +
  geom_text(aes(label = sprintf("%.2f (n=%d)", z_myeloid_principal, n)),
            hjust = -0.08, size = 3.1, colour = "grey15") +
  annotate("text", x = -2.05, y = 9.55, label = "z = -1.96", colour = "#B03A2E", size = 3.0, hjust = 1.05) +
  scale_fill_manual(values = c(`TRUE` = "#1F4E79", `FALSE` = "#C9D6E2"), guide = "none") +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.9))) +
  scale_x_continuous(limits = c(-14, 1.2), breaks = seq(-14, 0, 2)) +
  labs(x = "Neighbourhood enrichment z (high-myeloid vs high-principal)", y = NULL,
       title = "Neighbourhood enrichment z across 9 slides",
       subtitle = "Negative in 9/9 slides; below -1.96 in 7/9") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        plot.title = element_text(face = "bold", size = 11.5),
        plot.subtitle = element_text(size = 9.5, colour = "grey30"),
        axis.text.y = element_text(size = 9.5))
ggsave(file.path(BASE, "figures/Fig4C_nhood_z.png"), p, width = 7.4, height = 5.4, dpi = 300, bg = "white")
cat("ok\n")
