#!/usr/bin/env Rscript
# Figure 1 (four panels), 1240k sites.
# Run from paper_benchmarks/figures/: Rscript figure1_4panel.R
suppressMessages({library(ggplot2); library(grid)})

data_dir <- "../summary_data"
cols <- c("ldprio" = "#257de0", "PLINK preferred" = "#f47230", "PLINK" = "#8a8a8a")
th <- theme_minimal(base_size = 8.5) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
        axis.text = element_text(colour = "#666666"), axis.title = element_text(colour = "#191919"),
        plot.title = element_text(face = "bold", size = 9.5, colour = "#191919", hjust = 0.5),
        legend.position = "bottom", legend.title = element_blank(), legend.key.width = unit(1.3, "lines"),
        legend.text = element_text(colour = "#191919", size = 7.5), legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(4, 10, 2, 4))
pct <- function(x) paste0(x, "%")

# Panel A: Southern Arc low-coverage cohort (n = 91, <5%)
A <- read.csv(file.path(data_dir, "figure1_panelA_sa91.csv"))
A$method <- factor(A$method, c("PLINK", "PLINK preferred", "ldprio"))
pA <- ggplot(A, aes(called, 100 * share, colour = method)) +
  geom_point(data = subset(A, method == "PLINK"), shape = 21, size = 2.4, stroke = 0.55, fill = NA) +
  geom_point(data = subset(A, method != "PLINK"), size = 1.4, alpha = 0.9, stroke = 0) +
  scale_x_log10(limits = c(4.7e3, 6.2e4), breaks = c(5e3, 1e4, 2e4, 5e4), labels = c("5k", "10k", "20k", "50k")) +
  scale_y_continuous(limits = c(10, 75), breaks = seq(20, 70, 10), labels = pct) +
  scale_colour_manual(values = cols, guide = "none") +
  labs(title = "A. Low-coverage cohort (n = 91, <5% SNP coverage)", x = "Called sites per individual (log scale)", y = "Share of sites kept") + th

# Panel B: Controlled downsampling (20 ancient genomes x 5 levels, uniform vs mixed)
B <- read.csv(file.path(data_dir, "figure1_panelB_downsample.csv"))
B$method <- sub("PLINK 2", "PLINK", B$method)
B$design <- factor(B$design, c("single", "mixed"), c("One coverage level nominated", "All levels nominated together"))
B <- subset(B, !(method == "PLINK" & design != "One coverage level nominated"))
pB <- ggplot(B, aes(coverage, 100 * share, colour = method, linetype = design)) +
  geom_line(linewidth = 0.55) + geom_point(size = 1.3, stroke = 0) +
  scale_x_log10(breaks = c(5000, 15000, 30000, 60000, 120000), labels = c("5k", "15k", "30k", "60k", "120k"), expand = expansion(mult = 0.04)) +
  scale_y_continuous(limits = c(25, 80), breaks = seq(30, 70, 10), labels = pct) +
  scale_colour_manual(values = cols, guide = "none") + scale_linetype_manual(values = c("solid", "22")) +
  labs(title = "B. Controlled downsampling", x = "Called sites per individual (log scale)", y = "Share of sites kept") + th +
  guides(linetype = guide_legend(nrow = 2)) + theme(legend.position = "inside", legend.position.inside = c(0.99, 0.99), legend.justification = c(1, 1), legend.key.height = unit(0.8, "lines"), legend.background = element_rect(fill = "white", colour = NA))

# Panel C: Six Natufians nominated alone
D <- read.csv(file.path(data_dir, "figure1_panelC_natufians.csv"))
D$method <- factor(D$method, c("PLINK", "PLINK preferred", "ldprio"))
ord <- unique(D[order(D$called), c("sample", "called")])
short <- function(x) sub("_published$", "", x)
D$label <- factor(paste0(short(D$sample), "\n", formatC(D$called, format = "d", big.mark = ",")),
                  paste0(short(ord$sample), "\n", formatC(ord$called, format = "d", big.mark = ",")))
pC <- ggplot(D, aes(label, 100 * share, fill = method)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72) +
  scale_y_continuous(limits = c(0, 90), breaks = seq(0, 80, 20), labels = pct, expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = cols, guide = "none") +
  labs(title = "C. Six Natufians nominated alone", x = "Sample and called sites (sparsest left)", y = "Share of sites kept") + th +
  theme(axis.text.x = element_text(size = 7, lineheight = 0.9), panel.grid.major.x = element_blank())

# Panel D: Scaling with nominated samples
C <- read.csv(file.path(data_dir, "figure1_panelD_sweep.csv"))
C$method <- sub("PLINK 2", "PLINK", C$method)
C <- subset(C, !(method == "PLINK" & order != "Random order"))
C$order <- factor(C$order, c("Random order", "Sparsest first"))
pD <- ggplot(C, aes(extra, 100 * share, colour = method, linetype = order)) +
  geom_line(linewidth = 0.55) + geom_point(size = 1.3, stroke = 0) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10), breaks = c(0, 10, 100, 1000), labels = c("0", "10", "100", "1,000"), expand = expansion(mult = 0.04)) +
  scale_y_continuous(limits = c(25, 80), breaks = seq(30, 70, 10), labels = pct) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_linetype_manual(values = c("solid", "22"), labels = c("Extra samples in random order", "Sparsest extra samples first")) +
  labs(title = "D. Scaling with nominated samples", x = "Extra low-coverage samples nominated", y = "Natufians' mean share kept") + th +
  guides(linetype = guide_legend(nrow = 2)) + theme(legend.position = "inside", legend.position.inside = c(0.99, 0.99), legend.justification = c(1, 1), legend.key.height = unit(0.8, "lines"), legend.background = element_rect(fill = "white", colour = NA))

# Shared colour key
key <- ggplot(data.frame(m = factor(names(cols), names(cols)), x = 1, y = 1), aes(x, y, colour = m)) + geom_line() + geom_point(size = 2) +
  scale_colour_manual(values = cols, labels = c("ldprio", "PLINK --indep-preferred", "PLINK (standard)")) +
  guides(colour = guide_legend(override.aes = list(linewidth = 0.9))) + theme_void(base_size = 9) +
  theme(legend.position = "top", legend.title = element_blank(), legend.text = element_text(colour = "#191919", size = 8.5))
g <- ggplotGrob(key)$grobs; leg <- g[[which(sapply(g, function(x) x$name) == "guide-box")]]

for (fmt in c("png", "pdf")) {
  if (fmt == "png") png("figure1_4panel.png", width = 7.2, height = 6.4, units = "in", res = 300)
  else pdf("figure1_4panel.pdf", width = 7.2, height = 6.4)
  grid.newpage(); pushViewport(viewport(layout = grid.layout(3, 2, heights = unit(c(0.28, 1, 1), c("in", "null", "null")))))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:2)); grid.draw(leg); popViewport()
  print(pA, vp = viewport(layout.pos.row = 2, layout.pos.col = 1)); print(pB, vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
  print(pC, vp = viewport(layout.pos.row = 3, layout.pos.col = 1)); print(pD, vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
  invisible(dev.off())
}
cat("Wrote figure1_4panel.png and figure1_4panel.pdf\n")
