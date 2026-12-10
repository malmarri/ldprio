#!/usr/bin/env Rscript
# Figure 1 (four panels), 1240k sites — 600 dpi PNG + vector PDF.
# Run from paper_benchmarks/figures/: Rscript figure1_4panel.R
suppressMessages({library(ggplot2); library(grid)})

data_dir <- "../summary_data"
cols <- c("ldprio" = "#257de0", "PLINK preferred" = "#f47230", "PLINK" = "#7a7a7a")

th <- theme_minimal(base_size = 9.0) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "#ebebeb", linewidth = 0.35),
    axis.line = element_line(colour = "#333333", linewidth = 0.45),
    axis.ticks = element_line(colour = "#333333", linewidth = 0.4),
    axis.ticks.length = unit(2.5, "pt"),
    axis.text = element_text(colour = "#333333", size = 8.2),
    axis.title = element_text(colour = "#111111", size = 8.8),
    axis.title.x = element_text(margin = margin(t = 5)),
    axis.title.y = element_text(margin = margin(r = 5)),
    plot.title = element_text(face = "bold", size = 9.0, colour = "#111111", hjust = 0, margin = margin(b = 6)),
    plot.title.position = "plot",
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.key.width = unit(1.4, "lines"),
    legend.text = element_text(colour = "#191919", size = 7.6),
    legend.margin = margin(2, 4, 2, 4),
    plot.margin = margin(6, 12, 8, 6)
  )

pct <- function(x) paste0(x, "%")

# Panel A: Southern Arc low-coverage cohort (n = 91, <5% SNP coverage)
A <- read.csv(file.path(data_dir, "figure1_panelA_sa91.csv"))
A$method <- factor(A$method, c("PLINK", "PLINK preferred", "ldprio"))
pA <- ggplot(A, aes(called, 100 * share, colour = method)) +
  geom_point(data = subset(A, method == "PLINK"), shape = 21, size = 2.4, stroke = 0.55, fill = NA) +
  geom_point(data = subset(A, method != "PLINK"), size = 1.65, alpha = 0.88, stroke = 0) +
  scale_x_log10(limits = c(4.7e3, 6.2e4), breaks = c(5e3, 1e4, 2e4, 5e4), labels = c("5k", "10k", "20k", "50k")) +
  scale_y_continuous(limits = c(10, 75), breaks = seq(20, 70, 10), labels = pct, expand = expansion(mult = c(0.02, 0.02))) +
  scale_colour_manual(values = cols, guide = "none") +
  labs(title = "A   Low-coverage cohort (n = 91, <5% SNP coverage)",
       x = "Called sites per individual (log scale)", y = "Share of sites kept") + th

# Panel B: Controlled downsampling
B <- read.csv(file.path(data_dir, "figure1_panelB_downsample.csv"))
B$method <- sub("PLINK 2", "PLINK", B$method)
B$design <- factor(B$design, c("single", "mixed"), c("One coverage level nominated", "All levels nominated together"))
B <- subset(B, !(method == "PLINK" & design != "One coverage level nominated"))
pB <- ggplot(B, aes(coverage, 100 * share, colour = method, linetype = design)) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 1.8, stroke = 0) +
  scale_x_log10(breaks = c(5000, 15000, 30000, 60000, 120000),
                labels = c("5k", "15k", "30k", "60k", "120k"), expand = expansion(mult = 0.04)) +
  scale_y_continuous(limits = c(25, 80), breaks = seq(30, 80, 10), labels = pct, expand = expansion(mult = c(0.02, 0.02))) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_linetype_manual(values = c("solid", "22")) +
  labs(title = "B   Controlled downsampling",
       x = "Called sites per individual (log scale)", y = "Share of sites kept") + th +
  guides(linetype = guide_legend(nrow = 2)) +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1),
        legend.key.height = unit(0.85, "lines"),
        legend.background = element_rect(fill = alpha("white", 0.92), colour = "#d8d8d8", linewidth = 0.35))

# Panel C: Six Natufians nominated alone
D <- read.csv(file.path(data_dir, "figure1_panelC_natufians.csv"))
D$method <- factor(D$method, c("PLINK", "PLINK preferred", "ldprio"))
ord <- unique(D[order(D$called), c("sample", "called")])
short <- function(x) sub("_published$", "", x)
D$label <- factor(paste0(short(D$sample), "\n", formatC(D$called, format = "d", big.mark = ",")),
                  paste0(short(ord$sample), "\n", formatC(ord$called, format = "d", big.mark = ",")))
pC <- ggplot(D, aes(label, 100 * share, fill = method)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.72, colour = "white", linewidth = 0.25) +
  scale_y_continuous(limits = c(0, 90), breaks = seq(0, 80, 20), labels = pct, expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = cols, guide = "none") +
  labs(title = "C   Six Natufians nominated alone",
       x = "Sample and called sites (sparsest left)", y = "Share of sites kept") + th +
  theme(axis.text.x = element_text(size = 7.3, lineheight = 0.95))

# Panel D: Scaling with nominated samples
C <- read.csv(file.path(data_dir, "figure1_panelD_sweep.csv"))
C$method <- sub("PLINK 2", "PLINK", C$method)
C <- subset(C, !(method == "PLINK" & order != "Random order"))
C$order <- factor(C$order, c("Random order", "Sparsest first"))
pD <- ggplot(C, aes(extra, 100 * share, colour = method, linetype = order)) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 1.8, stroke = 0) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10),
                     breaks = c(0, 10, 100, 1000), labels = c("0", "10", "100", "1,000"),
                     expand = expansion(mult = 0.04)) +
  scale_y_continuous(limits = c(25, 80), breaks = seq(30, 80, 10), labels = pct, expand = expansion(mult = c(0.02, 0.02))) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_linetype_manual(values = c("solid", "22"),
                        labels = c("Extra samples in random order", "Sparsest extra samples first")) +
  labs(title = "D   Scaling with nominated samples",
       x = "Extra low-coverage samples nominated", y = "Natufians' mean share kept") + th +
  guides(linetype = guide_legend(nrow = 2)) +
  theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1),
        legend.key.height = unit(0.85, "lines"),
        legend.background = element_rect(fill = alpha("white", 0.92), colour = "#d8d8d8", linewidth = 0.35))

# Shared top colour key
key <- ggplot(data.frame(m = factor(names(cols), names(cols)), x = 1, y = 1), aes(x, y, colour = m)) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.4) +
  scale_colour_manual(values = cols, labels = c("ldprio", "PLINK --indep-preferred", "PLINK (standard)")) +
  guides(colour = guide_legend(override.aes = list(linewidth = 1.0))) +
  theme_void(base_size = 9.5) +
  theme(legend.position = "top", legend.title = element_blank(),
        legend.text = element_text(colour = "#111111", size = 8.8, margin = margin(r = 10)))
g <- ggplotGrob(key)$grobs
leg <- g[[which(sapply(g, function(x) x$name) == "guide-box")]]

for (fmt in c("png", "pdf")) {
  if (fmt == "png") png("figure1_4panel.png", width = 7.4, height = 6.6, units = "in", res = 600)
  else pdf("figure1_4panel.pdf", width = 7.4, height = 6.6)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(3, 2, heights = unit(c(0.32, 1, 1), c("in", "null", "null")))))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:2)); grid.draw(leg); popViewport()
  print(pA, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(pB, vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
  print(pC, vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
  print(pD, vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
  invisible(dev.off())
}
cat("Wrote 600 dpi figure1_4panel.png and figure1_4panel.pdf\n")
