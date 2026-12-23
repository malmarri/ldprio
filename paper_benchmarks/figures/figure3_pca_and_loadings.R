#!/usr/bin/env Rscript
# Figure 3: Single-run joint smartpca v18725 projections at 5,000 called sites (A-C, vector)
# + East Asia 2M PC2 SNP-loading Manhattan plots (D, 358 reference samples; chr6 MHC in orange).
# Outputs lossless vector PDF (figure3_pca_and_loadings.pdf) and 600 dpi PNG.

suppressMessages({
  library(ggplot2)
  library(ggrepel)
  library(grid)
  library(png)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else "."
sum_dir <- normalizePath(file.path(script_dir, "..", "summary_data"))

coords <- read.delim(file.path(sum_dir, "figure3_pca_scatter_5k10k.tsv"), stringsAsFactors = FALSE)
panelD_img <- readPNG(file.path(script_dir, "panelD_eas_pc2_2m.png"))

COLS <- c("plink2" = "#555555", "p2_all" = "#e66101", "ldprio" = "#2166ac")
ARM_TITLES <- c("plink2" = "PLINK (standard)", "p2_all" = "PLINK --indep-preferred", "ldprio" = "ldprio")

SCALES <- list(
  list(key = "global",   tsv = "smartpca_2m_global_k9_40k_joint.tsv",
       row_lab = "A  Global (172 reference samples, n = 32)"),
  list(key = "regional", tsv = "smartpca_2m_reg_weur_40k_joint.tsv",
       row_lab = "B  Regional West/South-Central Eurasia (90 reference samples, n = 20)"),
  list(key = "eas",      tsv = "smartpca_2m_eas_k3_40k_joint.tsv",
       row_lab = "C  Sub-regional East Asia: CHB, JPT, CDX (120 reference samples, n = 24)")
)

make_scatter_cell <- function(sc, arm, tier_val, show_xlab, show_ylab) {
  sub_anc <- coords[coords$scale == sc$key & coords$kind == "ANCHOR", ]
  sub_tst <- coords[coords$scale == sc$key & coords$kind == "TEST" & coords$tier == tier_val & coords$arm == arm, ]

  st <- read.delim(file.path(sum_dir, sc$tsv), stringsAsFactors = FALSE)
  st <- st[st$tier == tier_val & st$arm == arm, ]
  mean_d <- mean(st$dist_pc2)
  mean_s <- mean(st$kept_snps)

  anc_cent <- aggregate(cbind(truth_pc1, truth_pc2) ~ pop, sub_anc, mean)
  anc_cent$label <- sub("\\.DG$", "", anc_cent$pop)

  all_t <- coords[coords$scale == sc$key & coords$kind == "TEST" & coords$tier == tier_val, ]
  xr <- range(c(sub_anc$truth_pc1, all_t$truth_pc1, all_t$down_pc1))
  yr <- range(c(sub_anc$truth_pc2, all_t$truth_pc2, all_t$down_pc2))
  xpad <- diff(xr) * 0.10; ypad <- diff(yr) * 0.10

  hdr <- sprintf("%s (%s SNPs)\nmean drift = %.3f SD",
                 ARM_TITLES[[arm]], format(round(mean_s), big.mark = ","), mean_d)

  ggplot() +
    geom_point(data = sub_anc, aes(x = truth_pc1, y = truth_pc2),
               colour = "#cccccc", size = 0.90, alpha = 0.80) +
    geom_segment(data = sub_tst,
                 aes(x = truth_pc1, y = truth_pc2, xend = down_pc1, yend = down_pc2),
                 colour = COLS[[arm]], linewidth = 0.50, alpha = 0.80) +
    geom_point(data = sub_tst, aes(x = down_pc1, y = down_pc2),
               colour = COLS[[arm]], size = 1.70, alpha = 0.92) +
    geom_point(data = sub_tst, aes(x = truth_pc1, y = truth_pc2),
               shape = 21, fill = "white", colour = "#111111", size = 1.85, stroke = 0.55) +
    geom_text_repel(
      data = anc_cent, aes(x = truth_pc1, y = truth_pc2, label = label),
      size = 2.45, colour = "#3a3a3a", fontface = "italic",
      bg.color = "white", bg.r = 0.14,
      box.padding = 0.25, point.padding = 0.20,
      min.segment.length = 0.15, segment.size = 0.25, segment.color = "#999999",
      max.overlaps = Inf, seed = 42
    ) +
    coord_cartesian(xlim = c(xr[1] - xpad, xr[2] + xpad), ylim = c(yr[1] - ypad, yr[2] + ypad)) +
    labs(title = hdr,
         x = if (show_xlab) "PC1 (reference SD)" else NULL,
         y = if (show_ylab) "PC2 (reference SD)" else NULL) +
    theme_minimal(base_size = 8.4) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#efefef", linewidth = 0.3),
      panel.border = element_rect(colour = "#cccccc", fill = NA, linewidth = 0.45),
      plot.title = element_text(face = "bold", size = 8.2, hjust = 0.5, colour = "#111111", margin = margin(b = 3)),
      axis.title = element_text(size = 8.0, colour = "#222222"),
      axis.text = element_text(size = 7.4, colour = "#333333"),
      plot.margin = margin(2, 5, 3, 5)
    )
}

draw_all <- function() {
  grid.newpage()
  # Rows: 1=main title, 2=A hdr, 3=A plots, 4=B hdr, 5=B plots, 6=C hdr, 7=C plots, 8=rule+D hdr, 9=D col hdrs+titles, 10=D plots, 11=D xlab
  pushViewport(viewport(layout = grid.layout(
    11, 3,
    heights = unit(c(0.32, 0.24, 1, 0.24, 1, 0.24, 1, 0.34, 0.36, 1.80, 0.20),
                   c("in", "in", "null", "in", "null", "in", "null", "in", "in", "in", "in"))
  )))
  grid.text(
    "Single-run joint smartpca v18725 projections at 5,000 called sites (AADR 2M; white = full diploid truth, coloured = downsampled)",
    gp = gpar(fontface = "bold", fontsize = 9.4, col = "#111111"),
    vp = viewport(layout.pos.row = 1, layout.pos.col = 1:3)
  )
  arms <- c("plink2", "p2_all", "ldprio")
  for (r in seq_along(SCALES)) {
    sc <- SCALES[[r]]
    hdr_row <- 2 + (r - 1) * 2
    plt_row <- hdr_row + 1
    grid.text(sc$row_lab, x = unit(0.012, "npc"), just = "left",
              gp = gpar(fontface = "bold", fontsize = 9.0, col = "#111111"),
              vp = viewport(layout.pos.row = hdr_row, layout.pos.col = 1:3))
    for (c in 1:3) {
      print(make_scatter_cell(sc, arms[c], 5000, show_xlab = (r == 3), show_ylab = (c == 1)),
            vp = viewport(layout.pos.row = plt_row, layout.pos.col = c))
    }
  }
  # Panel D header with subtle top divider
  pushViewport(viewport(layout.pos.row = 8, layout.pos.col = 1:3))
  grid.lines(x = unit(c(0.012, 0.988), "npc"), y = unit(c(0.88, 0.88), "npc"),
             gp = gpar(col = "#cccccc", lwd = 0.8))
  grid.text("D  East Asia 2M PC2 SNP loadings by pruning method (358 reference samples; chr6 MHC in orange)",
            x = unit(0.012, "npc"), y = unit(0.34, "npc"), just = "left",
            gp = gpar(fontface = "bold", fontsize = 9.0, col = "#111111"))
  popViewport()

  # Panel D pure vector column headers & subplot titles
  pushViewport(viewport(layout.pos.row = 9, layout.pos.col = 1:3))
  col_x <- c(0.138, 0.382, 0.628, 0.873)
  col_hdrs <- c("Unpruned (1,118,216 SNPs)", "PLINK (227,245 SNPs)", "PLINK preferred (229,482 SNPs)", "ldprio (253,189 SNPs)")
  sub_x <- c(0.036, 0.282, 0.528, 0.773)
  sub_hdrs <- c("PC2 (max |w| = 9.80)", "PC2 (max |w| = 7.41)", "PC2 (max |w| = 6.41)", "PC2 (max |w| = 5.67)")
  for (k in 1:4) {
    grid.text(col_hdrs[k], x = unit(col_x[k], "npc"), y = unit(0.74, "npc"), just = "center",
              gp = gpar(fontface = "bold", fontsize = 8.2, col = "#111111"))
    grid.text(sub_hdrs[k], x = unit(sub_x[k], "npc"), y = unit(0.24, "npc"), just = "left",
              gp = gpar(fontface = "bold", fontsize = 7.6, col = "#222222"))
  }
  popViewport()

  # Panel D crisp high-res Manhattan plot interior (rows 113..675, zero rasterized headers)
  pushViewport(viewport(layout.pos.row = 10, layout.pos.col = 1:3))
  panelD_plot <- panelD_img[113:675, , ]
  grid.raster(panelD_plot, width = unit(0.99, "npc"), height = unit(0.99, "npc"), interpolate = FALSE)
  popViewport()

  # Panel D pure vector x-axis label
  pushViewport(viewport(layout.pos.row = 11, layout.pos.col = 1:3))
  grid.text("Chromosome", x = unit(0.50, "npc"), y = unit(0.55, "npc"), just = "center",
            gp = gpar(fontsize = 8.0, col = "#222222"))
  popViewport()
}

out_pdf <- file.path(script_dir, "figure3_pca_and_loadings.pdf")
out_png <- file.path(script_dir, "figure3_pca_and_loadings.png")

pdf(out_pdf, width = 10.6, height = 11.7, useDingbats = FALSE)
draw_all()
invisible(dev.off())
cat("Wrote vector", out_pdf, "\n")

png(out_png, width = 10.6, height = 11.7, units = "in", res = 600)
draw_all()
invisible(dev.off())
cat("Wrote 600-dpi", out_png, "\n")
