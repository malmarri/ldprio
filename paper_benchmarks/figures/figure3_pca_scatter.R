#!/usr/bin/env Rscript
# 3-scale visual smartpca v18725 projection scatter plots (Global, Regional W/SC Eurasia,
# Sub-regional East Asia CHB+JPT+CDX) at 5,000 and 10,000 called sites (single-run joint).
# Reads directly from ../summary_data/figure3_pca_scatter_5k10k.tsv and smartpca_2m_*_40k_joint.tsv.

suppressMessages({
  library(ggplot2)
  library(ggrepel)
  library(grid)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else "."
sum_dir <- normalizePath(file.path(script_dir, "..", "summary_data"))

coords <- read.delim(file.path(sum_dir, "figure3_pca_scatter_5k10k.tsv"), stringsAsFactors = FALSE)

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

  # Compute exact mean drift & kept SNPs from archived joint summary TSV
  st <- read.delim(file.path(sum_dir, sc$tsv), stringsAsFactors = FALSE)
  st <- st[st$tier == tier_val & st$arm == arm, ]
  mean_d <- mean(st$dist_pc2)
  mean_s <- mean(st$kept_snps)

  # Anchor population centroids for crisp labels
  anc_cent <- aggregate(cbind(truth_pc1, truth_pc2) ~ pop, sub_anc, mean)
  # Strip .DG suffix for clean plot labels
  anc_cent$label <- sub("\\.DG$", "", anc_cent$pop)

  # Shared axis limits across all 3 arms for this (scale, tier) so visual spread is directly comparable
  all_t <- coords[coords$scale == sc$key & coords$kind == "TEST" & coords$tier == tier_val, ]
  xr <- range(c(sub_anc$truth_pc1, all_t$truth_pc1, all_t$down_pc1))
  yr <- range(c(sub_anc$truth_pc2, all_t$truth_pc2, all_t$down_pc2))
  xpad <- diff(xr) * 0.08; ypad <- diff(yr) * 0.08

  hdr <- sprintf("%s (%s SNPs)\nmean drift = %.3f SD",
                 ARM_TITLES[[arm]], format(round(mean_s), big.mark = ","), mean_d)

  ggplot() +
    geom_point(data = sub_anc, aes(x = truth_pc1, y = truth_pc2),
               colour = "#cccccc", size = 0.85, alpha = 0.78) +
    geom_segment(data = sub_tst,
                 aes(x = truth_pc1, y = truth_pc2, xend = down_pc1, yend = down_pc2),
                 colour = COLS[[arm]], linewidth = 0.48, alpha = 0.78) +
    geom_point(data = sub_tst, aes(x = down_pc1, y = down_pc2),
               colour = COLS[[arm]], size = 1.65, alpha = 0.90) +
    geom_point(data = sub_tst, aes(x = truth_pc1, y = truth_pc2),
               shape = 21, fill = "white", colour = "#111111", size = 1.8, stroke = 0.55) +
    geom_text_repel(
      data = anc_cent, aes(x = truth_pc1, y = truth_pc2, label = label),
      size = 2.35, colour = "#3a3a3a", fontface = "italic",
      bg.color = "white", bg.r = 0.14,
      box.padding = 0.25, point.padding = 0.20,
      min.segment.length = 0.15, segment.size = 0.25, segment.color = "#999999",
      max.overlaps = Inf, seed = 42
    ) +
    coord_cartesian(xlim = c(xr[1] - xpad, xr[2] + xpad), ylim = c(yr[1] - ypad, yr[2] + ypad)) +
    labs(title = hdr,
         x = if (show_xlab) "PC1 (reference SD)" else NULL,
         y = if (show_ylab) "PC2 (reference SD)" else NULL) +
    theme_minimal(base_size = 7.8) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#efefef", linewidth = 0.3),
      panel.border = element_rect(colour = "#cccccc", fill = NA, linewidth = 0.4),
      plot.title = element_text(face = "bold", size = 7.6, hjust = 0.5, colour = "#111111", margin = margin(b = 3)),
      axis.title = element_text(size = 7.4, colour = "#222222"),
      axis.text = element_text(size = 6.8, colour = "#333333"),
      plot.margin = margin(3, 5, 4, 5)
    )
}

render_tier <- function(tier_val, out_png) {
  draw_all <- function() {
    grid.newpage()
    pushViewport(viewport(layout = grid.layout(
      7, 3,
      heights = unit(c(0.32, 0.24, 1, 0.24, 1, 0.24, 1), c("in", "in", "null", "in", "null", "in", "null"))
    )))
    grid.text(
      sprintf("Single-run joint smartpca v18725 projections at %s called sites (AADR 2M; white = full diploid truth, coloured = downsampled)",
              format(tier_val, big.mark = ",")),
      gp = gpar(fontface = "bold", fontsize = 9.2, col = "#111111"),
      vp = viewport(layout.pos.row = 1, layout.pos.col = 1:3)
    )
    for (r in seq_along(SCALES)) {
      sc <- SCALES[[r]]
      hdr_row <- 2 + (r - 1) * 2
      plt_row <- hdr_row + 1
      grid.text(sc$row_lab, x = unit(0.015, "npc"), just = "left",
                gp = gpar(fontface = "bold", fontsize = 8.6, col = "#111111"),
                vp = viewport(layout.pos.row = hdr_row, layout.pos.col = 1:3))
      arms <- c("plink2", "p2_all", "ldprio")
      for (c in 1:3) {
        print(make_scatter_cell(sc, arms[c], tier_val, show_xlab = (r == 3), show_ylab = (c == 1)),
              vp = viewport(layout.pos.row = plt_row, layout.pos.col = c))
      }
    }
  }
  png(out_png, width = 10.6, height = 9.4, units = "in", res = 600)
  draw_all()
  invisible(dev.off())
  cat("Wrote", out_png, "\n")

  out_pdf <- sub("\\.png$", ".pdf", out_png)
  pdf(out_pdf, width = 10.6, height = 9.4, useDingbats = FALSE)
  draw_all()
  invisible(dev.off())
  cat("Wrote", out_pdf, "\n")
}

render_tier(5000,  file.path(script_dir, "figure3_pca_scatter_5k.png"))
render_tier(10000, file.path(script_dir, "figure3_pca_scatter_10k.png"))
render_tier(20000, file.path(script_dir, "figure3_pca_scatter_20k.png"))
