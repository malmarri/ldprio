#!/usr/bin/env Rscript
# Figure 2: Downstream accuracy validation across three geographic scales
# (Global, Regional West/South-Central Eurasia, Sub-regional East Asia)
# Rows 1-2 (A-F): Unsupervised ADMIXTURE + -P projection (HO, self-referenced) and
#   single-run joint EIGENSOFT smartpca v18725 (AADR 2.14M) at 5k, 10k, 20k, 40k called sites.
# Rows 3-5 (G-I): Single-run joint smartpca v18725 projections at 10,000 called sites
#   across all three scales (PLINK standard | PLINK --indep-preferred | ldprio).
#
# Reads directly from ../summary_data/ (100% self-contained).

suppressMessages({
  library(ggplot2)
  library(grid)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else "."
sum_dir <- normalizePath(file.path(script_dir, "..", "summary_data"))
out_png <- file.path(script_dir, "figure2_downstream.png")

COLS <- c("plink2" = "#6e6e6e", "p2_all" = "#e66101", "ldprio" = "#2166ac")
COLS_SCAT <- c("plink2" = "#555555", "p2_all" = "#e66101", "ldprio" = "#2166ac")
FILLS <- c("plink2" = "#bdbdbd", "p2_all" = "#fdb863", "ldprio" = "#67a9cf")
ARM_LABELS <- c("plink2" = "PLINK (standard)", "p2_all" = "PLINK --indep-preferred", "ldprio" = "ldprio")

fmt_p <- function(p) {
  if (p < 1e-4) {
    s <- sprintf("%.1e", p)
    s <- sub("e-0", "e-", s)
    paste0("p = ", s, "*")
  } else if (p < 0.001) {
    paste0("p = ", sprintf("%.4f", p), "*")
  } else if (p < 0.05) {
    paste0("p = ", sprintf("%.3f", p), "*")
  } else {
    paste0("p = ", sprintf("%.2f", p))
  }
}

make_panel <- function(filename, col, scale, ylab, title, panel_pct_denom, floor_val = NULL, ymax_mult = 1.25) {
  d <- read.delim(file.path(sum_dir, filename), stringsAsFactors = FALSE)
  d$val <- d[[col]] * scale
  d$arm <- factor(d$arm, levels = c("plink2", "p2_all", "ldprio"))
  tiers <- sort(unique(d$tier))
  tier_labs <- sapply(tiers, function(t) sprintf("%dk\n(%.1f%%)", t / 1000, t / panel_pct_denom * 100))
  d$tf <- factor(d$tier, levels = tiers, labels = tier_labs)

  # Per-tier paired Wilcoxon p-values (unadjusted on figure; Holm-adjusted in Supplementary Tables)
  p_pl <- sapply(tiers, function(t) {
    a <- d[d$tier == t & d$arm == "ldprio", ]; a <- a[order(a$iid), ]
    b <- d[d$tier == t & d$arm == "plink2", ]; b <- b[order(b$iid), ]
    wilcox.test(a$val, b$val, paired = TRUE)$p.value
  })
  p_pr <- sapply(tiers, function(t) {
    a <- d[d$tier == t & d$arm == "ldprio", ]; a <- a[order(a$iid), ]
    b <- d[d$tier == t & d$arm == "p2_all", ]; b <- b[order(b$iid), ]
    wilcox.test(a$val, b$val, paired = TRUE)$p.value
  })

  # All-tier per-genome averaged primary endpoint subtitle
  agg <- aggregate(val ~ iid + arm, d, mean)
  lp <- agg[agg$arm == "ldprio", ]; lp <- lp[order(lp$iid), ]
  pl <- agg[agg$arm == "plink2", ]; pl <- pl[order(pl$iid), ]
  pr <- agg[agg$arm == "p2_all", ]; pr <- pr[order(pr$iid), ]
  pct_pl <- (mean(lp$val) - mean(pl$val)) / mean(pl$val) * 100
  pct_pr <- (mean(lp$val) - mean(pr$val)) / mean(pr$val) * 100
  p_all_pl <- wilcox.test(lp$val, pl$val, paired = TRUE)$p.value
  p_all_pr <- wilcox.test(lp$val, pr$val, paired = TRUE)$p.value
  fmt_short_p <- function(p) {
    if (p < 1e-3) sub("e-0", "e-", sprintf("%.1e", p)) else sprintf("%.3f", p)
  }
  sub_txt <- sprintf("All-tier (n=%d): %+.1f%% (p=%s) vs PLINK; %+.1f%% (p=%s) vs Pref",
                     nrow(lp), pct_pl, fmt_short_p(p_all_pl), pct_pr, fmt_short_p(p_all_pr))

  ymax_data <- max(d$val)
  y_top <- ymax_data * ymax_mult

  ann_rows <- lapply(seq_along(tiers), function(i) {
    tmax <- max(d$val[d$tier == tiers[i]])
    data.frame(
      tf = factor(tier_labs[i], levels = tier_labs),
      y_pl = tmax + y_top * 0.11,
      y_pr = tmax + y_top * 0.045,
      lab_pl = fmt_p(p_pl[i]),
      lab_pr = fmt_p(p_pr[i]),
      sig_pl = p_pl[i] < 0.05,
      sig_pr = p_pr[i] < 0.05,
      stringsAsFactors = FALSE
    )
  })
  ann <- do.call(rbind, ann_rows)

  p <- ggplot(d, aes(x = tf, y = val, fill = arm, colour = arm)) +
    geom_boxplot(position = position_dodge(0.78), width = 0.66, outlier.shape = NA,
                 alpha = 0.42, linewidth = 0.45) +
    geom_point(position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.78, seed = 42),
               size = 0.90, alpha = 0.65, stroke = 0) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 1.85, fill = "white",
                 stroke = 0.62, position = position_dodge(0.78)) +
    scale_fill_manual(values = FILLS, labels = ARM_LABELS) +
    scale_colour_manual(values = COLS, labels = ARM_LABELS) +
    coord_cartesian(ylim = c(0, y_top), clip = "off") +
    geom_text(data = ann, aes(x = tf, y = y_pl, label = lab_pl, fontface = ifelse(sig_pl, "bold", "plain")),
              inherit.aes = FALSE, colour = "#333333", size = 2.1) +
    geom_text(data = ann, aes(x = tf, y = y_pr, label = lab_pr, fontface = ifelse(sig_pr, "bold", "plain")),
              inherit.aes = FALSE, colour = "#c94c00", size = 2.1) +
    labs(title = title, subtitle = sub_txt, x = "Downsampled called sites", y = ylab) +
    theme_minimal(base_size = 8.0) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "#ececec", linewidth = 0.35),
      axis.line = element_line(colour = "#333333", linewidth = 0.4),
      axis.ticks = element_line(colour = "#333333", linewidth = 0.35),
      plot.title = element_text(face = "bold", size = 8.2, colour = "#111111", margin = margin(b = 1)),
      plot.subtitle = element_text(size = 6.8, colour = "#444444", margin = margin(b = 3)),
      axis.title = element_text(size = 7.6, colour = "#222222"),
      axis.text = element_text(size = 7.0, colour = "#222222"),
      legend.position = "none",
      plot.margin = margin(4, 6, 4, 6)
    )

  if (!is.null(floor_val)) {
    p <- p + geom_hline(yintercept = floor_val, linetype = "dashed", colour = "#555555", linewidth = 0.4)
  }
  p
}

coords <- read.delim(file.path(sum_dir, "figure3_pca_scatter_5k10k.tsv"), stringsAsFactors = FALSE)

make_scatter_cell <- function(scale_key, tsv_name, arm, tier_val, show_xlab, show_ylab) {
  sub_anc <- coords[coords$scale == scale_key & coords$kind == "ANCHOR", ]
  sub_tst <- coords[coords$scale == scale_key & coords$kind == "TEST" & coords$tier == tier_val & coords$arm == arm, ]

  st <- read.delim(file.path(sum_dir, tsv_name), stringsAsFactors = FALSE)
  st <- st[st$tier == tier_val & st$arm == arm, ]
  mean_d <- mean(st$dist_pc2)
  mean_s <- mean(st$kept_snps)

  anc_cent <- aggregate(cbind(truth_pc1, truth_pc2) ~ pop, sub_anc, mean)
  anc_cent$label <- sub("\\.DG$", "", anc_cent$pop)

  all_t <- coords[coords$scale == scale_key & coords$kind == "TEST" & coords$tier == tier_val, ]
  xr <- range(c(sub_anc$truth_pc1, all_t$truth_pc1, all_t$down_pc1))
  yr <- range(c(sub_anc$truth_pc2, all_t$truth_pc2, all_t$down_pc2))
  xpad <- diff(xr) * 0.08; ypad <- diff(yr) * 0.08

  hdr <- sprintf("%s (%s SNPs) | mean drift = %.3f SD",
                 ARM_LABELS[[arm]], format(round(mean_s), big.mark = ","), mean_d)

  ggplot() +
    geom_point(data = sub_anc, aes(x = truth_pc1, y = truth_pc2),
               colour = "#d0d0d0", size = 0.75, alpha = 0.75) +
    geom_text(data = anc_cent, aes(x = truth_pc1, y = truth_pc2, label = label),
              size = 1.9, colour = "#555555", fontface = "italic", vjust = -0.7) +
    geom_segment(data = sub_tst,
                 aes(x = truth_pc1, y = truth_pc2, xend = down_pc1, yend = down_pc2),
                 colour = COLS_SCAT[[arm]], linewidth = 0.45, alpha = 0.78) +
    geom_point(data = sub_tst, aes(x = down_pc1, y = down_pc2),
               colour = COLS_SCAT[[arm]], size = 1.5, alpha = 0.90) +
    geom_point(data = sub_tst, aes(x = truth_pc1, y = truth_pc2),
               shape = 21, fill = "white", colour = "#111111", size = 1.65, stroke = 0.50) +
    coord_cartesian(xlim = c(xr[1] - xpad, xr[2] + xpad), ylim = c(yr[1] - ypad, yr[2] + ypad)) +
    labs(title = hdr,
         x = if (show_xlab) "PC1 (anchor SD)" else NULL,
         y = if (show_ylab) "PC2 (anchor SD)" else NULL) +
    theme_minimal(base_size = 7.6) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#efefef", linewidth = 0.3),
      panel.border = element_rect(colour = "#cccccc", fill = NA, linewidth = 0.4),
      plot.title = element_text(face = "bold", size = 7.2, hjust = 0.5, colour = "#111111", margin = margin(b = 2)),
      axis.title = element_text(size = 7.2, colour = "#222222"),
      axis.text = element_text(size = 6.6, colour = "#333333"),
      plot.margin = margin(2, 5, 3, 5)
    )
}

pA <- make_panel("admixture_unsup_global_k9_40k_selfref.tsv", "tvd", 100,
                 "ADMIXTURE TVD (%)", "A  Global ADMIXTURE (K = 9, HO)", 593124, floor_val = 1.44, ymax_mult = 1.25)
pB <- make_panel("admixture_unsup_reg_weur_40k_selfref.tsv",  "tvd", 100,
                 "ADMIXTURE TVD (%)", "B  Regional W/SC Eurasia (K = 4, HO)", 593124, floor_val = 1.13, ymax_mult = 1.25)
pC <- make_panel("admixture_unsup_eas_k3_40k_selfref.tsv",    "tvd", 100,
                 "ADMIXTURE TVD (%)", "C  Sub-regional East Asia (K = 3, HO)", 593124, floor_val = 1.17, ymax_mult = 1.25)

pD <- make_panel("smartpca_2m_global_k9_40k_joint.tsv", "dist_pc2", 1,
                 "PC1-2 drift (anchor SD)", "D  Global smartpca (2.14M)", 1878396, floor_val = 0.0091, ymax_mult = 1.26)
pE <- make_panel("smartpca_2m_reg_weur_40k_joint.tsv",  "dist_pc2", 1,
                 "PC1-2 drift (anchor SD)", "E  Regional W/SC Eurasia smartpca (2.14M)", 1878396, floor_val = 0.0230, ymax_mult = 1.26)
pF <- make_panel("smartpca_2m_eas_k3_40k_joint.tsv",    "dist_pc2", 1,
                 "PC1-2 drift (anchor SD)", "F  Sub-regional East Asia smartpca (2.14M)", 1878396, floor_val = 0.0685, ymax_mult = 1.26)

# Shared top legend
leg_df <- data.frame(x = 1:3, y = 1:3, arm = factor(c("plink2", "p2_all", "ldprio"), levels = c("plink2", "p2_all", "ldprio")))
p_leg <- ggplot(leg_df, aes(x = x, y = y, fill = arm, colour = arm)) +
  geom_col(alpha = 0.7, linewidth = 0.4) +
  scale_fill_manual(values = FILLS, labels = ARM_LABELS, name = NULL) +
  scale_colour_manual(values = COLS, labels = ARM_LABELS, name = NULL) +
  theme_void() +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.text = element_text(size = 8.8, face = "bold", colour = "#222222", margin = margin(r = 14, l = 3)),
    legend.key.size = unit(0.35, "cm")
  )
g_leg <- ggplotGrob(p_leg)
leg_grob <- g_leg$grobs[[which(sapply(g_leg$grobs, function(x) x$name) == "guide-box")]]

SCALES_10K <- list(
  list(key = "global",   tsv = "smartpca_2m_global_k9_40k_joint.tsv",
       lab = "G  Global smartpca at 10,000 called sites (172 anchors, n = 32; white = full diploid truth, coloured = downsampled)"),
  list(key = "regional", tsv = "smartpca_2m_reg_weur_40k_joint.tsv",
       lab = "H  Regional West/South-Central Eurasia smartpca at 10,000 called sites (90 anchors, n = 20)"),
  list(key = "eas",      tsv = "smartpca_2m_eas_k3_40k_joint.tsv",
       lab = "I  Sub-regional East Asia (CHB, JPT, CDX) smartpca at 10,000 called sites (120 anchors, n = 24)")
)

draw_fig2 <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(
    9, 3,
    heights = unit(c(0.36, 1.12, 1.12, 0.22, 0.90, 0.22, 0.90, 0.22, 0.95),
                   c("in", "null", "null", "in", "null", "in", "null", "in", "null"))
  )))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:3))
  grid.draw(leg_grob)
  popViewport()

  print(pA, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(pB, vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
  print(pC, vp = viewport(layout.pos.row = 2, layout.pos.col = 3))
  print(pD, vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
  print(pE, vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
  print(pF, vp = viewport(layout.pos.row = 3, layout.pos.col = 3))

  arms <- c("plink2", "p2_all", "ldprio")
  for (i in seq_along(SCALES_10K)) {
    sc <- SCALES_10K[[i]]
    hdr_row <- 4 + (i - 1) * 2
    plt_row <- hdr_row + 1
    grid.text(sc$lab, x = unit(0.012, "npc"), just = "left",
              gp = gpar(fontface = "bold", fontsize = 8.2, col = "#111111"),
              vp = viewport(layout.pos.row = hdr_row, layout.pos.col = 1:3))
    for (c in 1:3) {
      print(make_scatter_cell(sc$key, sc$tsv, arms[c], 10000, show_xlab = (i == 3), show_ylab = (c == 1)),
            vp = viewport(layout.pos.row = plt_row, layout.pos.col = c))
    }
  }
}

png(out_png, width = 10.6, height = 13.8, units = "in", res = 600)
draw_fig2()
invisible(dev.off())
cat("Wrote", out_png, "\n")

out_pdf <- sub("\\.png$", ".pdf", out_png)
pdf(out_pdf, width = 10.6, height = 13.8, useDingbats = FALSE)
draw_fig2()
invisible(dev.off())
cat("Wrote", out_pdf, "\n")
