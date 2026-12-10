#!/usr/bin/env Rscript
# Figure 2: Downstream unsupervised ADMIXTURE projection validation (600 dpi PNG + vector PDF).
suppressMessages({library(ggplot2); library(grid)})

set.seed(42)

tier_labels <- c("5k\n(0.8%)", "15k\n(2.5%)", "30k\n(5.1%)", "60k\n(10.1%)")
cols <- c("PLINK (standard)" = "#7a7a7a", "PLINK --indep-preferred" = "#f47230", "ldprio" = "#257de0")

load_df <- function(path) {
  d <- read.delim(path, stringsAsFactors = FALSE)
  d <- d[d$arm %in% c("plink2", "p2_all", "ldprio"), ]
  d$arm <- factor(d$arm,
                  levels = c("plink2", "p2_all", "ldprio"),
                  labels = c("PLINK (standard)", "PLINK --indep-preferred", "ldprio"))
  d$tier_lab <- factor(d$tier, levels = c(5000, 15000, 30000, 60000), labels = tier_labels)
  d$tvd_pct <- d$tvd * 100
  d
}

df_k9 <- load_df("/Users/mohamedalmarri/Documents/LDPRIO2/benchmarks/admixture/admixture_unsup_global_k9.tsv")
df_k4 <- load_df("/Users/mohamedalmarri/Documents/LDPRIO2/benchmarks/admixture/admixture_unsup_reg_weur_k4.tsv")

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
    legend.position = "none",
    plot.margin = margin(6, 12, 8, 6)
  )

make_snp_panel <- function(df, title, ymax_lim = 25) {
  agg <- aggregate(kept_snps ~ tier_lab + arm, data = df, FUN = mean)
  ggplot(agg, aes(x = tier_lab, y = kept_snps / 1000, fill = arm)) +
    geom_col(position = position_dodge(width = 0.78), width = 0.72, colour = "white", linewidth = 0.25) +
    scale_fill_manual(values = cols) +
    scale_y_continuous(limits = c(0, ymax_lim), breaks = seq(0, ymax_lim, 5), expand = expansion(mult = c(0, 0.02))) +
    labs(title = title,
         x = "Downsampled called sites",
         y = "Kept LD-pruned SNPs (thousands)") + th
}

make_tvd_panel <- function(df, title, floor_pct, pvals_df) {
  ymax_all <- max(c(df$tvd_pct, pvals_df$y)) + 2.8
  ggplot(df, aes(x = tier_lab, y = tvd_pct, fill = arm, colour = arm)) +
    geom_hline(yintercept = floor_pct, linetype = "dashed", colour = "#666666", linewidth = 0.45) +
    geom_boxplot(position = position_dodge(width = 0.78), width = 0.62, alpha = 0.22,
                 outlier.shape = NA, linewidth = 0.48) +
    geom_point(position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.78),
               size = 1.15, alpha = 0.58) +
    stat_summary(fun = mean, geom = "point", shape = 23, size = 2.3, fill = "white", stroke = 0.75,
                 position = position_dodge(width = 0.78), show.legend = FALSE) +
    geom_text(data = pvals_df, aes(x = tier_lab, y = y, label = label),
              inherit.aes = FALSE, colour = pvals_df$col, fontface = pvals_df$face, size = 2.55) +
    scale_fill_manual(values = cols) +
    scale_colour_manual(values = cols) +
    scale_y_continuous(limits = c(0, ymax_all), breaks = seq(0, 55, 5), expand = expansion(mult = c(0, 0.02))) +
    labs(title = title,
         x = "Downsampled called sites",
         y = "Deviation from full coverage (TVD %)") + th
}

# Read unthinned pseudo-haploid floors from archived metadata
meta <- read.delim("/Users/mohamedalmarri/Documents/LDPRIO2/ldprio/paper_benchmarks/summary_data/admixture_audit_metadata.tsv",
                   stringsAsFactors = FALSE)
floor_k9 <- as.numeric(meta$value[meta$benchmark == "global_k9_unsup" & meta$metric == "unthinned_ph_floor_tvd_pct"])
floor_k4 <- as.numeric(meta$value[meta$benchmark == "reg_weur_k4_unsup" & meta$metric == "unthinned_ph_floor_tvd_pct"])

fmt_p <- function(p) {
  if (p < 0.001) {
    s <- sprintf("%.1e", p)
    sub("e-0", "e-", s)
  } else if (p < 0.01) {
    sprintf("%.4f", p)
  } else if (p < 0.1) {
    sprintf("%.3f", p)
  } else {
    sprintf("%.2f", p)
  }
}

make_holm_pvals <- function(df, dy_top, dy_bot) {
  tiers <- c(5000, 15000, 30000, 60000)
  raw_p <- numeric(8)
  for (i in seq_along(tiers)) {
    sub <- df[df$tier == tiers[i], ]
    w <- reshape(sub[, c("rep", "iid", "arm", "tvd")], idvar = c("rep", "iid"), timevar = "arm", direction = "wide")
    l <- w[["tvd.ldprio"]]
    p <- w[["tvd.PLINK (standard)"]]
    pr <- w[["tvd.PLINK --indep-preferred"]]
    raw_p[2*i - 1] <- suppressWarnings(wilcox.test(l, p, paired = TRUE, exact = TRUE)$p.value)
    raw_p[2*i]     <- suppressWarnings(wilcox.test(l, pr, paired = TRUE, exact = TRUE)$p.value)
  }
  adj_p <- p.adjust(raw_p, method = "holm")
  maxy <- sapply(tiers, function(t) max(df$tvd_pct[df$tier == t]))
  ys <- as.numeric(rbind(maxy + dy_top, maxy + dy_bot))
  labs <- paste0("p = ", sapply(adj_p, fmt_p), ifelse(adj_p < 0.05, "*", ""))
  data.frame(
    tier_lab = factor(rep(tier_labels, each = 2), levels = tier_labels),
    y = ys,
    label = labs,
    col = rep(c("#4d4d4d", "#d95f1e"), 4),
    face = ifelse(adj_p < 0.05, "bold", "plain"),
    stringsAsFactors = FALSE
  )
}

# Row 1: Global + Fine Eurasian K = 9 (unsupervised + -P)
pA <- make_snp_panel(df_k9, "A   Global (K = 9): retained SNPs", ymax_lim = 25)
pvals_k9 <- make_holm_pvals(df_k9, dy_top = 5.0, dy_bot = 2.1)
pB <- make_tvd_panel(df_k9, "B   Global (K = 9): ADMIXTURE deviation", floor_k9, pvals_k9)

# Row 2: Regional West Eurasian K = 4 (unsupervised + -P)
pC <- make_snp_panel(df_k4, "C   Regional (K = 4): retained SNPs", ymax_lim = 22)
pvals_k4 <- make_holm_pvals(df_k4, dy_top = 4.4, dy_bot = 1.9)
pD <- make_tvd_panel(df_k4, "D   Regional (K = 4): ADMIXTURE deviation", floor_k4, pvals_k4)

# Shared top legend matching Figure 1 order
leg_df <- data.frame(
  m = factor(c("ldprio", "PLINK --indep-preferred", "PLINK (standard)"),
             levels = c("ldprio", "PLINK --indep-preferred", "PLINK (standard)")),
  x = 1, y = 1
)
key <- ggplot(leg_df, aes(x, y, fill = m)) +
  geom_col() +
  scale_fill_manual(values = cols[c("ldprio", "PLINK --indep-preferred", "PLINK (standard)")]) +
  theme_void(base_size = 9.5) +
  theme(legend.position = "top", legend.title = element_blank(),
        legend.key.size = unit(0.9, "lines"),
        legend.text = element_text(colour = "#111111", size = 8.8, margin = margin(l = 4, r = 12)))
g <- ggplotGrob(key)$grobs
leg <- g[[which(sapply(g, function(x) x$name) == "guide-box")]]

out_png <- "/Users/mohamedalmarri/Documents/LDPRIO2/benchmarks/admixture/figure2_admixture.png"
out_pdf <- "/Users/mohamedalmarri/Documents/LDPRIO2/benchmarks/admixture/figure2_admixture.pdf"

for (fmt in c("png", "pdf")) {
  if (fmt == "png") png(out_png, width = 7.4, height = 6.4, units = "in", res = 600)
  else pdf(out_pdf, width = 7.4, height = 6.4)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(3, 2, heights = unit(c(0.32, 1, 1), c("in", "null", "null")))))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:2)); grid.draw(leg); popViewport()
  print(pA, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(pB, vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
  print(pC, vp = viewport(layout.pos.row = 3, layout.pos.col = 1))
  print(pD, vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
  invisible(dev.off())
}
cat("Wrote 600 dpi", out_png, "and", out_pdf, "\n")
