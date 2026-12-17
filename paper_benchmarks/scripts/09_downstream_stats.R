#!/usr/bin/env Rscript
# Exact paired two-sided Wilcoxon signed-rank tests (Holm-adjusted across tiers
# within each comparison, plus per-genome averaged all-tier tests) for all
# downstream ADMIXTURE (HO) and single-run joint smartpca (2.14M) benchmarks.
#
# Usage: Rscript paper_benchmarks/scripts/09_downstream_stats.R

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(sub("^--file=", "", file_arg[1])) else "."
sum_dir <- normalizePath(file.path(script_dir, "..", "summary_data"))

summarize_table <- function(label, filename, col, scale = 1, unit = "SD") {
  path <- file.path(sum_dir, filename)
  if (!file.exists(path)) {
    cat(sprintf("\n[SKIP] %s (%s not found)\n", label, filename))
    return(invisible(NULL))
  }
  d <- read.delim(path, stringsAsFactors = FALSE)
  d$val <- d[[col]] * scale
  tiers <- sort(unique(d$tier))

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
  h_pl <- p.adjust(p_pl, method = "holm")
  h_pr <- p.adjust(p_pr, method = "holm")

  cat(sprintf("\n=== %s [%s] ===\n", label, filename))
  for (i in seq_along(tiers)) {
    t <- tiers[i]
    pl <- d[d$tier == t & d$arm == "plink2", ]
    pr <- d[d$tier == t & d$arm == "p2_all", ]
    lp <- d[d$tier == t & d$arm == "ldprio", ]
    cat(sprintf("  %5d | SNPs: %5.0f/%5.0f/%5.0f | mean(med): %.3f(%.3f) / %.3f(%.3f) / %.3f(%.3f) %s | vsPL %+5.1f%% (p=%.3g, h=%.3g) | vsPr %+5.1f%% (p=%.3g, h=%.3g)\n",
        t, mean(pl$kept_snps), mean(pr$kept_snps), mean(lp$kept_snps),
        mean(pl$val), median(pl$val), mean(pr$val), median(pr$val), mean(lp$val), median(lp$val), unit,
        (mean(lp$val) - mean(pl$val)) / mean(pl$val) * 100, p_pl[i], h_pl[i],
        (mean(lp$val) - mean(pr$val)) / mean(pr$val) * 100, p_pr[i], h_pr[i]))
  }
  agg <- aggregate(val ~ iid + arm, d, mean)
  lp <- agg[agg$arm == "ldprio", ]; lp <- lp[order(lp$iid), ]
  pl <- agg[agg$arm == "plink2", ]; pl <- pl[order(pl$iid), ]
  pr <- agg[agg$arm == "p2_all", ]; pr <- pr[order(pr$iid), ]
  cat(sprintf("  ALL    (n=%d) | PLINK=%.3f Pref=%.3f ldprio=%.3f %s | vsPL %+.1f%% (p=%.3g) | vsPr %+.1f%% (p=%.3g)\n",
      nrow(lp), mean(pl$val), mean(pr$val), mean(lp$val), unit,
      (mean(lp$val) - mean(pl$val)) / mean(pl$val) * 100, wilcox.test(lp$val, pl$val, paired = TRUE)$p.value,
      (mean(lp$val) - mean(pr$val)) / mean(pr$val) * 100, wilcox.test(lp$val, pr$val, paired = TRUE)$p.value))

  # Sparse stratum (<= 10k: 5k + 10k per-genome mean)
  sp_agg <- aggregate(val ~ iid + arm, d[d$tier <= 10000, ], mean)
  sp_lp <- sp_agg[sp_agg$arm == "ldprio", ]; sp_lp <- sp_lp[order(sp_lp$iid), ]
  sp_pl <- sp_agg[sp_agg$arm == "plink2", ]; sp_pl <- sp_pl[order(sp_pl$iid), ]
  sp_pr <- sp_agg[sp_agg$arm == "p2_all", ]; sp_pr <- sp_pr[order(sp_pr$iid), ]
  cat(sprintf("  <=10k  (n=%d) | PLINK=%.3f Pref=%.3f ldprio=%.3f %s | vsPL %+.1f%% (p=%.3g) | vsPr %+.1f%% (p=%.3g)\n",
      nrow(sp_lp), mean(sp_pl$val), mean(sp_pr$val), mean(sp_lp$val), unit,
      (mean(sp_lp$val) - mean(sp_pl$val)) / mean(sp_pl$val) * 100, wilcox.test(sp_lp$val, sp_pl$val, paired = TRUE)$p.value,
      (mean(sp_lp$val) - mean(sp_pr$val)) / mean(sp_pr$val) * 100, wilcox.test(sp_lp$val, sp_pr$val, paired = TRUE)$p.value))

  # High-coverage tier (40k) paired mean difference & 95% CI (ldprio - comparator)
  hi_lp <- d[d$tier == max(tiers) & d$arm == "ldprio", ]; hi_lp <- hi_lp[order(hi_lp$iid), ]
  hi_pl <- d[d$tier == max(tiers) & d$arm == "plink2", ]; hi_pl <- hi_pl[order(hi_pl$iid), ]
  hi_pr <- d[d$tier == max(tiers) & d$arm == "p2_all", ]; hi_pr <- hi_pr[order(hi_pr$iid), ]
  tt_pl <- t.test(hi_lp$val, hi_pl$val, paired = TRUE)
  tt_pr <- t.test(hi_lp$val, hi_pr$val, paired = TRUE)
  cat(sprintf("  %dk diff 95%% CI (ldprio - comp): vsPL %+.3f [%+.3f, %+.3f] %s | vsPr %+.3f [%+.3f, %+.3f] %s\n",
      max(tiers) / 1000,
      unname(tt_pl$estimate), tt_pl$conf.int[1], tt_pl$conf.int[2], unit,
      unname(tt_pr$estimate), tt_pr$conf.int[1], tt_pr$conf.int[2], unit))
}

summarize_table("ADMIXTURE HO Global K=9 (5k-40k, self-ref)",              "admixture_unsup_global_k9_40k_selfref.tsv", "tvd", 100, "%")
summarize_table("ADMIXTURE HO Regional W/SC Eurasia K=4 (5k-40k, self-ref)", "admixture_unsup_reg_weur_40k_selfref.tsv",  "tvd", 100, "%")
summarize_table("ADMIXTURE HO Sub-regional East Asia K=3 (5k-40k, self-ref)","admixture_unsup_eas_k3_40k_selfref.tsv",   "tvd", 100, "%")
summarize_table("smartpca 2.14M Global PC1-2 (5k-40k, joint)",              "smartpca_2m_global_k9_40k_joint.tsv",       "dist_pc2", 1, "SD")
summarize_table("smartpca 2.14M Regional W/SC Eurasia PC1-2 (5k-40k, joint)","smartpca_2m_reg_weur_40k_joint.tsv",       "dist_pc2", 1, "SD")
summarize_table("smartpca 2.14M Regional W/SC Eurasia PC1-3 (5k-40k, joint)","smartpca_2m_reg_weur_40k_joint.tsv",       "dist_pc3", 1, "SD")
summarize_table("smartpca 2.14M Sub-regional East Asia PC1-2 (5k-40k, joint)","smartpca_2m_eas_k3_40k_joint.tsv",        "dist_pc2", 1, "SD")
