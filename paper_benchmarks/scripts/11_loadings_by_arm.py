#!/usr/bin/env python3
"""PC1-PC4 SNP loadings before and after LD pruning, for every pruning arm
(PLINK 2, PLINK 2 --indep-preferred, ldprio), on all five smartpca cohorts.

Panels:
  --panel global   : 172 Global HGDP anchors        (script 08 --mode global, replicate --rep)
  --panel regional : 90 Regional W/SC Eurasia anchors (script 08 --mode regional)
  --panel eas      : 120 Sub-regional East Asia anchors (script 08 --mode eas)
  --panel nweur    : NW Europe cohort from script 10 (215 unrelated CEU/GBR/French/Orcadian)
  --panel eas374   : East Asia cohort from script 10 (374 unrelated CHB/CHS/CDX/KHV)
  --panel all      : all five, plus a combined summary TSV

global / regional / eas reuse script 08's work directories as they are: anchors_qc
(the unpruned QC panel), arm_plink2.prune.in, arm_p2_all_r{rep}.prune.in and
arm_ldprio_r{rep}.snplist. Run script 08 for that mode first.

nweur / eas374 have no nominated genomes of their own, so this script builds a hold-out
with script 08's recipe, starting from script 10's m2_unpruned cohort (run script 10 for
that panel first):
  1. Hold out 4 genomes per population (random.Random(seed)), assigning one each to the
     5k / 10k / 20k / 40k tiers; the rest are the anchors.
  2. QC the anchors (--maf 0.01 --geno 0.05) -> unpruned panel.
  3. Thin the held-out genomes with the thin tool (seed + 1) to their tier, pseudo-haploid.
  4. Prune the anchors with PLINK 2 (--indep-pairwise 200 25 0.4), PLINK 2 --indep-preferred
     on the SNPs the thinned genomes cover, and ldprio (--window 200 --r2 0.4) with the
     thinned genomes as --priority-samples and the anchors as --ld-samples.

For each panel, smartpca v18725 is run on the anchors only, once unpruned and once per
arm (altnormstyle: NO, numoutevec: 4, numoutlieriter: 0, snpweightoutname), and a
4 x 4 Manhattan grid of |loadings| is drawn (chr6 orange, chr8 purple, 100% of SNPs).

The summary TSV reports, per panel / arm / PC, the maximum |loading| and the share of
the top 0.1% |loadings| that fall in the MHC (chr6:25-35 Mb, hg19) or 8p23.1
(chr8:8-12 Mb, hg19).

Reads paths from config.env (PLINK2_BIN, LDPRIO_BIN, THIN_BIN, SMARTPCA_BIN, WORKDIR, THREADS).
"""
import argparse
import os
import random
import subprocess
from concurrent.futures import ThreadPoolExecutor

TIERS = [5000, 10000, 20000, 40000]
ARMS = [("unpruned", "Unpruned"), ("plink2", "PLINK"), ("p2_all", "PLINK preferred"), ("ldprio", "ldprio")]
HOLDOUT_SEED = {"nweur": 1101, "eas374": 1201}
TITLES = {
    "global": "Global HGDP anchors (172; 9 populations)",
    "regional": "Regional West/South-Central Eurasia anchors (90; 4 populations)",
    "eas": "Sub-regional East Asia anchors (120; CHB, JPT, CDX)",
    "nweur": "Northwest Europe (199 anchors after holding out 16; CEU, GBR, French, Orcadian)",
    "eas374": "East Asia (358 anchors after holding out 16; CHB, CHS, CDX, KHV)",
}

PLOT_R = r"""
suppressMessages({library(ggplot2); library(grid)})
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]; title_str <- args[2]; out_png <- args[3]; out_tsv <- args[4]; panel <- args[5]
load_1234 <- function(tag) {
  bim <- read.table(file.path(d, paste0(tag, ".bim")), colClasses = c("integer","character","NULL","integer","NULL","NULL"),
                    col.names = c("chr","id","cm","pos","a1","a2"))
  wt <- read.table(file.path(d, paste0(tag, ".snpwt")), colClasses = c("character","NULL","NULL","numeric","numeric","numeric","numeric"),
                   col.names = c("id","c","p","w1","w2","w3","w4"))
  df <- merge(bim, wt, by = "id", sort = FALSE); df <- df[order(df$chr, df$pos), ]
  chr_len <- tapply(df$pos, df$chr, max)
  offsets <- c(0, cumsum(as.numeric(chr_len))[-length(chr_len)]); names(offsets) <- names(chr_len)
  df$cum_bp <- df$pos + offsets[as.character(df$chr)]
  list(df = df, centers = tapply(df$cum_bp, df$chr, function(x) mean(range(x))))
}
th <- theme_minimal(base_size = 7.4) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#efefef", linewidth = 0.25),
        axis.line = element_line(colour = "#333333", linewidth = 0.35),
        plot.title = element_text(face = "bold", size = 7.6, margin = margin(b = 2)),
        legend.position = "none", axis.text.x = element_text(size = 5.6), plot.margin = margin(2, 4, 2, 4))
make_cell <- function(obj, k, title, ymax) {
  df <- obj$df
  sub <- data.frame(x = df$cum_bp / 1e6, y = abs(df[[paste0("w", k)]]), chr = df$chr)
  sub$cg <- ifelse(sub$chr == 6, "chr6", ifelse(sub$chr == 8, "chr8", ifelse(sub$chr %% 2 == 1, "odd", "even")))
  ggplot(sub, aes(x, y, colour = cg)) + geom_point(size = 0.3, alpha = 0.6) +
    scale_colour_manual(values = c(chr6 = "#d95f02", chr8 = "#7570b3", odd = "#4a74b4", even = "#9ab3d5")) +
    scale_x_continuous(breaks = as.numeric(obj$centers) / 1e6, labels = names(obj$centers)) +
    scale_y_continuous(limits = c(0, ymax)) +
    labs(title = title, x = if (k == 4) "Chromosome" else NULL, y = paste0("|PC", k, "|")) + th
}
tags <- c("unpruned", "plink2", "p2_all", "ldprio")
labs_ <- c("Unpruned", "PLINK", "PLINK preferred", "ldprio")
objs <- lapply(tags, load_1234)
hdrs <- sprintf("%s (%s SNPs)", labs_, trimws(format(sapply(objs, function(o) nrow(o$df)), big.mark = ",")))
png(out_png, width = 13.6, height = 8.6, units = "in", res = 300); grid.newpage()
pushViewport(viewport(layout = grid.layout(6, 4, heights = unit(c(0.32, 0.26, 1, 1, 1, 1), c("in", "in", rep("null", 4))))))
grid.text(title_str, gp = gpar(fontface = "bold", fontsize = 10.5), vp = viewport(layout.pos.row = 1, layout.pos.col = 1:4))
for (c in 1:4) grid.text(hdrs[c], gp = gpar(fontface = "bold", fontsize = 9), vp = viewport(layout.pos.row = 2, layout.pos.col = c))
rows <- list()
for (k in 1:4) {
  ymax <- max(sapply(objs, function(o) max(abs(o$df[[paste0("w", k)]])))) * 1.08
  for (c in 1:4) {
    df <- objs[[c]]$df; w <- abs(df[[paste0("w", k)]])
    print(make_cell(objs[[c]], k, sprintf("PC%d (max |w| = %.2f)", k, max(w)), ymax),
          vp = viewport(layout.pos.row = k + 2, layout.pos.col = c))
    top <- w >= quantile(w, 0.999)
    mhc <- df$chr == 6 & df$pos >= 25e6 & df$pos < 35e6
    inv8 <- df$chr == 8 & df$pos >= 8e6 & df$pos < 12e6
    rows[[length(rows) + 1]] <- data.frame(panel = panel, arm = tags[c], pc = k, n_snps = nrow(df),
      max_abs_w = round(max(w), 4), n_top = sum(top),
      top0.1pct_mhc = round(mean(mhc[top]), 4), top0.1pct_8p23 = round(mean(inv8[top]), 4),
      top0.1pct_longrange = round(mean((mhc | inv8)[top]), 4))
  }
}
invisible(dev.off())
write.table(do.call(rbind, rows), out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Wrote", out_png, "and", out_tsv, "\n")
"""


def run_q(cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def build_holdout(panel, src, d, p2, ldprio, thin_bin, threads):
    """Hold out 4 genomes per population, thin and nominate them, and prune the anchors 3 ways."""
    seed = HOLDOUT_SEED[panel]
    T = ["--threads", str(threads)]
    fam = [l.split() for l in open(f"{src}.fam")]
    bypop = {}
    for f in fam:
        bypop.setdefault(f[0], []).append(f[1])
    rng = random.Random(seed)
    tests = []
    for pop in sorted(bypop):
        for k, iid in enumerate(rng.sample(sorted(bypop[pop]), 4)):
            tests.append((pop, iid, TIERS[k]))
    test_ids = {t[1] for t in tests}
    with open(f"{d}/anchors.keep", "w") as fa, open(f"{d}/test.keep", "w") as ft:
        for f in fam:
            (ft if f[1] in test_ids else fa).write(f"{f[0]}\t{f[1]}\n")
    with open(f"{d}/tests.tsv", "w") as f:
        f.write("pop\tiid\ttier\n")
        for p, i, t in tests:
            f.write(f"{p}\t{i}\t{t}\n")

    run_q([p2, "--bfile", src, "--keep", f"{d}/anchors.keep", "--maf", "0.01", "--geno", "0.05",
           "--write-snplist", "--out", f"{d}/qc"] + T)
    run_q([p2, "--bfile", src, "--keep", f"{d}/anchors.keep", "--extract", f"{d}/qc.snplist",
           "--make-bed", "--out", f"{d}/unpruned"] + T)
    run_q([p2, "--bfile", src, "--keep", f"{d}/test.keep", "--make-bed", "--out", f"{d}/test_raw"] + T)
    run_q([p2, "--bfile", f"{d}/unpruned", "--indep-pairwise", "200", "25", "0.4", "--out", f"{d}/arm_plink2"] + T)

    run_q([thin_bin, f"{d}/test_raw", f"{d}/thin", str(seed + 1), ",".join(map(str, TIERS)), "1"])
    with open(f"{d}/nominated.keep", "w") as f:
        for _, iid, t in tests:
            f.write(f"DOWNSAMPLED\t{iid}_c{t // 1000}k_r1\n")
    run_q([p2, "--bfile", f"{d}/thin", "--keep", f"{d}/nominated.keep", "--extract", f"{d}/qc.snplist",
           "--make-bed", "--out", f"{d}/test_qc"] + T)
    run_q([p2, "--bfile", f"{d}/unpruned", "--pmerge", f"{d}/test_qc.bed", f"{d}/test_qc.bim", f"{d}/test_qc.fam",
           "--make-bed", "--out", f"{d}/merged"] + T)
    run_q([p2, "--bfile", f"{d}/test_qc", "--geno", "0.999999", "--write-snplist", "--out", f"{d}/pref"] + T)
    run_q([p2, "--bfile", f"{d}/unpruned", "--indep-preferred", f"{d}/pref.snplist",
           "--indep-pairwise", "200", "25", "0.4", "--out", f"{d}/arm_p2_all"] + T)
    run_q([ldprio, "--bfile", f"{d}/merged", "--priority-samples", f"{d}/nominated.keep",
           "--ld-samples", f"{d}/anchors.keep", "--window", "200", "--r2", "0.4",
           "--threads", str(threads), "--out", f"{d}/arm_ldprio"])

    # Called sites kept per held-out genome, by arm and tier
    with open(f"{d}/kept_sites.tsv", "w") as fout:
        fout.write("arm\tiid\ttier\tkept_sites\n")
        for arm, sp in [("plink2", "arm_plink2.prune.in"), ("p2_all", "arm_p2_all.prune.in"),
                        ("ldprio", "arm_ldprio.snplist")]:
            run_q([p2, "--bfile", f"{d}/test_qc", "--extract", f"{d}/{sp}", "--missing", "sample-only",
                   "--out", f"{d}/kept_{arm}"] + T)
            for l in list(open(f"{d}/kept_{arm}.smiss"))[1:]:
                r = l.split()
                iid, tier = r[1].rsplit("_c", 1)
                fout.write(f"{arm}\t{iid}\t{int(tier.split('k')[0]) * 1000}\t{int(r[3]) - int(r[2])}\n")
    return {"plink2": f"{d}/arm_plink2.prune.in", "p2_all": f"{d}/arm_p2_all.prune.in",
            "ldprio": f"{d}/arm_ldprio.snplist"}


def run_smartpca_wt(p2, smartpca, d, unpruned, tag, snplist, threads):
    b = os.path.join(d, tag)
    if snplist:
        run_q([p2, "--bfile", unpruned, "--extract", snplist, "--make-bed", "--out", b, "--threads", "2"])
    elif unpruned != b:
        run_q([p2, "--bfile", unpruned, "--make-bed", "--out", b, "--threads", "2"])
    with open(f"{b}.fam") as fin, open(f"{b}.ind", "w") as fout:
        for l in fin:
            fout.write(f"{l.split()[1]}\tU\tANCHOR\n")
    with open(f"{b}.par", "w") as f:
        f.write(f"genotypename: {b}.bed\nsnpname: {b}.bim\nindivname: {b}.ind\n"
                f"evecoutname: {b}.evec\nevaloutname: {b}.eval\nsnpweightoutname: {b}.snpwt\n"
                f"altnormstyle: NO\nnumoutevec: 4\nnumoutlieriter: 0\nnumthreads: {threads}\n")
    with open(f"{b}.log", "w") as lf:
        subprocess.run([smartpca, "-p", f"{b}.par"], stdout=lf, stderr=subprocess.STDOUT, check=True)


def run_panel(panel, rep, env, fig_dir):
    p2, ldprio, thin_bin, smartpca, work_root, threads = env
    d = os.path.join(work_root, f"11_loadings_{panel}")
    os.makedirs(d, exist_ok=True)
    if panel in ("global", "regional", "eas"):
        src = os.path.join(work_root, f"08_smartpca_2m_{panel}_40k")
        if not os.path.exists(f"{src}/anchors_qc.bed"):
            raise SystemExit(f"Missing {src}/anchors_qc.bed: run 08_smartpca_validation.py --mode {panel} first")
        unpruned = f"{src}/anchors_qc"
        arms = {"plink2": f"{src}/arm_plink2.prune.in", "p2_all": f"{src}/arm_p2_all_r{rep}.prune.in",
                "ldprio": f"{src}/arm_ldprio_r{rep}.snplist"}
    else:
        src = os.path.join(work_root, f"10_loadings_{panel}", "m2_unpruned")
        if not os.path.exists(f"{src}.bed"):
            raise SystemExit(f"Missing {src}.bed: run 10_pca_loadings.py --panel {panel} first")
        arms = build_holdout(panel, src, d, p2, ldprio, thin_bin, threads)
        unpruned = f"{d}/unpruned"

    jobs = [("unpruned", None)] + [(a, arms[a]) for a in ("plink2", "p2_all", "ldprio")]
    w = max(1, min(4, threads // 3))
    with ThreadPoolExecutor(max_workers=w) as ex:
        list(ex.map(lambda j: run_smartpca_wt(p2, smartpca, d, unpruned, j[0], j[1], max(1, threads // w)), jobs))

    r_script = os.path.join(d, "plot_loadings.R")
    open(r_script, "w").write(PLOT_R)
    out_png = os.path.join(fig_dir, f"loadings_by_arm_{panel}.png")
    out_tsv = os.path.join(d, "loadings_summary.tsv")
    title = f"{TITLES[panel]} — PC1–PC4 SNP loadings by pruning method (100% of SNPs, numoutlieriter: 0)"
    subprocess.run(["Rscript", r_script, d, title, out_png, out_tsv, panel], check=True)
    return out_tsv


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--panel", choices=["global", "regional", "eas", "nweur", "eas374", "all"], default="all")
    ap.add_argument("--rep", type=int, default=1, choices=[1, 2, 3, 4],
                    help="Script-08 replicate whose PLINK preferred / ldprio panels are used (global/regional/eas)")
    ap.add_argument("--summary", default=None, help="Write the combined summary TSV here (default: summary_data/)")
    args = ap.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))
    fig_dir = os.path.normpath(os.path.join(script_dir, "..", "figures"))
    env = (os.environ["PLINK2_BIN"], os.environ["LDPRIO_BIN"],
           os.environ.get("THIN_BIN", os.path.normpath(os.path.join(script_dir, "..", "thin_tool", "target", "release", "thin"))),
           os.environ["SMARTPCA_BIN"], os.environ.get("WORKDIR", "/tmp/ldprio_paper_benchmarks"),
           int(os.environ.get("THREADS", "8")))

    panels = ["global", "regional", "eas", "nweur", "eas374"] if args.panel == "all" else [args.panel]
    tsvs = [run_panel(p, args.rep, env, fig_dir) for p in panels]

    out = args.summary or os.path.normpath(os.path.join(script_dir, "..", "summary_data",
                                                        f"loadings_by_arm_{args.panel}.tsv"))
    with open(out, "w") as fout:
        for i, t in enumerate(tsvs):
            lines = open(t).readlines()
            fout.writelines(lines if i == 0 else lines[1:])
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
