#!/usr/bin/env python3
"""Supplementary Figures S3-S4: Genome-wide PC1-PC4 SNP-loading Manhattan plots
before and after LD pruning on Human Origins (~593k) and AADR 2.14M panels.

Reproduces:
  --panel global   : Supplementary Figure S3A (172 Global HGDP anchors)
  --panel regional : Supplementary Figure S3B (90 Regional W/SC Eurasia HGDP anchors)
  --panel eas120   : Supplementary Figure S3C (120 Sub-regional East Asia anchors)
  --panel nweur    : Supplementary Figure S4A (215 unrelated NW European .DG genomes:
                     CEU, GBR, French, Orcadian; --king-cutoff 0.0442, excluding HGDP00521.DG)
  --panel eas374   : Supplementary Figure S4B (374 unrelated East Asian .DG genomes:
                     CHB, CHS, CDX, KHV; --king-cutoff 0.0442)
  --panel all      : Runs all five panels, stacks S3A-C into figs6_loadings_anchors.png,
                     and stacks S4A-B into figs4_loadings_nweur_eas.png

Reads AADR2M_PREFIX as EIGENSTRAT/TGENO (.geno/.snp/.ind) via extract_tgeno (matching
config.env and scripts 07-08) and extracts HO-site SNP IDs from AADR_HO_BFILE.bim.
All runs use EIGENSOFT smartpca v18725 with numoutlieriter: 0 and snpweightoutname,
plotting 100% of SNPs across chromosomes 1-22 (chr6 highlighted in orange, chr8 in purple).

Reads paths from config.env (AADR_HO_BFILE, AADR2M_PREFIX, PLINK2_BIN, SMARTPCA_BIN,
WORKDIR, THREADS).
"""
import argparse
import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

PLOT_R = r"""
suppressMessages({library(ggplot2); library(grid)})
args <- commandArgs(trailingOnly = TRUE)
d <- args[1]; title_str <- args[2]; out_png <- args[3]

load_1234 <- function(bim_path, snpwt_path) {
  bim <- read.table(bim_path, colClasses = c("integer","character","NULL","integer","NULL","NULL"),
                    col.names = c("chr","id","cm","pos","a1","a2"))
  wt <- read.table(snpwt_path, colClasses = c("character","NULL","NULL","numeric","numeric","numeric","numeric"),
                   col.names = c("id","c","p","w1","w2","w3","w4"))
  df <- merge(bim, wt, by = "id", sort = FALSE)
  df <- df[order(df$chr, df$pos), ]
  chr_len <- tapply(df$pos, df$chr, max)
  offsets <- c(0, cumsum(as.numeric(chr_len))[-length(chr_len)])
  names(offsets) <- names(chr_len)
  df$cum_bp <- df$pos + offsets[as.character(df$chr)]
  centers <- tapply(df$cum_bp, df$chr, function(x) mean(range(x)))
  list(df = df, centers = centers)
}

th <- theme_minimal(base_size = 7.4) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#efefef", linewidth = 0.25),
    axis.line = element_line(colour = "#333333", linewidth = 0.35),
    plot.title = element_text(face = "bold", size = 7.6, colour = "#111111", margin = margin(b = 2)),
    legend.position = "none",
    axis.text.x = element_text(size = 5.6),
    plot.margin = margin(2, 4, 2, 4)
  )

make_cell <- function(obj, pc_idx, title, ymax) {
  df <- obj$df
  w <- abs(df[[paste0("w", pc_idx)]])
  sub <- data.frame(x = df$cum_bp / 1e6, y = w, chr = df$chr)
  sub$cg <- ifelse(sub$chr == 6, "chr6", ifelse(sub$chr == 8, "chr8", ifelse(sub$chr %% 2 == 1, "odd", "even")))
  ggplot(sub, aes(x = x, y = y, colour = cg)) +
    geom_point(size = 0.30, alpha = 0.6) +
    scale_colour_manual(values = c("chr6" = "#d95f02", "chr8" = "#7570b3", "odd" = "#4a74b4", "even" = "#9ab3d5")) +
    scale_x_continuous(breaks = as.numeric(obj$centers) / 1e6, labels = names(obj$centers)) +
    scale_y_continuous(limits = c(0, ymax)) +
    labs(title = title, x = if (pc_idx == 4) "Chromosome" else NULL, y = paste0("|PC", pc_idx, "|")) + th
}

objs <- list(
  load_1234(file.path(d, "ho_unpruned.bim"), file.path(d, "ho_unpruned.snpwt")),
  load_1234(file.path(d, "ho_pruned.bim"),   file.path(d, "ho_pruned.snpwt")),
  load_1234(file.path(d, "m2_unpruned.bim"), file.path(d, "m2_unpruned.snpwt")),
  load_1234(file.path(d, "m2_pruned.bim"),   file.path(d, "m2_pruned.snpwt"))
)
hdrs <- c(
  sprintf("HO Unpruned (%dk)", round(nrow(objs[[1]]$df)/1000)),
  sprintf("HO LD-pruned (%dk)", round(nrow(objs[[2]]$df)/1000)),
  sprintf("2.14M Unpruned (%.2fM)", nrow(objs[[3]]$df)/1e6),
  sprintf("2.14M LD-pruned (%dk)", round(nrow(objs[[4]]$df)/1000))
)

png(out_png, width = 13.6, height = 8.6, units = "in", res = 300)
grid.newpage()
pushViewport(viewport(layout = grid.layout(6, 4, heights = unit(c(0.32, 0.26, 1, 1, 1, 1), c("in", "in", "null", "null", "null", "null")))))
grid.text(title_str, gp = gpar(fontface = "bold", fontsize = 10.5, col = "#111111"),
          vp = viewport(layout.pos.row = 1, layout.pos.col = 1:4))
for (c in 1:4) {
  grid.text(hdrs[c], gp = gpar(fontface = "bold", fontsize = 9.0, col = "#222222"),
            vp = viewport(layout.pos.row = 2, layout.pos.col = c))
}
for (k in 1:4) {
  ymax <- max(sapply(objs, function(o) max(abs(o$df[[paste0("w", k)]])))) * 1.08
  for (c in 1:4) {
    maxw <- max(abs(objs[[c]]$df[[paste0("w", k)]]))
    print(make_cell(objs[[c]], k, sprintf("PC%d (max |w| = %.2f)", k, maxw), ymax),
          vp = viewport(layout.pos.row = k + 2, layout.pos.col = c))
  }
}
invisible(dev.off())
cat("Wrote", out_png, "\n")
"""


def run_q(cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def extract_tgeno(aadr_prefix, keep_set, out_prefix):
    """Stream selected samples directly from AADR TGENO (.geno/.snp/.ind) -> PLINK .bed/.bim/.fam."""
    import numpy as np
    sel = []
    with open(f"{aadr_prefix}.ind") as f:
        for idx, line in enumerate(f):
            p = line.split()
            if len(p) >= 3 and p[0] in keep_set:
                sel.append((idx, p[0], p[1], p[2]))
    n_sel = len(sel)
    assert n_sel > 0, f"No samples matched in {aadr_prefix}.ind"

    with open(f"{out_prefix}.fam", "w") as fout:
        for _, iid, sex, pop in sel:
            sc = "1" if sex == "M" else ("2" if sex == "F" else "0")
            fout.write(f"{pop}\t{iid}\t0\t0\t{sc}\t-9\n")

    n_snps = 0
    with open(f"{aadr_prefix}.snp") as fin, open(f"{out_prefix}.bim", "w") as fout:
        for line in fin:
            p = line.split()
            if len(p) < 6:
                continue
            fout.write(f"{p[1]}\t{p[0]}\t{p[2]}\t{p[3]}\t{p[4]}\t{p[5]}\n")
            n_snps += 1

    rlen = (n_snps + 3) // 4
    raw = np.empty((n_sel, rlen), dtype=np.uint8)
    with open(f"{aadr_prefix}.geno", "rb") as fg:
        for k, (orig_idx, _, _, _) in enumerate(sel):
            fg.seek(48 + orig_idx * rlen)
            raw[k, :] = np.frombuffer(fg.read(rlen), dtype=np.uint8)

    lut = np.array([3, 2, 0, 1], dtype=np.uint8)
    bps = (n_sel + 3) // 4
    pad = bps * 4 - n_sel
    with open(f"{out_prefix}.bed", "wb") as fb:
        fb.write(b"\x6c\x1b\x01")
        for b0 in range(0, rlen, 100000):
            b1 = min(rlen, b0 + 100000)
            sub = raw[:, b0:b1]
            unp = np.empty((n_sel, (b1 - b0) * 4), dtype=np.uint8)
            unp[:, 0::4] = lut[(sub >> 6) & 3]
            unp[:, 1::4] = lut[(sub >> 4) & 3]
            unp[:, 2::4] = lut[(sub >> 2) & 3]
            unp[:, 3::4] = lut[sub & 3]
            unp = unp[:, :min(n_snps, b1 * 4) - b0 * 4]
            t_mat = unp.T
            if pad:
                t_mat = np.pad(t_mat, ((0, 0), (0, pad)), constant_values=0)
            fb.write((t_mat[:, 0::4] | (t_mat[:, 1::4] << 2) | (t_mat[:, 2::4] << 4) | (t_mat[:, 3::4] << 6)).tobytes())
    return n_sel


def iids_from_ind_pops(ind_path, pop_set):
    """Select .DG modern diploid IIDs belonging to pop_set from AADR .ind."""
    iids = set()
    with open(ind_path) as fin:
        for l in fin:
            p = l.split()
            if len(p) >= 3 and p[0].endswith(".DG") and p[2] in pop_set:
                iids.add(p[0])
    return iids


def iids_from_tsv(tsv_path):
    return {l.strip().split("\t")[1] for l in list(open(tsv_path))[1:] if l.strip()}


def run_smartpca_wt(smartpca, workdir, tag, threads=3):
    t0 = time.time()
    bfile = os.path.join(workdir, tag)
    ind = f"{bfile}.ind"
    with open(f"{bfile}.fam") as fin, open(ind, "w") as fout:
        for l in fin:
            p = l.split()
            fout.write(f"{p[1]}\tU\tANCHOR\n")
    par = f"{bfile}.par"
    with open(par, "w") as f:
        f.write(
            f"genotypename: {bfile}.bed\n"
            f"snpname: {bfile}.bim\n"
            f"indivname: {ind}\n"
            f"evecoutname: {bfile}.evec\n"
            f"evaloutname: {bfile}.eval\n"
            f"snpweightoutname: {bfile}.snpwt\n"
            f"numoutevec: 4\n"
            f"numoutlieriter: 0\n"
            f"numthreads: {threads}\n"
        )
    with open(f"{bfile}.log", "w") as lf:
        subprocess.run([smartpca, "-p", par], stdout=lf, stderr=subprocess.STDOUT, check=True)
    return tag, time.time() - t0


def run_panel(panel, ho_bfile, m2_prefix, p2, smartpca, sl_dir, work_root, fig_dir, threads):
    d = os.path.join(work_root, f"10_loadings_{panel}")
    os.makedirs(d, exist_ok=True)

    king_filter = False
    if panel == "nweur":
        keep_iids = iids_from_ind_pops(f"{m2_prefix}.ind", {"CEU.DG", "GBR.DG", "French.DG", "Orcadian.DG", "CEU", "GBR", "French", "Orcadian"})
        # Exclude extreme genetic outlier HGDP00521.DG (>15 SD on PC2 in French.DG)
        keep_iids.discard("HGDP00521.DG")
        king_filter = True
        out_png = os.path.join(fig_dir, "figs3_loadings_nweur.png")
    elif panel == "eas374":
        keep_iids = iids_from_ind_pops(f"{m2_prefix}.ind", {"CHB.DG", "CHS.DG", "CDX.DG", "KHV.DG", "CHB", "CHS", "CDX", "KHV"})
        king_filter = True
        out_png = os.path.join(fig_dir, "figs4_loadings_eas374.png")
    elif panel == "global":
        keep_iids = iids_from_tsv(os.path.join(sl_dir, "anchors_k9_unsup.tsv"))
        out_png = os.path.join(fig_dir, "figs5a_loadings_global.png")
    elif panel == "regional":
        keep_iids = iids_from_tsv(os.path.join(sl_dir, "admixture_k4_anchors.tsv"))
        out_png = os.path.join(fig_dir, "figs5b_loadings_reg_wsc.png")
    elif panel == "eas120":
        keep_iids = iids_from_tsv(os.path.join(sl_dir, "eas_k3_anchors.tsv"))
        out_png = os.path.join(fig_dir, "figs5c_loadings_eas120.png")
    else:
        raise ValueError(panel)

    # 1. Stream selected samples from AADR v66.2M TGENO -> PLINK BED
    extract_tgeno(m2_prefix, keep_iids, f"{d}/raw_2m")

    # Apply --king-cutoff 0.0442 for fine-scale population panels (S3, S4)
    base_bed = f"{d}/raw_2m"
    if king_filter:
        run_q([p2, "--bfile", base_bed, "--autosome", "--king-cutoff", "0.0442",
               "--make-bed", "--out", f"{d}/unrel_2m", "--threads", str(threads)])
        base_bed = f"{d}/unrel_2m"

    n_final = sum(1 for _ in open(f"{base_bed}.fam"))
    if panel == "nweur":
        title = f"Northwest Europe (CEU, GBR, French, Orcadian; n = {n_final} unrelated, numoutlieriter: 0) — PC1–PC4 SNP Loadings (100% of SNPs)"
    elif panel == "eas374":
        title = f"East Asia (CHB, CHS, CDX, KHV; n = {n_final} unrelated, numoutlieriter: 0) — PC1–PC4 SNP Loadings (100% of SNPs)"
    elif panel == "global":
        title = f"Global HGDP Anchors (9 populations; n = {n_final}, numoutlieriter: 0) — PC1–PC4 SNP Loadings (100% of SNPs)"
    elif panel == "regional":
        title = f"Regional West/South-Central Eurasia (4 populations; n = {n_final}, numoutlieriter: 0) — PC1–PC4 SNP Loadings (100% of SNPs)"
    else:
        title = f"Sub-regional East Asia (CHB, JPT, CDX; {n_final} anchors, numoutlieriter: 0) — PC1–PC4 SNP Loadings (100% of SNPs)"

    ho_snps = os.path.join(d, "ho_sites.snplist")
    with open(f"{ho_bfile}.bim") as fin, open(ho_snps, "w") as fout:
        for l in fin:
            fout.write(l.split()[1] + "\n")

    # 2. Extract 2.14M and HO-site autosomal QC panels + PLINK LD pruning
    run_q([p2, "--bfile", base_bed, "--autosome", "--maf", "0.01", "--geno", "0.05",
           "--make-bed", "--out", f"{d}/m2_unpruned", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/m2_unpruned", "--indep-pairwise", "200", "25", "0.4",
           "--out", f"{d}/m2_ld", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/m2_unpruned", "--extract", f"{d}/m2_ld.prune.in",
           "--make-bed", "--out", f"{d}/m2_pruned", "--threads", str(threads)])

    run_q([p2, "--bfile", f"{d}/m2_unpruned", "--extract", ho_snps,
           "--make-bed", "--out", f"{d}/ho_unpruned", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/ho_unpruned", "--indep-pairwise", "200", "25", "0.4",
           "--out", f"{d}/ho_ld", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/ho_unpruned", "--extract", f"{d}/ho_ld.prune.in",
           "--make-bed", "--out", f"{d}/ho_pruned", "--threads", str(threads)])

    # 3. Run 4 smartpca SNP-loading jobs in parallel
    t0 = time.time()
    tags = ["ho_unpruned", "ho_pruned", "m2_unpruned", "m2_pruned"]
    per_job_threads = max(1, threads // 4)
    with ThreadPoolExecutor(max_workers=4) as ex:
        timings = list(ex.map(lambda tag: run_smartpca_wt(smartpca, d, tag, per_job_threads), tags))
    t_str = ", ".join(f"{tg}={dt:.1f}s" for tg, dt in timings)
    print(f"[{panel}] n={n_final}, 4 smartpca loading runs done in {time.time() - t0:.1f}s ({t_str})", flush=True)

    # 4. Render 4x4 Manhattan plot via R
    r_path = os.path.join(d, "plot_loadings.R")
    with open(r_path, "w") as f:
        f.write(PLOT_R)
    subprocess.run(["Rscript", r_path, d, title, out_png], check=True)
    return out_png


def stack_anchors(fig_dir):
    """Stack S5A-C vertically into figs6_loadings_anchors.png using PIL."""
    from PIL import Image
    imgs = [Image.open(os.path.join(fig_dir, f)) for f in (
        "figs5a_loadings_global.png",
        "figs5b_loadings_reg_wsc.png",
        "figs5c_loadings_eas120.png",
    )]
    w = max(im.width for im in imgs)
    pad = 40
    h = sum(im.height for im in imgs) + pad * (len(imgs) - 1)
    canvas = Image.new("RGB", (w, h), (255, 255, 255))
    y = 0
    for im in imgs:
        canvas.paste(im, (0, y))
        y += im.height + pad
    out = os.path.join(fig_dir, "figs6_loadings_anchors.png")
    canvas.save(out, dpi=(300, 300))
    print(f"Wrote combined {out}", flush=True)


def stack_nweur_eas(fig_dir):
    """Stack S4A (NW Europe) and S4B (East Asia) vertically with A/B panel labels."""
    from PIL import Image, ImageDraw, ImageFont
    imA = Image.open(os.path.join(fig_dir, "figs3_loadings_nweur.png"))
    imB = Image.open(os.path.join(fig_dir, "figs4_loadings_eas374.png"))
    w = max(imA.width, imB.width)
    pad = 60
    canvas = Image.new("RGB", (w, imA.height + imB.height + pad), (255, 255, 255))
    canvas.paste(imA, (0, 0))
    canvas.paste(imB, (0, imA.height + pad))
    draw = ImageDraw.Draw(canvas)
    try:
        font = ImageFont.truetype("/System/Library/Fonts/Helvetica.ttc", 88)
    except Exception:
        font = ImageFont.load_default()
    draw.text((28, 12), "A", fill=(17, 17, 17), font=font)
    draw.text((28, imA.height + pad + 12), "B", fill=(17, 17, 17), font=font)
    out = os.path.join(fig_dir, "figs4_loadings_nweur_eas.png")
    canvas.save(out, dpi=(300, 300))
    print(f"Wrote combined {out}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", choices=["nweur", "eas374", "global", "regional", "eas120", "all"], default="all")
    args = ap.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))
    sl_dir = os.path.normpath(os.path.join(script_dir, "..", "sample_lists"))
    fig_dir = os.path.normpath(os.path.join(script_dir, "..", "figures"))
    ho_bfile = os.environ.get("AADR_HO_BFILE", os.environ.get("HO_BFILE"))
    m2_prefix = os.environ["AADR2M_PREFIX"]
    p2 = os.environ["PLINK2_BIN"]
    smartpca = os.environ["SMARTPCA_BIN"]
    work_root = os.environ.get("WORKDIR", "/tmp/ldprio_paper_benchmarks")
    threads = int(os.environ.get("THREADS", "8"))

    panels = ["nweur", "eas374", "global", "regional", "eas120"] if args.panel == "all" else [args.panel]
    for p in panels:
        run_panel(p, ho_bfile, m2_prefix, p2, smartpca, sl_dir, work_root, fig_dir, threads)
    if args.panel == "all":
        stack_anchors(fig_dir)
        stack_nweur_eas(fig_dir)


if __name__ == "__main__":
    main()
