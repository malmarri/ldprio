#!/usr/bin/env python3
"""Benchmark (vi): Downstream EIGENSOFT smartpca v18725 projection on AADR v66.2M (2.14M SNPs)
across 3 geographic scales:
  --mode global   : Global HGDP (172 anchors, 32 test)
  --mode regional : Regional West & South-Central Eurasia HGDP (90 anchors, 20 test)
  --mode eas      : Sub-regional East Asia CHB + JPT + CDX (120 anchors, 24 test)

Zero-mismatch single-run joint projection protocol:
  1. Applies QC (--maf 0.01 --geno 0.05 on autosomal sites in anchors) in PLINK 2, downsamples
     test genomes to 4 rotated mixed-coverage tiers (5k, 10k, 20k, 40k called sites,
     pseudo-haploidised), and LD-prunes the QC-passing panel with PLINK 2, PLINK 2
     --indep-preferred, and ldprio (200-variant window, r^2 = 0.4).
  2. For each (arm, replicate), merges anchors_qc + test_full_dip_qc (TEST_TRUTH) + downsampled
     test genomes (TEST_DOWN) extracted to that arm's pruned SNP list into ONE single PLINK BED.
  3. Runs ONE single smartpca v18725 call per (arm, replicate) with:
       poplistname: ANCHOR only, altnormstyle: NO, lsqproject: YES, newshrink: YES,
       numoutlieriter: 0, numoutevec: 4.
     Projecting TEST_TRUTH and TEST_DOWN onto the identical anchor eigenvector matrix in the same
     run guarantees 0.000000 SD anchor mismatch, requires no Procrustes or sign-flip alignment,
     and treats all three pruning arms symmetrically.
  4. Standardises PC1..PC3 by that run's exact anchor SD, computes per-genome Euclidean PC1-2 and
     PC1-3 drift between TEST_DOWN and TEST_TRUTH, counts kept LD-pruned SNPs, and writes the TSV.

Reads paths from config.env (AADR2M_PREFIX, PLINK2_BIN, LDPRIO_BIN, SMARTPCA_BIN, WORKDIR, THREADS).
"""
import argparse
import math
import os
import random
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from statistics import mean, median

TIERS = [5000, 10000, 20000, 40000]
ARMS = ["plink2", "p2_all", "ldprio"]


def run_q(cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def pmerge(p2, b1, b2, out, threads, extra=None):
    cmd = [p2, "--bfile", b1, "--pmerge", f"{b2}.bed", f"{b2}.bim", f"{b2}.fam",
           "--make-bed", "--out", out, "--threads", str(threads)]
    if extra:
        cmd.extend(extra)
    run_q(cmd)


def extract_tgeno(aadr_prefix, keep_set, out_prefix):
    """Stream selected samples directly from AADR TGENO -> PLINK .bed/.bim/.fam."""
    import numpy as np
    sel = []
    with open(f"{aadr_prefix}.ind") as f:
        for idx, line in enumerate(f):
            p = line.split()
            if len(p) >= 3 and p[0] in keep_set:
                sel.append((idx, p[0], p[1], p[2]))
    n_sel = len(sel)
    assert n_sel == len(keep_set), f"Matched {n_sel}/{len(keep_set)} samples"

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


def count_called_down(bfile, test_ids):
    """Fast zero-dependency count of called (non-missing) sites per downsampled test genome."""
    fam = [l.split()[1] for l in open(f"{bfile}.fam")]
    n = len(fam)
    bps = (n + 3) // 4
    bed = open(f"{bfile}.bed", "rb").read()
    # 256-entry lookup tables: 1 if 2-bit genotype at slot s != 1 (missing), else 0
    luts = [bytes(1 if ((b >> (s * 2)) & 3) != 1 else 0 for b in range(256)) for s in range(4)]
    cnts = {}
    for i, iid in enumerate(fam):
        if "_c" in iid:
            base = iid.split("_c")[0]
            if base in test_ids:
                col = bed[3 + (i // 4)::bps]
                cnts[base] = col.translate(luts[i % 4]).count(1)
    return cnts


def score_joint(d, out_tsv, mode=None, anc_pop_map=None, scatter_tsv=None):
    rows = []
    scatter_rows = []
    ref_anc_pc = None  # joint_plink2_r1 standardised anchor PC1-2 for consistent visual orientation

    for r in range(1, 5):
        tier_map, pop_map = {}, {}
        with open(f"{d}/rep{r}_tiers.tsv") as f:
            next(f)
            for l in f:
                _, iid, pop, tgt = l.strip().split("\t")
                tier_map[iid] = int(tgt)
                pop_map[iid] = pop
        test_ids = set(tier_map)

        for arm in ARMS:
            stem = f"{d}/joint_{arm}_r{r}"
            anc, anc_iids, truth, down = [], [], {}, {}
            with open(f"{stem}.evec") as f:
                for l in f:
                    l = l.strip()
                    if not l or l.startswith("#"):
                        continue
                    p = l.split()
                    iid = p[0].split(":")[-1]
                    pcs = (float(p[1]), float(p[2]), float(p[3]))
                    grp = p[-1]
                    if grp == "ANCHOR":
                        anc.append(pcs)
                        anc_iids.append(iid)
                    elif grp == "TEST_TRUTH":
                        truth[iid[:-6]] = pcs
                    elif grp == "TEST_DOWN":
                        down[iid.split("_c")[0]] = pcs
            means = [mean(v[k] for v in anc) for k in range(3)]
            sds = [math.sqrt(sum((v[k] - means[k]) ** 2 for v in anc) / (len(anc) - 1)) for k in range(3)]
            cnts = count_called_down(stem, test_ids)

            # Visual orientation sign-match against joint_plink2_r1 anchor PCs (does not affect Euclidean drift)
            anc_std = {iid: ((v[0] - means[0]) / sds[0], (v[1] - means[1]) / sds[1]) for iid, v in zip(anc_iids, anc)}
            if ref_anc_pc is None and arm == "plink2" and r == 1:
                ref_anc_pc = anc_std
                if scatter_tsv and mode:
                    for iid in anc_iids:
                        p1, p2v = anc_std[iid]
                        pop = anc_pop_map.get(iid, "ANCHOR") if anc_pop_map else "ANCHOR"
                        pop = pop.replace(".DG", "").replace("PapuanHighlands", "Papuan")
                        scatter_rows.append((mode, "ANCHOR", 0, "anchor", iid, pop, p1, p2v, p1, p2v))
            s1, s2 = 1.0, 1.0
            if ref_anc_pc is not None:
                c1 = sum(anc_std[i][0] * ref_anc_pc[i][0] for i in anc_iids if i in ref_anc_pc)
                c2 = sum(anc_std[i][1] * ref_anc_pc[i][1] for i in anc_iids if i in ref_anc_pc)
                s1 = 1.0 if c1 >= 0 else -1.0
                s2 = 1.0 if c2 >= 0 else -1.0

            for iid in sorted(test_ids):
                tv, dv = truth[iid], down[iid]
                d1, d2, d3 = (dv[0] - tv[0]) / sds[0], (dv[1] - tv[1]) / sds[1], (dv[2] - tv[2]) / sds[2]
                rows.append((r, iid, pop_map[iid], tier_map[iid], arm, cnts[iid],
                             math.hypot(d1, d2), math.sqrt(d1*d1 + d2*d2 + d3*d3)))
                if scatter_tsv and mode:
                    tp1 = s1 * (tv[0] - means[0]) / sds[0]
                    tp2 = s2 * (tv[1] - means[1]) / sds[1]
                    dp1 = s1 * (dv[0] - means[0]) / sds[0]
                    dp2 = s2 * (dv[1] - means[1]) / sds[1]
                    scatter_rows.append((mode, "TEST", tier_map[iid], arm, iid, pop_map[iid], tp1, tp2, dp1, dp2))

    with open(out_tsv, "w") as fout:
        fout.write("rep\tiid\tpop\ttier\tarm\tkept_snps\tdist_pc2\tdist_pc3\n")
        for row in rows:
            fout.write(f"{row[0]}\t{row[1]}\t{row[2]}\t{row[3]}\t{row[4]}\t{row[5]}\t{row[6]:.6f}\t{row[7]:.6f}\n")
    print(f"Wrote {out_tsv} ({len(rows)} rows)")

    if scatter_tsv and scatter_rows:
        with open(scatter_tsv, "w") as fout:
            fout.write("scale\tkind\ttier\tarm\tiid\tpop\ttruth_pc1\ttruth_pc2\tdown_pc1\tdown_pc2\n")
            for row in scatter_rows:
                fout.write(f"{row[0]}\t{row[1]}\t{row[2]}\t{row[3]}\t{row[4]}\t{row[5]}\t{row[6]:.5f}\t{row[7]:.5f}\t{row[8]:.5f}\t{row[9]:.5f}\n")
        print(f"Wrote {scatter_tsv} ({len(scatter_rows)} rows)")

    # Report unthinned pseudo-haploidisation floor if joint_floor.evec exists
    floor_evec = f"{d}/joint_floor.evec"
    if os.path.exists(floor_evec):
        anc_f, tr_f, ph_f = [], {}, {}
        with open(floor_evec) as f:
            for l in f:
                l = l.strip()
                if not l or l.startswith("#"):
                    continue
                p = l.split()
                iid = p[0].split(":")[-1]
                pcs = (float(p[1]), float(p[2]), float(p[3]))
                grp = p[-1]
                if grp == "ANCHOR":
                    anc_f.append(pcs)
                elif grp == "TEST_TRUTH":
                    tr_f[iid[:-6]] = pcs
                elif grp == "TEST_PH":
                    ph_f[iid[:-3]] = pcs
        sds_f = [math.sqrt(sum((v[k] - mean(x[k] for x in anc_f)) ** 2 for v in anc_f) / (len(anc_f) - 1)) for k in range(3)]
        fl2 = mean(math.hypot((ph_f[i][0] - tr_f[i][0]) / sds_f[0], (ph_f[i][1] - tr_f[i][1]) / sds_f[1]) for i in tr_f)
        fl3 = mean(math.sqrt(sum(((ph_f[i][k] - tr_f[i][k]) / sds_f[k]) ** 2 for k in range(3))) for i in tr_f)
        print(f"Unthinned pseudo-haploidisation floor (joint): PC1-2 = {fl2:.4f} SD | PC1-3 = {fl3:.4f} SD")

    for t in TIERS:
        parts = []
        for arm in ARMS:
            sub = [x for x in rows if x[3] == t and x[4] == arm]
            parts.append(f"{arm}: {mean(x[5] for x in sub):.0f} SNPs, mean={mean(x[6] for x in sub):.3f} (med={median(x[6] for x in sub):.3f})")
        print(f"  tier {t:>5}: " + " | ".join(parts))


def merge_scatter_files(work_root, out_tsv):
    """Concatenate per-mode scatter TSVs into summary_data/figure3_pca_scatter_5k10k.tsv."""
    header = None
    total = 0
    with open(out_tsv, "w") as fout:
        for m in ("global", "regional", "eas"):
            p = os.path.join(work_root, f"08_smartpca_2m_{m}_40k", f"scatter_{m}.tsv")
            with open(p) as fin:
                h = fin.readline()
                if header is None:
                    header = h
                    fout.write(header)
                for line in fin:
                    fout.write(line)
                    total += 1
    print(f"Merged scatter coordinates into {out_tsv} ({total} rows)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["global", "regional", "eas"])
    ap.add_argument("--analyze-only", default=None, help="Re-score existing joint smartpca outputs in this dir")
    ap.add_argument("--merge-scatter", default=None, help="Concatenate scatter_{global,regional,eas}.tsv into this TSV path")
    args = ap.parse_args()

    if args.merge_scatter:
        merge_scatter_files(os.environ.get("WORKDIR", "/tmp/ldprio_paper_benchmarks"), args.merge_scatter)
        return
    if not args.mode:
        ap.error("--mode is required unless --merge-scatter is specified")

    script_dir = os.path.dirname(os.path.abspath(__file__))
    sl = os.path.normpath(os.path.join(script_dir, "..", "sample_lists"))
    thin_bin = os.environ.get("THIN_BIN", os.path.normpath(os.path.join(script_dir, "..", "thin_tool", "target", "release", "thin")))

    if args.mode == "global":
        anc_tsv, tst_tsv, seed_base = "anchors_k9_unsup.tsv", "test_k9_unsup.tsv", 300
        out_name = "smartpca_2m_global_k9_40k_joint.tsv"
    elif args.mode == "regional":
        anc_tsv, tst_tsv, seed_base = "admixture_k4_anchors.tsv", "admixture_k4_test.tsv", 200
        out_name = "smartpca_2m_reg_weur_40k_joint.tsv"
    else:
        anc_tsv, tst_tsv, seed_base = "eas_k3_anchors.tsv", "eas_k3_test.tsv", 970
        out_name = "smartpca_2m_eas_k3_40k_joint.tsv"

    if args.analyze_only:
        anc_rows = [l.strip().split("\t") for l in list(open(os.path.join(sl, anc_tsv)))[1:]]
        anc_pop_map = {r[1]: r[2] for r in anc_rows}
        score_joint(args.analyze_only, os.path.join(args.analyze_only, out_name),
                    mode=args.mode, anc_pop_map=anc_pop_map,
                    scatter_tsv=os.path.join(args.analyze_only, f"scatter_{args.mode}.tsv"))
        return

    aadr2m = os.environ["AADR2M_PREFIX"]
    p2 = os.environ["PLINK2_BIN"]
    ldprio = os.environ["LDPRIO_BIN"]
    smartpca = os.environ["SMARTPCA_BIN"]
    threads = int(os.environ.get("THREADS", "8"))

    d = os.path.join(os.environ.get("WORKDIR", "/tmp/ldprio_paper_benchmarks"), f"08_smartpca_2m_{args.mode}_40k")
    os.makedirs(d, exist_ok=True)

    anchors = [l.strip().split("\t") for l in list(open(os.path.join(sl, anc_tsv)))[1:]]
    tests = [l.strip().split("\t") for l in list(open(os.path.join(sl, tst_tsv)))[1:]]
    anchor_ids = {r[1] for r in anchors}
    test_ids = {r[1] for r in tests}
    all_ids = anchor_ids | test_ids

    for r in range(4):
        with open(f"{d}/rep{r+1}_tiers.tsv", "w") as f:
            f.write("fid\tiid\tpop\ttarget_snps\n")
            for row in tests:
                fid, iid, pop, k = row[0], row[1], row[2], int(row[-1])
                f.write(f"{fid}\t{iid}\t{pop}\t{TIERS[(k + r) % 4]}\n")

    extract_tgeno(aadr2m, all_ids, f"{d}/raw_2m")
    # Build .keep files using the exact FIDs from raw_2m.fam (matching on IID)
    with open(f"{d}/raw_2m.fam") as fin, open(f"{d}/anchors.keep", "w") as fa, open(f"{d}/test.keep", "w") as ft:
        for l in fin:
            p = l.split()
            if p[1] in anchor_ids:
                fa.write(f"{p[0]}\t{p[1]}\n")
            elif p[1] in test_ids:
                ft.write(f"{p[0]}\t{p[1]}\n")
    run_q([p2, "--bfile", f"{d}/raw_2m", "--autosome", "--make-bed", "--out", f"{d}/auto_sub", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/auto_sub", "--keep", f"{d}/anchors.keep", "--maf", "0.01", "--geno", "0.05",
           "--write-snplist", "--out", f"{d}/qc", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/auto_sub", "--keep", f"{d}/anchors.keep", "--extract", f"{d}/qc.snplist",
           "--make-bed", "--out", f"{d}/anchors_qc", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/auto_sub", "--keep", f"{d}/test.keep", "--make-bed", "--out", f"{d}/test_raw_auto", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/auto_sub", "--keep", f"{d}/test.keep", "--extract", f"{d}/qc.snplist",
           "--make-bed", "--out", f"{d}/test_full_dip_qc", "--threads", str(threads)])

    # Create _TRUTH-suffixed diploid copy and _PH-suffixed unthinned pseudo-haploid copy (for floor)
    shutil.copyfile(f"{d}/test_full_dip_qc.bed", f"{d}/test_truth_dip.bed")
    shutil.copyfile(f"{d}/test_full_dip_qc.bim", f"{d}/test_truth_dip.bim")
    with open(f"{d}/test_full_dip_qc.fam") as fin, open(f"{d}/test_truth_dip.fam", "w") as fout:
        for l in fin:
            p = l.split()
            fout.write(f"TRUTH\t{p[1]}_TRUTH\t{p[2]}\t{p[3]}\t{p[4]}\t{p[5]}\n")

    with open(f"{d}/test_full_dip_qc.bed", "rb") as f:
        ph_bed = bytearray(f.read())
    ph_fam = open(f"{d}/test_full_dip_qc.fam").readlines()
    ph_bim = open(f"{d}/test_full_dip_qc.bim").read()
    n_ph, m_ph = len(ph_fam), ph_bim.count("\n")
    bps_ph = (n_ph + 3) // 4
    rng_ph = random.Random(777)
    for j in range(m_ph):
        base = 3 + j * bps_ph
        for s in range(n_ph):
            bidx, shift = base + (s // 4), (s % 4) * 2
            if ((ph_bed[bidx] >> shift) & 3) == 2:
                ng = 0 if (rng_ph.getrandbits(1) == 0) else 3
                ph_bed[bidx] = (ph_bed[bidx] & ~(3 << shift)) | (ng << shift)
    open(f"{d}/test_full_ph_qc.bed", "wb").write(ph_bed)
    open(f"{d}/test_full_ph_qc.bim", "w").write(ph_bim)
    with open(f"{d}/test_full_ph_qc.fam", "w") as fout:
        for l in ph_fam:
            p = l.split()
            fout.write(f"PH\t{p[1]}_PH\t{p[2]}\t{p[3]}\t{p[4]}\t{p[5]}\n")

    run_q([p2, "--bfile", f"{d}/anchors_qc", "--indep-pairwise", "200", "25", "0.4",
           "--out", f"{d}/arm_plink2", "--threads", str(threads)])
    p2_snps = f"{d}/arm_plink2.prune.in"

    poplist = f"{d}/joint_poplist.txt"
    with open(poplist, "w") as f:
        f.write("ANCHOR\n")

    # Joint floor job: anchors_qc + test_truth_dip + test_full_ph_qc on arm_plink2.prune.in
    floor_stem = f"{d}/joint_floor"
    with open(f"{floor_stem}.mergelist", "w") as f:
        f.write(f"{d}/test_truth_dip\n{d}/test_full_ph_qc\n")
    run_q([p2, "--bfile", f"{d}/anchors_qc", "--pmerge-list", f"{floor_stem}.mergelist", "bfile",
           "--extract", p2_snps, "--make-bed", "--out", floor_stem, "--threads", str(threads)])
    with open(f"{floor_stem}.fam") as fin, open(f"{floor_stem}.ind", "w") as fout:
        for l in fin:
            iid = l.split()[1]
            grp = "ANCHOR" if iid in anchor_ids else ("TEST_TRUTH" if iid.endswith("_TRUTH") else "TEST_PH")
            fout.write(f"{iid}\tU\t{grp}\n")
    with open(f"{floor_stem}.par", "w") as f:
        f.write(f"""genotypename: {floor_stem}.bed
snpname: {floor_stem}.bim
indivname: {floor_stem}.ind
evecoutname: {floor_stem}.evec
evaloutname: {floor_stem}.eval
poplistname: {poplist}
altnormstyle: NO
lsqproject: YES
newshrink: YES
numoutevec: 4
numoutlieriter: 0
numthreads: 2
""")

    jobs = [floor_stem]
    for r in range(1, 5):
        thin_p = f"{d}/thin_r{r}"
        run_q([thin_bin, f"{d}/test_raw_auto", thin_p, str(seed_base + r), "5000,10000,20000,40000", "1"])
        keep_lines = []
        with open(f"{d}/rep{r}_tiers.tsv") as f:
            next(f)
            for l in f:
                _, iid, _, tgt = l.strip().split("\t")
                keep_lines.append(f"DOWNSAMPLED\t{iid}_c{int(tgt)//1000}k_r1\n")
        kf = f"{d}/rep{r}_test.keep"
        open(kf, "w").writelines(keep_lines)
        test_qc = f"{d}/test_r{r}_ph_qc"
        run_q([p2, "--bfile", thin_p, "--keep", kf, "--extract", f"{d}/qc.snplist", "--make-bed", "--out", test_qc, "--threads", str(threads)])
        pmerge(p2, f"{d}/anchors_qc", test_qc, f"{d}/prune_in_r{r}", threads)
        run_q([p2, "--bfile", test_qc, "--geno", "0.999999", "--write-snplist", "--out", f"{d}/pref_r{r}", "--threads", str(threads)])
        run_q([p2, "--bfile", f"{d}/anchors_qc", "--indep-preferred", f"{d}/pref_r{r}.snplist",
               "--indep-pairwise", "200", "25", "0.4", "--out", f"{d}/arm_p2_all_r{r}", "--threads", str(threads)])
        run_q([ldprio, "--bfile", f"{d}/prune_in_r{r}", "--priority-samples", kf, "--ld-samples", f"{d}/anchors.keep",
               "--window", "200", "--r2", "0.4", "--threads", str(threads), "--out", f"{d}/arm_ldprio_r{r}"])

        arms_map = {"plink2": p2_snps, "p2_all": f"{d}/arm_p2_all_r{r}.prune.in", "ldprio": f"{d}/arm_ldprio_r{r}.snplist"}
        for arm, sp in arms_map.items():
            stem = f"{d}/joint_{arm}_r{r}"
            mlist = f"{stem}.mergelist"
            with open(mlist, "w") as f:
                f.write(f"{d}/test_truth_dip\n{test_qc}\n")
            run_q([p2, "--bfile", f"{d}/anchors_qc", "--pmerge-list", mlist, "bfile",
                   "--extract", sp, "--make-bed", "--out", stem, "--threads", str(threads)])
            with open(f"{stem}.fam") as fin, open(f"{stem}.ind", "w") as fout:
                for l in fin:
                    iid = l.split()[1]
                    grp = "ANCHOR" if iid in anchor_ids else ("TEST_TRUTH" if iid.endswith("_TRUTH") else "TEST_DOWN")
                    fout.write(f"{iid}\tU\t{grp}\n")
            with open(f"{stem}.par", "w") as f:
                f.write(f"""genotypename: {stem}.bed
snpname: {stem}.bim
indivname: {stem}.ind
evecoutname: {stem}.evec
evaloutname: {stem}.eval
poplistname: {poplist}
altnormstyle: NO
lsqproject: YES
newshrink: YES
numoutevec: 4
numoutlieriter: 0
numthreads: 2
""")
            jobs.append(stem)

    with ThreadPoolExecutor(max_workers=max(1, threads // 2)) as ex:
        def run_sp(stem):
            with open(f"{stem}.log", "w") as lf:
                subprocess.run([smartpca, "-p", f"{stem}.par"], stdout=lf, stderr=subprocess.STDOUT, check=True)
        list(ex.map(run_sp, jobs))

    anc_pop_map = {r[1]: r[2] for r in anchors}
    score_joint(d, os.path.join(d, out_name), mode=args.mode, anc_pop_map=anc_pop_map,
                scatter_tsv=os.path.join(d, f"scatter_{args.mode}.tsv"))


if __name__ == "__main__":
    main()
