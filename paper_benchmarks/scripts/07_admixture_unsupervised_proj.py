#!/usr/bin/env python3
"""Benchmark (v): Self-referenced unsupervised ADMIXTURE + -P projection validation
(Figure 2A-C, Supplementary Tables S7-S8).

Reproduces all three geographic scales at 5,000, 10,000, 20,000, and 40,000 called sites:
  --mode k9  : Global HGDP K=9 (172 anchors, 32 test genomes, 486,182 HO QC SNPs; AADR v54.1 HO)
  --mode k4  : Regional West/South-Central Eurasia HGDP K=4 (90 anchors, 20 test genomes, 442,023 HO QC SNPs; AADR v54.1 HO)
  --mode eas : Sub-regional East Asia 1000G CHB+JPT+CDX K=3 (120 anchors, 24 test genomes, 398,260 HO QC SNPs; AADR v66.2M restricted to HO sites)

Self-referenced evaluation: for each pruning arm (plink2, p2_all, ldprio) and replicate,
reference allele frequencies (.P) are learned unsupervised on that arm's anchors and held
fixed (-P) when projecting BOTH downsampled pseudo-haploid and full-coverage diploid test
genomes onto that same .P matrix (zero plain-PLINK reference bias; exact O(K^3) Hungarian
alignment used only to report anchor stability across arms).

Reads paths from config.env (AADR_HO_BFILE, AADR2M_PREFIX for --mode eas, PLINK2_BIN,
LDPRIO_BIN, ADMIXTURE_BIN, THIN_BIN, WORKDIR, THREADS).
"""
import argparse
import os
import random
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from statistics import mean

TIERS = [5000, 10000, 20000, 40000]
ARMS = ["plink2", "p2_all", "ldprio"]


def run_q(cmd, cwd=None):
    subprocess.run(cmd, check=True, cwd=cwd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def pmerge(p2, b1, b2, out, threads, extra=None):
    cmd = [p2, "--bfile", b1, "--pmerge", f"{b2}.bed", f"{b2}.bim", f"{b2}.fam",
           "--make-bed", "--out", out, "--threads", str(threads)]
    if extra:
        cmd.extend(extra)
    run_q(cmd)


def hungarian_min(C):
    """Exact O(K^3) Hungarian algorithm for K x K cost matrix C (strict 1-to-1 bijection)."""
    n = len(C)
    u = [0.0] * (n + 1)
    v = [0.0] * (n + 1)
    p = [0] * (n + 1)
    way = [0] * (n + 1)
    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = [float("inf")] * (n + 1)
        used = [False] * (n + 1)
        while True:
            used[j0] = True
            i0 = p[j0]
            delta = float("inf")
            j1 = 0
            for j in range(1, n + 1):
                if not used[j]:
                    cur = C[i0 - 1][j - 1] - u[i0] - v[j]
                    if cur < minv[j]:
                        minv[j] = cur
                        way[j] = j0
                    if minv[j] < delta:
                        delta = minv[j]
                        j1 = j
            for j in range(n + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while True:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            if j0 == 0:
                break
    perm = [0] * n
    for j in range(1, n + 1):
        perm[p[j] - 1] = j - 1
    cost = sum(C[i][perm[i]] for i in range(n))
    return perm, cost


def tvd(a, b):
    return 0.5 * sum(abs(x - y) for x, y in zip(a, b))


def load_raw_Q(fam_path, q_path):
    iids = [l.split()[1] for l in open(fam_path)]
    Q = [[float(x) for x in l.split()] for l in open(q_path)]
    return dict(zip(iids, Q))


def count_called(bfile, anchor_ids):
    """Fast zero-dependency count of called (non-missing) sites per downsampled test genome."""
    fam = [l.split()[1] for l in open(f"{bfile}.fam")]
    n = len(fam)
    bps = (n + 3) // 4
    bed = open(f"{bfile}.bed", "rb").read()
    luts = [bytes(1 if ((b >> (s * 2)) & 3) != 1 else 0 for b in range(256)) for s in range(4)]
    cnts = {}
    for i, iid in enumerate(fam):
        if iid not in anchor_ids:
            base = iid.split("_c")[0]
            col = bed[3 + (i // 4)::bps]
            cnts[base] = col.translate(luts[i % 4]).count(1)
    return cnts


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
    assert n_sel == len(keep_set), f"Matched {n_sel}/{len(keep_set)} samples in {aadr_prefix}.ind"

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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["k9", "k4", "eas"], required=True)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))
    sl = os.path.normpath(os.path.join(script_dir, "..", "sample_lists"))
    thin_bin = os.environ.get("THIN_BIN", os.path.normpath(os.path.join(script_dir, "..", "thin_tool", "target", "release", "thin")))

    ho = os.environ.get("AADR_HO_BFILE", os.environ.get("HO_BFILE"))
    assert ho, "Set AADR_HO_BFILE in config.env"
    p2 = os.environ["PLINK2_BIN"]
    ldprio = os.environ["LDPRIO_BIN"]
    admix = os.environ["ADMIXTURE_BIN"]
    threads = int(os.environ.get("THREADS", "8"))

    if args.mode == "k9":
        K, seed_base = 9, 300
        anc_tsv = os.path.join(sl, "anchors_k9_unsup.tsv")
        tst_tsv = os.path.join(sl, "test_k9_unsup.tsv")
        out_name = "admixture_unsup_global_k9_40k_selfref.tsv"
    elif args.mode == "k4":
        K, seed_base = 4, 200
        anc_tsv = os.path.join(sl, "admixture_k4_anchors.tsv")
        tst_tsv = os.path.join(sl, "admixture_k4_test.tsv")
        out_name = "admixture_unsup_reg_weur_40k_selfref.tsv"
    else:
        K, seed_base = 3, 500
        anc_tsv = os.path.join(sl, "eas_k3_anchors.tsv")
        tst_tsv = os.path.join(sl, "eas_k3_test.tsv")
        out_name = "admixture_unsup_eas_k3_40k_selfref.tsv"

    d = os.path.join(os.environ.get("WORKDIR", "/tmp/ldprio_paper_benchmarks"), f"07_admixture_unsup_{args.mode}_40k")
    runs = os.path.join(d, "runs_unsup")
    os.makedirs(runs, exist_ok=True)

    anchors = [l.strip().split("\t") for l in list(open(anc_tsv))[1:]]
    tests = [l.strip().split("\t") for l in list(open(tst_tsv))[1:]]
    anchor_ids = {r[1] for r in anchors}
    test_ids = {r[1] for r in tests}
    pop_map = {r[1]: r[2] for r in tests}

    # Build input genotypes: k9 and k4 use AADR v54.1 HO directly; eas ALWAYS builds
    # from AADR v66.2M (TGENO) restricted to autosomal Human Origins SNP IDs from
    # AADR_HO_BFILE.bim (since 1000G EAS samples in v54.1 HO miss ~27% of sites).
    if args.mode == "eas":
        m2 = os.environ.get("AADR2M_PREFIX")
        assert m2, "Set AADR2M_PREFIX in config.env for --mode eas (v66.2M genotypes at HO sites)."
        extract_tgeno(m2, anchor_ids | test_ids, f"{d}/raw_2m")
        with open(f"{d}/raw_2m.fam") as fin, open(f"{d}/anchors.keep", "w") as fa, open(f"{d}/test.keep", "w") as ft, open(f"{d}/all.keep", "w") as fall:
            for l in fin:
                p = l.split()
                if p[1] in anchor_ids:
                    fa.write(f"{p[0]}\t{p[1]}\n")
                    fall.write(f"{p[0]}\t{p[1]}\n")
                elif p[1] in test_ids:
                    ft.write(f"{p[0]}\t{p[1]}\n")
                    fall.write(f"{p[0]}\t{p[1]}\n")
        with open(f"{ho}.bim") as fin, open(f"{d}/ho_sites.snplist", "w") as fout:
            for l in fin:
                fout.write(l.split()[1] + "\n")
        run_q([p2, "--bfile", f"{d}/raw_2m", "--keep", f"{d}/all.keep", "--autosome",
               "--extract", f"{d}/ho_sites.snplist", "--make-bed", "--out", f"{d}/ho_sub", "--threads", str(threads)])
    else:
        with open(f"{ho}.fam") as fin, open(f"{d}/anchors.keep", "w") as fa, open(f"{d}/test.keep", "w") as ft, open(f"{d}/all.keep", "w") as fall:
            for l in fin:
                p = l.split()
                if p[1] in anchor_ids:
                    fa.write(f"{p[0]}\t{p[1]}\n")
                    fall.write(f"{p[0]}\t{p[1]}\n")
                elif p[1] in test_ids:
                    ft.write(f"{p[0]}\t{p[1]}\n")
                    fall.write(f"{p[0]}\t{p[1]}\n")
        run_q([p2, "--bfile", ho, "--keep", f"{d}/all.keep", "--autosome", "--make-bed", "--out", f"{d}/ho_sub", "--threads", str(threads)])

    for r in range(4):
        with open(f"{d}/rep{r+1}_tiers.tsv", "w") as f:
            f.write("fid\tiid\tpop\ttarget_snps\n")
            for row in tests:
                fid, iid, pop, k = row[0], row[1], row[2], int(row[-1])
                f.write(f"{fid}\t{iid}\t{pop}\t{TIERS[(k + r) % 4]}\n")
    run_q([p2, "--bfile", f"{d}/ho_sub", "--keep", f"{d}/anchors.keep", "--maf", "0.01", "--geno", "0.05",
           "--write-snplist", "--out", f"{d}/qc", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/ho_sub", "--keep", f"{d}/anchors.keep", "--extract", f"{d}/qc.snplist",
           "--make-bed", "--out", f"{d}/anchors_qc", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/ho_sub", "--keep", f"{d}/test.keep", "--make-bed", "--out", f"{d}/test_raw593k", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/ho_sub", "--keep", f"{d}/test.keep", "--extract", f"{d}/qc.snplist",
           "--make-bed", "--out", f"{d}/test_full_dip_qc", "--threads", str(threads)])

    with open(f"{d}/test_full_dip_qc.bed", "rb") as f:
        bed = bytearray(f.read())
    fam = open(f"{d}/test_full_dip_qc.fam").readlines()
    bim = open(f"{d}/test_full_dip_qc.bim").read()
    n, m = len(fam), bim.count("\n")
    bps = (n + 3) // 4
    rng_ph = random.Random(777)
    for j in range(m):
        base = 3 + j * bps
        for s in range(n):
            bidx, shift = base + (s // 4), (s % 4) * 2
            if ((bed[bidx] >> shift) & 3) == 2:
                ng = 0 if (rng_ph.getrandbits(1) == 0) else 3
                bed[bidx] = (bed[bidx] & ~(3 << shift)) | (ng << shift)
    open(f"{d}/test_full_ph_qc.bed", "wb").write(bed)
    open(f"{d}/test_full_ph_qc.bim", "w").write(bim)
    open(f"{d}/test_full_ph_qc.fam", "w").writelines(fam)

    # 2. Plain PLINK + 4 rotated replicates x 3 pruning arms
    run_q([p2, "--bfile", f"{d}/anchors_qc", "--indep-pairwise", "200", "25", "0.4",
           "--out", f"{d}/arm_plink2", "--threads", str(threads)])
    p2_snps = f"{d}/arm_plink2.prune.in"
    run_q([p2, "--bfile", f"{d}/anchors_qc", "--extract", p2_snps, "--make-bed", "--out", f"{d}/anc_plink2", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/test_full_dip_qc", "--extract", p2_snps, "--make-bed", "--out", f"{d}/dip_plink2", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/test_full_ph_qc", "--extract", p2_snps, "--make-bed", "--out", f"{d}/ph_plink2", "--threads", str(threads)])

    for r in range(1, 5):
        thin_p = f"{d}/thin_r{r}"
        run_q([thin_bin, f"{d}/test_raw593k", thin_p, str(seed_base + r), "5000,10000,20000,40000", "1"])
        keep_lines = []
        with open(f"{d}/rep{r}_tiers.tsv") as f:
            next(f)
            for line in f:
                _, iid, _, tgt = line.strip().split("\t")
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
            pmerge(p2, f"{d}/anchors_qc", test_qc, f"{d}/admix_{arm}_r{r}", threads, extra=["--extract", sp])
            if arm != "plink2":
                run_q([p2, "--bfile", f"{d}/anchors_qc", "--extract", sp, "--make-bed", "--out", f"{d}/anc_{arm}_r{r}", "--threads", str(threads)])
                run_q([p2, "--bfile", f"{d}/test_full_dip_qc", "--extract", sp, "--make-bed", "--out", f"{d}/dip_{arm}_r{r}", "--threads", str(threads)])

    # 3. Unsupervised ADMIXTURE on anchors + self-referenced -P projections
    # For --mode eas, match the archived paper seeds (400 for reference, 400+r per replicate);
    # for k9 and k4, use args.seed (default 42) throughout.
    ref_seed = 400 if args.mode == "eas" else args.seed
    rep_seed = (lambda r: 400 + r) if args.mode == "eas" else (lambda r: args.seed)

    w_unsup = max(1, min(2, threads // 2))
    t_unsup = max(1, threads // w_unsup)
    unsup_jobs = [(f"{d}/anc_plink2", ref_seed)] + [
        (f"{d}/anc_{arm}_r{r}", rep_seed(r)) for r in range(1, 5) for arm in ("p2_all", "ldprio")
    ]
    with ThreadPoolExecutor(max_workers=w_unsup) as ex:
        list(ex.map(lambda job: run_q([admix, f"{job[0]}.bed", str(K), f"-j{t_unsup}", "-s", str(job[1])], cwd=runs), unsup_jobs))

    p_base = os.path.join(runs, f"anc_plink2.{K}.P")
    proj_jobs = [(f"{d}/dip_plink2", p_base, ref_seed), (f"{d}/ph_plink2", p_base, ref_seed)]
    for r in range(1, 5):
        proj_jobs.append((f"{d}/admix_plink2_r{r}", p_base, rep_seed(r)))
        for arm in ("p2_all", "ldprio"):
            p_arm = os.path.join(runs, f"anc_{arm}_r{r}.{K}.P")
            proj_jobs.append((f"{d}/admix_{arm}_r{r}", p_arm, rep_seed(r)))
            proj_jobs.append((f"{d}/dip_{arm}_r{r}", p_arm, args.seed))

    def run_proj(job):
        bfile, p_src, seed = job
        stem = os.path.basename(bfile)
        shutil.copyfile(p_src, os.path.join(runs, f"{stem}.{K}.P.in"))
        run_q([admix, "-P", f"{bfile}.bed", str(K), "-j2", "-s", str(seed)], cwd=runs)

    with ThreadPoolExecutor(max_workers=max(1, threads // 2)) as ex:
        list(ex.map(run_proj, proj_jobs))

    # 4. Anchor stability check (Hungarian) + self-referenced per-genome TVD table
    q_anc_base = load_raw_Q(f"{d}/anc_plink2.fam", os.path.join(runs, f"anc_plink2.{K}.Q"))

    def anchor_shift(q_arm):
        ids = sorted(q_anc_base)
        C = [[sum(abs(q_anc_base[i][cb] - q_arm[i][ca]) for i in ids) for ca in range(K)] for cb in range(K)]
        _, cost = hungarian_min(C)
        return (0.5 * cost / len(ids)) * 100

    q_full_pl = load_raw_Q(f"{d}/dip_plink2.fam", os.path.join(runs, f"dip_plink2.{K}.Q"))
    q_ph_pl = load_raw_Q(f"{d}/ph_plink2.fam", os.path.join(runs, f"ph_plink2.{K}.Q"))
    print(f"Unthinned pseudo-haploid floor: {mean(tvd(q_ph_pl[i], q_full_pl[i]) for i in q_full_pl)*100:.2f}%")

    shifts = []
    out_tsv = os.path.join(d, out_name)
    with open(out_tsv, "w") as fout:
        fout.write("rep\tarm\ttier\tiid\tpop\tkept_snps\ttvd\n")
        for r in range(1, 5):
            tier_map = {}
            with open(f"{d}/rep{r}_tiers.tsv") as f:
                next(f)
                for line in f:
                    _, iid, _, tgt = line.strip().split("\t")
                    tier_map[iid] = int(tgt)
            for arm in ARMS:
                if arm == "plink2":
                    q_ref = q_full_pl
                else:
                    q_a = load_raw_Q(f"{d}/anc_{arm}_r{r}.fam", os.path.join(runs, f"anc_{arm}_r{r}.{K}.Q"))
                    shifts.append(anchor_shift(q_a))
                    q_ref = load_raw_Q(f"{d}/dip_{arm}_r{r}.fam", os.path.join(runs, f"dip_{arm}_r{r}.{K}.Q"))
                q_all = load_raw_Q(f"{d}/admix_{arm}_r{r}.fam", os.path.join(runs, f"admix_{arm}_r{r}.{K}.Q"))
                q_t = {i.split("_c")[0]: v for i, v in q_all.items() if i not in anchor_ids}
                cnts = count_called(f"{d}/admix_{arm}_r{r}", anchor_ids)
                for iid in sorted(q_t):
                    fout.write(f"{r}\t{arm}\t{tier_map[iid]}\t{iid}\t{pop_map[iid]}\t{cnts[iid]}\t{tvd(q_t[iid], q_ref[iid]):.6f}\n")
    print(f"Mean anchor shift across arms: {mean(shifts):.2f}% TVD (max {max(shifts):.2f}%)")
    print(f"Wrote {out_tsv}")


if __name__ == "__main__":
    main()
