#!/usr/bin/env python3
"""Benchmark (v): Unsupervised ADMIXTURE + -P projection validation (Figure 2, Tables S7-S8).

Reproduces both:
  --mode k9 : Global + Fine Eurasian K=9 (172 anchors across 9 pops, 32 admixed test genomes, 486,182 QC SNPs)
  --mode k4 : Regional Western Eurasian K=4 (90 anchors across 4 pops, 20 admixed test genomes, 442,023 QC SNPs)

Uses exact O(K^3) Hungarian algorithm for 1-to-1 cluster alignment across pruning arms.
Reads paths from config.env (HO_BFILE, PLINK2_BIN, LDPRIO_BIN, ADMIXTURE_BIN, WORKDIR, THREADS).
"""
import argparse
import os
import random
import shutil
import subprocess
from statistics import mean

TIERS = [5000, 15000, 30000, 60000]
ARMS = ["plink2", "p2_all", "ldprio"]


def run_q(cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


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
    fam = [l.split()[1] for l in open(f"{bfile}.fam")]
    n, m = len(fam), sum(1 for _ in open(f"{bfile}.bim"))
    bps = (n + 3) // 4
    bed = open(f"{bfile}.bed", "rb").read()
    t_idx = [(i, iid.split("_c")[0]) for i, iid in enumerate(fam) if iid not in anchor_ids]
    cnts = {base: 0 for _, base in t_idx}
    for j in range(m):
        off = 3 + j * bps
        for i, base in t_idx:
            if ((bed[off + (i // 4)] >> ((i % 4) * 2)) & 3) != 1:
                cnts[base] += 1
    return cnts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["k9", "k4"], required=True)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))
    sl = os.path.normpath(os.path.join(script_dir, "..", "sample_lists"))
    thin_bin = os.path.normpath(os.path.join(script_dir, "..", "thin_tool", "target", "release", "thin"))

    ho = os.environ["HO_BFILE"]
    p2 = os.environ["PLINK2_BIN"]
    ldprio = os.environ["LDPRIO_BIN"]
    admix = os.environ["ADMIXTURE_BIN"]
    threads = int(os.environ.get("THREADS", "8"))

    if args.mode == "k9":
        K = 9
        seed_base = 300
        anc_tsv = os.path.join(sl, "anchors_k9_unsup.tsv")
        tst_tsv = os.path.join(sl, "test_k9_unsup.tsv")
    else:
        K = 4
        seed_base = 200
        anc_tsv = os.path.join(sl, "admixture_k4_anchors.tsv")
        tst_tsv = os.path.join(sl, "admixture_k4_test.tsv")

    d = os.path.join(os.environ.get("WORKDIR", "/tmp/ldprio_paper_benchmarks"), f"07_admixture_unsup_{args.mode}")
    runs = os.path.join(d, "runs_unsup")
    os.makedirs(runs, exist_ok=True)

    anchors = [l.strip().split("\t") for l in list(open(anc_tsv))[1:]]
    tests = [l.strip().split("\t") for l in list(open(tst_tsv))[1:]]
    anchor_ids = {r[1] for r in anchors}
    pop_map = {r[1]: r[2] for r in tests}

    with open(f"{d}/anchors.keep", "w") as f:
        for r in anchors: f.write(f"{r[0]}\t{r[1]}\n")
    with open(f"{d}/test.keep", "w") as f:
        for r in tests: f.write(f"{r[0]}\t{r[1]}\n")
    with open(f"{d}/all.keep", "w") as f:
        for r in anchors: f.write(f"{r[0]}\t{r[1]}\n")
        for r in tests: f.write(f"{r[0]}\t{r[1]}\n")

    for r in range(4):
        with open(f"{d}/rep{r+1}_tiers.tsv", "w") as f:
            f.write("fid\tiid\tpop\ttarget_snps\n")
            for row in tests:
                fid, iid, pop, k = row[0], row[1], row[2], int(row[-1])
                f.write(f"{fid}\t{iid}\t{pop}\t{TIERS[(k + r) % 4]}\n")

    # 1. Extract, QC on anchors, build full diploid & pseudo-haploid baselines
    run_q([p2, "--bfile", ho, "--keep", f"{d}/all.keep", "--autosome", "--make-bed", "--out", f"{d}/ho_sub", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/ho_sub", "--keep", f"{d}/anchors.keep", "--maf", "0.01", "--geno", "0.05",
           "--write-snplist", "--out", f"{d}/qc", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/ho_sub", "--keep", f"{d}/anchors.keep", "--extract", f"{d}/qc.snplist",
           "--make-bed", "--out", f"{d}/anchors_qc", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/ho_sub", "--keep", f"{d}/test.keep", "--make-bed", "--out", f"{d}/test_raw593k", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/ho_sub", "--keep", f"{d}/test.keep", "--extract", f"{d}/qc.snplist",
           "--make-bed", "--out", f"{d}/test_full_dip_qc", "--threads", str(threads)])

    with open(f"{d}/test_full_dip_qc.bed", "rb") as f: bed = bytearray(f.read())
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
        run_q([thin_bin, f"{d}/test_raw593k", thin_p, str(seed_base + r), "5000,15000,30000,60000", "1"])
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

    # 3. Unsupervised ADMIXTURE on anchors + -P projection on test genomes
    def run_admix_unsup(bfile):
        subprocess.run([admix, f"{bfile}.bed", str(K), f"-j{threads}", f"-s", str(args.seed)],
                       cwd=runs, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    def run_admix_proj(bfile, p_src):
        stem = os.path.basename(bfile)
        shutil.copyfile(p_src, os.path.join(runs, f"{stem}.{K}.P.in"))
        subprocess.run([admix, "-P", f"{bfile}.bed", str(K), f"-j{threads}", f"-s", str(args.seed)],
                       cwd=runs, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    run_admix_unsup(f"{d}/anc_plink2")
    p_base = os.path.join(runs, f"anc_plink2.{K}.P")
    run_admix_proj(f"{d}/dip_plink2", p_base)
    run_admix_proj(f"{d}/ph_plink2", p_base)

    for r in range(1, 5):
        run_admix_proj(f"{d}/admix_plink2_r{r}", p_base)
        for arm in ("p2_all", "ldprio"):
            run_admix_unsup(f"{d}/anc_{arm}_r{r}")
            run_admix_proj(f"{d}/admix_{arm}_r{r}", os.path.join(runs, f"anc_{arm}_r{r}.{K}.P"))

    # 4. Exact Hungarian cluster alignment + per-genome TVD table
    q_anc_base = load_raw_Q(f"{d}/anc_plink2.fam", os.path.join(runs, f"anc_plink2.{K}.Q"))

    def align(q_arm):
        ids = sorted(q_anc_base)
        C = [[sum(abs(q_anc_base[i][cb] - q_arm[i][ca]) for i in ids) for ca in range(K)] for cb in range(K)]
        perm, cost = hungarian_min(C)
        return perm, (0.5 * cost / len(ids)) * 100

    def load_test_Q(fam_path, q_path, perm):
        return {i.split("_c")[0]: [v[c] for c in perm] for i, v in load_raw_Q(fam_path, q_path).items() if i not in anchor_ids}

    id_perm = list(range(K))
    q_full = load_test_Q(f"{d}/dip_plink2.fam", os.path.join(runs, f"dip_plink2.{K}.Q"), id_perm)
    q_ph = load_test_Q(f"{d}/ph_plink2.fam", os.path.join(runs, f"ph_plink2.{K}.Q"), id_perm)
    print(f"Unthinned pseudo-haploid floor: {mean(tvd(q_ph[i], q_full[i]) for i in q_full)*100:.2f}%")

    out_tsv = os.path.join(d, f"admixture_unsup_{args.mode}.tsv")
    with open(out_tsv, "w") as fout:
        if args.mode == "k9":
            fout.write("rep\tarm\ttier\tiid\tpop\tkept_snps\ttvd\tmax_err\n")
        else:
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
                    perm, shift = id_perm, 0.0
                else:
                    q_a = load_raw_Q(f"{d}/anc_{arm}_r{r}.fam", os.path.join(runs, f"anc_{arm}_r{r}.{K}.Q"))
                    perm, shift = align(q_a)
                q_t = load_test_Q(f"{d}/admix_{arm}_r{r}.fam", os.path.join(runs, f"admix_{arm}_r{r}.{K}.Q"), perm)
                cnts = count_called(f"{d}/admix_{arm}_r{r}", anchor_ids)
                for iid in sorted(q_t):
                    t_val = tvd(q_t[iid], q_full[iid])
                    if args.mode == "k9":
                        me = max(abs(x - y) for x, y in zip(q_t[iid], q_full[iid]))
                        fout.write(f"{r}\t{arm}\t{tier_map[iid]}\t{iid}\t{pop_map[iid]}\t{cnts[iid]}\t{t_val:.6f}\t{me:.6f}\n")
                    else:
                        fout.write(f"{r}\t{arm}\t{tier_map[iid]}\t{iid}\t{pop_map[iid]}\t{cnts[iid]}\t{t_val:.6f}\n")
    print(f"Wrote {out_tsv}")


if __name__ == "__main__":
    main()
