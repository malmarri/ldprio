#!/usr/bin/env python3
"""Benchmark (v): Downstream ADMIXTURE projection (-P) validation on modern diploid (.DG) HGDP
genomes (Human Origins autosomal panel, AADR v54.1).

Supports both paper benchmarks:
  --mode k7 : Global K = 7 (128 anchors, 24 admixed test genomes; Figure 2A-B, Table S7)
  --mode k4 : Regional West Eurasian K = 4 (90 anchors, 20 admixed test genomes; Figure 2C-D, Table S8)

Requires config.env to be sourced (AADR_HO_BFILE, LDPRIO_BIN, PLINK2_BIN, THIN_BIN, ADMIXTURE_BIN, WORKDIR).
"""
import argparse
import math
import os
import random
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from statistics import mean, median

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SAMPLE_DIR = os.path.join(SCRIPT_DIR, "..", "sample_lists")
TIERS = [5000, 15000, 30000, 60000]
ARMS = ["plink2", "p2_all", "ldprio"]

MODES = {
    "k7": {
        "K": 7,
        "labels": ["EUR", "ME", "SAS", "AFR", "EAS", "OCE", "AMR"],
        "anchors_tsv": os.path.join(SAMPLE_DIR, "admixture_k7_anchors.tsv"),
        "test_tsv": os.path.join(SAMPLE_DIR, "admixture_k7_test.tsv"),
        "seed_base": 100,
    },
    "k4": {
        "K": 4,
        "labels": ["SARD", "RUS", "BEDB", "BRAH"],
        "anchors_tsv": os.path.join(SAMPLE_DIR, "admixture_k4_anchors.tsv"),
        "test_tsv": os.path.join(SAMPLE_DIR, "admixture_k4_test.tsv"),
        "seed_base": 200,
    },
}

def run_q(cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

def pmerge(p2, b1, b2, out, threads, extra=None):
    cmd = [p2, "--bfile", b1, "--pmerge", f"{b2}.bed", f"{b2}.bim", f"{b2}.fam",
           "--make-bed", "--out", out, "--threads", str(threads)]
    if extra:
        cmd.extend(extra)
    run_q(cmd)

def tvd(a, b):
    return 0.5 * sum(abs(x - y) for x, y in zip(a, b))

def max_err(a, b):
    return max(abs(x - y) for x, y in zip(a, b))

def wilcoxon_two_sided(x, y):
    diffs = [a - b for a, b in zip(x, y) if abs(a - b) > 1e-12]
    n = len(diffs)
    if n == 0:
        return 1.0
    abs_d = sorted((abs(d), i) for i, d in enumerate(diffs))
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(abs_d[j + 1][0] - abs_d[i][0]) < 1e-12:
            j += 1
        avg_r = 0.5 * (i + 1 + j + 1)
        for k in range(i, j + 1):
            ranks[abs_d[k][1]] = avg_r
        i = j + 1
    w_min = min(sum(ranks[k] for k in range(n) if diffs[k] > 0),
                sum(ranks[k] for k in range(n) if diffs[k] < 0))
    if n <= 20:
        r2 = [int(round(r * 2)) for r in ranks]
        dp = {0: 1}
        for rv in r2:
            ndp = dict(dp)
            for s, cnt in dp.items():
                ndp[s + rv] = ndp.get(s + rv, 0) + cnt
            dp = ndp
        tail = sum(cnt for s, cnt in dp.items() if s <= int(round(w_min * 2)))
        return min(1.0, 2.0 * tail / (1 << n))
    mu = n * (n + 1) / 4.0
    sigma = math.sqrt(n * (n + 1) * (2 * n + 1) / 24.0)
    z = max(0.0, abs(w_min - mu) - 0.5) / sigma
    return math.erfc(z / math.sqrt(2.0))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["k7", "k4"], required=True)
    args = ap.parse_args()

    cfg = MODES[args.mode]
    K = cfg["K"]
    labels = cfg["labels"]
    ho = os.environ["AADR_HO_BFILE"]
    p2 = os.environ.get("PLINK2_BIN", "plink2")
    ldprio = os.environ["LDPRIO_BIN"]
    thin = os.environ["THIN_BIN"]
    admix = os.environ.get("ADMIXTURE_BIN", "admixture")
    threads = int(os.environ.get("THREADS", "8"))
    d = os.path.join(os.environ.get("WORKDIR", "/tmp/ldprio_paper_benchmarks"), f"05_admixture_{args.mode}")
    runs = os.path.join(d, "runs")
    os.makedirs(runs, exist_ok=True)

    anchors = [l.strip().split("\t") for l in list(open(cfg["anchors_tsv"]))[1:]]
    tests = [l.strip().split("\t") for l in list(open(cfg["test_tsv"]))[1:]]
    anchor_label = {r[1]: r[3] for r in anchors}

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
                fid, iid, pop, _, k = row[0], row[1], row[2], int(row[3]), int(row[4])
                f.write(f"{fid}\t{iid}\t{pop}\t{TIERS[(k + r) % 4]}\n")

    def write_pop(bfile):
        with open(f"{bfile}.fam") as f, open(f"{bfile}.pop", "w") as po:
            for line in f:
                po.write(anchor_label[line.split()[1]] + "\n")

    # 1. Extract, QC on anchors, build full diploid & full pseudo-haploid sanity check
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

    # 2. Plain PLINK 2 + 4 rotated replicates x 3 pruning arms
    run_q([p2, "--bfile", f"{d}/anchors_qc", "--indep-pairwise", "200", "25", "0.4", "--out", f"{d}/arm_plink2", "--threads", str(threads)])
    p2_snps = f"{d}/arm_plink2.prune.in"
    run_q([p2, "--bfile", f"{d}/anchors_qc", "--extract", p2_snps, "--make-bed", "--out", f"{d}/anc_plink2", "--threads", str(threads)])
    write_pop(f"{d}/anc_plink2")
    run_q([p2, "--bfile", f"{d}/test_full_dip_qc", "--extract", p2_snps, "--make-bed", "--out", f"{d}/dip_plink2", "--threads", str(threads)])
    run_q([p2, "--bfile", f"{d}/test_full_ph_qc", "--extract", p2_snps, "--make-bed", "--out", f"{d}/ph_plink2", "--threads", str(threads)])

    for r in range(1, 5):
        thin_p = f"{d}/thin_r{r}"
        run_q([thin, f"{d}/test_raw593k", thin_p, str(cfg["seed_base"] + r), "5000,15000,30000,60000", "1"])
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
        arms = {"plink2": p2_snps, "p2_all": f"{d}/arm_p2_all_r{r}.prune.in", "ldprio": f"{d}/arm_ldprio_r{r}.snplist"}
        for arm, sp in arms.items():
            pmerge(p2, f"{d}/anchors_qc", test_qc, f"{d}/admix_{arm}_r{r}", threads, extra=["--extract", sp])
            if arm != "plink2":
                run_q([p2, "--bfile", f"{d}/anchors_qc", "--extract", sp, "--make-bed", "--out", f"{d}/anc_{arm}_r{r}", "--threads", str(threads)])
                write_pop(f"{d}/anc_{arm}_r{r}")

    # 3. Run ADMIXTURE --supervised on anchors + -P projection on test genomes
    with open(f"{runs}/anc_plink2.log", "w") as lf:
        subprocess.run([admix, "--supervised", f"-j{threads}", "-s", "42", f"{d}/anc_plink2.bed", str(K)], cwd=runs, stdout=lf, stderr=subprocess.STDOUT, check=True)
    for name in ("dip_plink2", "ph_plink2"):
        shutil.copyfile(f"{runs}/anc_plink2.{K}.P", f"{runs}/{name}.{K}.P.in")
        with open(f"{runs}/{name}.log", "w") as lf:
            subprocess.run([admix, "-P", f"-j{threads}", "-s", "42", f"{d}/{name}.bed", str(K)], cwd=runs, stdout=lf, stderr=subprocess.STDOUT, check=True)

    j_per = max(1, threads // 2)
    def run_job(arm, r):
        tag = f"{arm}_r{r}"
        if arm == "plink2":
            p_src = f"{runs}/anc_plink2.{K}.P"
        else:
            with open(f"{runs}/anc_{tag}.log", "w") as lf:
                subprocess.run([admix, "--supervised", f"-j{j_per}", "-s", "42", f"{d}/anc_{tag}.bed", str(K)], cwd=runs, stdout=lf, stderr=subprocess.STDOUT, check=True)
            p_src = f"{runs}/anc_{tag}.{K}.P"
        shutil.copyfile(p_src, f"{runs}/admix_{tag}.{K}.P.in")
        with open(f"{runs}/admix_{tag}.log", "w") as lf:
            subprocess.run([admix, "-P", f"-j{j_per}", "-s", "42", f"{d}/admix_{tag}.bed", str(K)], cwd=runs, stdout=lf, stderr=subprocess.STDOUT, check=True)

    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_job, arm, r) for r in range(1, 5) for arm in ARMS]
        for fut in as_completed(futs):
            fut.result()

    # 4. Evaluate TVD and write summary TSV
    def get_order(anc_fam, anc_q):
        iids = [l.split()[1] for l in open(anc_fam)]
        Q = [[float(x) for x in l.split()] for l in open(anc_q)]
        return [max(range(K), key=lambda c: sum(Q[i][c] for i, iid in enumerate(iids) if anchor_label[iid] == lab)) for lab in labels]

    def load_q(fam_path, q_path, order):
        iids = [l.split()[1] for l in open(fam_path)]
        Q = [[float(x) for x in l.split()] for l in open(q_path)]
        return {iid.split("_c")[0]: [Q[i][c] for c in order] for i, iid in enumerate(iids) if iid not in anchor_label}

    def count_called(bfile):
        fam_ids = [l.split()[1] for l in open(f"{bfile}.fam")]
        n_s, m_s = len(fam_ids), sum(1 for _ in open(f"{bfile}.bim"))
        bps_s = (n_s + 3) // 4
        bdata = open(f"{bfile}.bed", "rb").read()
        t_idx = [(i, iid.split("_c")[0]) for i, iid in enumerate(fam_ids) if iid not in anchor_label]
        cnts = {base: 0 for _, base in t_idx}
        for j in range(m_s):
            off = 3 + j * bps_s
            for i, base in t_idx:
                if ((bdata[off + (i // 4)] >> ((i % 4) * 2)) & 3) != 1:
                    cnts[base] += 1
        return cnts

    ord_p2 = get_order(f"{d}/anc_plink2.fam", f"{runs}/anc_plink2.{K}.Q")
    q_full = load_q(f"{d}/dip_plink2.fam", f"{runs}/dip_plink2.{K}.Q", ord_p2)
    q_ph = load_q(f"{d}/ph_plink2.fam", f"{runs}/ph_plink2.{K}.Q", ord_p2)
    print(f"Unthinned pseudo-haploid floor (K={K}): mean TVD = {mean(tvd(q_full[i], q_ph[i])*100 for i in q_full):.2f}%")

    out_tsv = os.path.join(d, f"admixture_{args.mode}_summary.tsv")
    records = {arm: {t: [] for t in TIERS} for arm in ARMS}
    with open(out_tsv, "w") as out:
        out.write("rep\tarm\ttier\tiid\tpop\tkept_snps\ttvd\tmax_err\n")
        for r in range(1, 5):
            tiers_r, pop_r = {}, {}
            with open(f"{d}/rep{r}_tiers.tsv") as f:
                next(f)
                for line in f:
                    _, iid, pop, tgt = line.strip().split("\t")
                    tiers_r[iid], pop_r[iid] = int(tgt), pop
            for arm in ARMS:
                tag = f"{arm}_r{r}"
                order = ord_p2 if arm == "plink2" else get_order(f"{d}/anc_{tag}.fam", f"{runs}/anc_{tag}.{K}.Q")
                q_arm = load_q(f"{d}/admix_{tag}.fam", f"{runs}/admix_{tag}.{K}.Q", order)
                snps_arm = count_called(f"{d}/admix_{tag}")
                for iid in sorted(tiers_r):
                    t = tiers_r[iid]
                    e_tvd, e_max = tvd(q_arm[iid], q_full[iid]), max_err(q_arm[iid], q_full[iid])
                    records[arm][t].append((iid, snps_arm[iid], e_tvd))
                    out.write(f"{r}\t{arm}\t{t}\t{iid}\t{pop_r[iid]}\t{snps_arm[iid]}\t{e_tvd:.6f}\t{e_max:.6f}\n")

    for t in TIERS:
        lp = [x[2] for x in records["ldprio"][t]]
        p2v = [x[2] for x in records["plink2"][t]]
        prv = [x[2] for x in records["p2_all"][t]]
        print(f"Tier {t//1000:2d}k: PLINK={mean(p2v)*100:5.2f}%, Pref={mean(prv)*100:5.2f}%, ldprio={mean(lp)*100:5.2f}% "
              f"(p vs PLINK={wilcoxon_two_sided(lp, p2v):.4g}, vs Pref={wilcoxon_two_sided(lp, prv):.4g})")
    print(f"Wrote {out_tsv}")

if __name__ == "__main__":
    main()
