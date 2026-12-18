#!/usr/bin/env python3
"""Residual LD left in each pruned panel, and a PLINK 1 Mb physical-window control.

For every pruned panel produced by the earlier benchmarks, counts the SNP pairs still
above r^2 = 0.4 within 1 Mb (plink2 --r2-unphased), computed on the same reference
genomes that the pruning used, and splits them by distance (<= 300 kb, 300 kb - 1 Mb)
and by whether they fall in the MHC (chr6:25-35 Mb, hg19).

Control: PLINK 2 with a 1 Mb physical window (--indep-pairwise 1000kb 1 0.4), which
checks every pair within the distance this script measures over. For each panel it also
reports how many called sites the nominated low-coverage genomes keep.

Datasets (each requires the named script to have been run first, in the same WORKDIR):
  southern_arc            1240k, 73 regional LD references, 91 genomes   (script 01)
  {global,regional,eas,nweur,eas374}     2.14M anchors                   (script 11)
  {global,regional,eas,nweur,eas374}_ho  Human Origins anchors           (script 12)

Arms: plink2 (--indep-pairwise 200 25 0.4), p2_all (PLINK --indep-preferred),
ldprio (--window 200 --r2 0.4), plink_1mb (control). Southern Arc additionally has
plink2_r045 (the r^2 = 0.45 panel-size control of Supplementary Table S3).

Writes summary_data/residual_ld.tsv. Reads paths from config.env (PLINK2_BIN, WORKDIR,
THREADS).
"""
import argparse
import os
import subprocess

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PANELS_2M = ["global", "regional", "eas", "nweur", "eas374"]
COLS = ["dataset", "snp_set", "arm", "n_snps", "pairs_r2_gt_0.4_within_1mb", "pairs_le_300kb",
        "pairs_300kb_1mb", "pairs_in_mhc", "n_nominated", "mean_kept_sites_nominated",
        "mean_kept_sites_nominated_5k"]


def run_q(cmd):
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def residual_pairs(p2, bfile, keep, snplist, out, threads):
    """Pairs with r^2 > 0.4 within 1 Mb among `snplist`, on the samples in `keep`."""
    cmd = [p2, "--bfile", bfile, "--extract", snplist, "--r2-unphased", "--ld-window-kb", "1000",
           "--ld-window", "999999", "--ld-window-r2", "0.4", "--out", out, "--threads", str(threads)]
    if keep:
        cmd[3:3] = ["--keep", keep]
    run_q(cmd)
    tot = near = far = mhc = 0
    with open(f"{out}.vcor") as f:
        next(f)
        for line in f:
            c = line.split()
            tot += 1
            if abs(int(c[4]) - int(c[1])) <= 300000:
                near += 1
            else:
                far += 1
            if c[0] == "6" and 25_000_000 <= int(c[1]) < 35_000_000:
                mhc += 1
    return tot, near, far, mhc


def kept_sites(p2, test_bfile, keep, snplist, out, threads):
    """Mean called sites kept per nominated genome (all, and the 5k tier where present)."""
    cmd = [p2, "--bfile", test_bfile, "--extract", snplist, "--missing", "sample-only",
           "--out", out, "--threads", str(threads)]
    if keep:
        cmd[3:3] = ["--keep", keep]
    run_q(cmd)
    allk, k5 = [], []
    for line in list(open(f"{out}.smiss"))[1:]:
        r = line.split()
        k = int(r[3]) - int(r[2])
        allk.append(k)
        if r[1].endswith("_c5k_r1"):
            k5.append(k)
    mean = lambda x: f"{sum(x) / len(x):.1f}" if x else "NA"
    return len(allk), mean(allk), mean(k5)


def n_lines(p):
    return sum(1 for _ in open(p))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default=os.path.normpath(os.path.join(SCRIPT_DIR, "..", "summary_data", "residual_ld.tsv")))
    args = ap.parse_args()
    p2 = os.environ["PLINK2_BIN"]
    work = os.environ.get("WORKDIR", "/tmp/ldprio_paper_benchmarks")
    threads = int(os.environ.get("THREADS", "8"))
    sl = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "sample_lists"))
    d = os.path.join(work, "13_residual_ld")
    os.makedirs(d, exist_ok=True)

    # Each dataset: (name, snp_set, unpruned bfile, LD-reference keep, arms, nominated test bfile, nominated keep)
    datasets = []
    sa = os.path.join(work, "01_southern_arc_lt5pct")
    if not os.path.exists(f"{sa}/sub_auto.bed"):
        raise SystemExit(f"Missing {sa}/sub_auto.bed: run 01_southern_arc_lt5pct.sh first")
    ld73 = os.path.join(sl, "ld_samples_regional_73.txt")
    run_q([p2, "--bfile", f"{sa}/sub_auto", "--keep", ld73, "--extract", f"{sa}/qc.snplist",
           "--make-bed", "--out", f"{d}/southern_arc_unpruned", "--threads", str(threads)])
    datasets.append(("southern_arc", "1240k", f"{d}/southern_arc_unpruned", None,
                     {"plink2": f"{sa}/plink_plain_r04.prune.in", "plink2_r045": f"{sa}/plink_plain_r045.prune.in",
                      "p2_all": f"{sa}/plink_sa91_r04.prune.in", "ldprio": f"{sa}/ldprio_r40.snplist"},
                     f"{sa}/sub_auto", f"{sa}/sa91.keep"))
    for p in PANELS_2M:
        s11 = os.path.join(work, f"11_loadings_{p}")
        if not os.path.exists(f"{s11}/unpruned.bim"):
            raise SystemExit(f"Missing {s11}: run 11_loadings_by_arm.py --panel {p} first")
        if p in ("nweur", "eas374"):
            test = f"{s11}/test_qc"
        else:
            test = os.path.join(work, f"08_smartpca_2m_{p}_40k", "test_r1_ph_qc")
        datasets.append((p, "2.14M", f"{s11}/unpruned", None,
                         {a: f"{s11}/{a}.bim" for a in ("plink2", "p2_all", "ldprio")}, test, None))
    for p in PANELS_2M:
        s12 = os.path.join(work, f"12_loadings_ho_{p}")
        if not os.path.exists(f"{s12}/unpruned.bim"):
            raise SystemExit(f"Missing {s12}: run 12_loadings_by_arm_ho.py --panel {p} first")
        datasets.append((f"{p}_ho", "HO", f"{s12}/unpruned", None,
                         {a: f"{s12}/{a}.bim" for a in ("plink2", "p2_all", "ldprio")}, f"{s12}/test_qc", None))

    rows = []
    for name, snp_set, unpruned, ref_keep, arms, test, test_keep in datasets:
        # The pruned panels' .bim files list the SNP IDs in column 2; turn them into plain lists
        lists = {}
        for arm, path in arms.items():
            if path.endswith(".bim"):
                lst = f"{d}/{name}_{arm}.snplist"
                with open(path) as fin, open(lst, "w") as fout:
                    for l in fin:
                        fout.write(l.split()[1] + "\n")
                path = lst
            lists[arm] = path
        # Control: PLINK 2 with a 1 Mb physical window on the same unpruned panel
        run_q([p2, "--bfile", unpruned, "--indep-pairwise", "1000kb", "1", "0.4",
               "--out", f"{d}/{name}_plink_1mb", "--threads", str(threads)])
        lists["plink_1mb"] = f"{d}/{name}_plink_1mb.prune.in"

        for arm, lst in lists.items():
            tot, near, far, mhc = residual_pairs(p2, unpruned, ref_keep, lst, f"{d}/{name}_{arm}_r2", threads)
            n_nom, k_all, k_5 = kept_sites(p2, test, test_keep, lst, f"{d}/{name}_{arm}_kept", threads)
            rows.append([name, snp_set, arm, n_lines(lst), tot, near, far, mhc, n_nom, k_all, k_5])
            print("\t".join(map(str, rows[-1])), flush=True)

    with open(args.out, "w") as f:
        f.write("\t".join(COLS) + "\n")
        for r in rows:
            f.write("\t".join(map(str, r)) + "\n")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
