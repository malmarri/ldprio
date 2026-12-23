#!/usr/bin/env python3
"""Human Origins counterpart of 11_loadings_by_arm.py: PC1-PC4 SNP loadings before and
after LD pruning for every pruning arm (PLINK 2, PLINK 2 --indep-preferred, ldprio),
with every panel restricted to the AADR v54.1 Human Origins (HO) SNP set.

Panels (same genomes as script 11):
  --panel global   : 172 Global anchors + 32 test genomes   (script 08 --mode global work dir)
  --panel regional : 90 Regional anchors + 20 test genomes  (script 08 --mode regional)
  --panel eas      : 120 East Asia anchors + 24 test genomes (script 08 --mode eas)
  --panel nweur    : script 10 NW Europe cohort; same 16 held-out genomes as script 11
  --panel eas374   : script 10 East Asia cohort; same 16 held-out genomes as script 11
  --panel all      : all five, plus a combined summary TSV

Unlike script 11, the pruned panels cannot be reused from script 08, because the test
genomes must be thinned on HO sites. For each panel:
  1. Restrict the 2.14M genotypes to HO SNP IDs (AADR_HO_BFILE.bim), autosomes only.
  2. Anchors: QC (--maf 0.01 --geno 0.05) -> unpruned HO panel.
  3. Test genomes: thin to their tier (5k / 10k / 20k / 40k called HO sites, pseudo-haploid)
     with the thin tool. global/regional/eas use script 08's replicate-1 tier assignment
     (rep1_tiers.tsv); nweur/eas374 use script 11's hold-out (same seeds, same genomes).
  4. Prune the anchors with PLINK 2 (--indep-pairwise 200 25 0.4), PLINK 2
     --indep-preferred, and ldprio (--window 200 --r2 0.4), nominating the thinned genomes.
  5. smartpca on the anchors only, unpruned and per arm, plotted and summarised exactly as
     in script 11 (its plotting code and smartpca settings are imported).

Reads paths from config.env (AADR_HO_BFILE, PLINK2_BIN, LDPRIO_BIN, THIN_BIN, SMARTPCA_BIN,
WORKDIR, THREADS).
"""
import argparse
import importlib.util
import os
import random
import subprocess
from concurrent.futures import ThreadPoolExecutor

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("loadings11", os.path.join(SCRIPT_DIR, "11_loadings_by_arm.py"))
s11 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s11)

TIERS = s11.TIERS
THIN_SEED = {"global": 2301, "regional": 2201, "eas": 2971}
TITLES = {
    "global": "Global HGDP anchors (172; 9 populations), HO sites",
    "regional": "Regional West/South-Central Eurasia anchors (90; 4 populations), HO sites",
    "eas": "Sub-regional East Asia anchors (120; CHB, JPT, CDX), HO sites",
    "nweur": "Northwest Europe (199 anchors after holding out 16), HO sites",
    "eas374": "East Asia (358 anchors after holding out 16), HO sites",
}
run_q = s11.run_q


def build_ho(panel, d, p2, ldprio, thin_bin, ho_bfile, work_root, threads):
    T = ["--threads", str(threads)]
    with open(f"{ho_bfile}.bim") as fin, open(f"{d}/ho_sites.snplist", "w") as fout:
        for l in fin:
            fout.write(l.split()[1] + "\n")

    if panel in ("global", "regional", "eas"):
        src_dir = os.path.join(work_root, f"08_smartpca_2m_{panel}_40k")
        if not os.path.exists(f"{src_dir}/auto_sub.bed"):
            raise SystemExit(f"Missing {src_dir}/auto_sub.bed: run 08_smartpca_validation.py --mode {panel} first")
        src = f"{src_dir}/auto_sub"
        for k in ("anchors.keep", "test.keep"):
            open(f"{d}/{k}", "w").write(open(f"{src_dir}/{k}").read())
        tests = []
        for l in list(open(f"{src_dir}/rep1_tiers.tsv"))[1:]:
            _, iid, pop, tgt = l.strip().split("\t")
            tests.append((pop, iid, int(tgt)))
        thin_seed = THIN_SEED[panel]
    else:
        src = os.path.join(work_root, f"10_loadings_{panel}", "m2_unpruned")
        if not os.path.exists(f"{src}.bed"):
            raise SystemExit(f"Missing {src}.bed: run 10_pca_loadings.py --panel {panel} first")
        seed = s11.HOLDOUT_SEED[panel]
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
        thin_seed = seed + 1
    with open(f"{d}/tests.tsv", "w") as f:
        f.write("pop\tiid\ttier\n")
        for p, i, t in tests:
            f.write(f"{p}\t{i}\t{t}\n")

    run_q([p2, "--bfile", src, "--autosome", "--extract", f"{d}/ho_sites.snplist", "--make-bed", "--out", f"{d}/ho_all"] + T)
    run_q([p2, "--bfile", f"{d}/ho_all", "--keep", f"{d}/anchors.keep", "--maf", "0.01", "--geno", "0.05",
           "--write-snplist", "--out", f"{d}/qc"] + T)
    run_q([p2, "--bfile", f"{d}/ho_all", "--keep", f"{d}/anchors.keep", "--extract", f"{d}/qc.snplist",
           "--make-bed", "--out", f"{d}/unpruned"] + T)
    run_q([p2, "--bfile", f"{d}/ho_all", "--keep", f"{d}/test.keep", "--make-bed", "--out", f"{d}/test_raw"] + T)
    run_q([p2, "--bfile", f"{d}/unpruned", "--indep-pairwise", "200", "25", "0.4", "--out", f"{d}/arm_plink2"] + T)

    run_q([thin_bin, f"{d}/test_raw", f"{d}/thin", str(thin_seed), ",".join(map(str, TIERS)), "1"])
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


def run_panel(panel, env, fig_dir):
    p2, ldprio, thin_bin, smartpca, ho_bfile, work_root, threads = env
    d = os.path.join(work_root, f"12_loadings_ho_{panel}")
    os.makedirs(d, exist_ok=True)
    arms = build_ho(panel, d, p2, ldprio, thin_bin, ho_bfile, work_root, threads)
    unpruned = f"{d}/unpruned"
    jobs = [("unpruned", None)] + [(a, arms[a]) for a in ("plink2", "p2_all", "ldprio")]
    w = max(1, min(4, threads // 3))
    with ThreadPoolExecutor(max_workers=w) as ex:
        list(ex.map(lambda j: s11.run_smartpca_wt(p2, smartpca, d, unpruned, j[0], j[1], max(1, threads // w)), jobs))
    r_script = os.path.join(d, "plot_loadings.R")
    open(r_script, "w").write(s11.PLOT_R)
    out_png = os.path.join(fig_dir, f"loadings_by_arm_ho_{panel}.png")
    out_tsv = os.path.join(d, "loadings_summary.tsv")
    title = f"{TITLES[panel]} — PC1–PC4 SNP loadings by pruning method (100% of SNPs, numoutlieriter: 0)"
    subprocess.run(["Rscript", r_script, d, title, out_png, out_tsv, f"{panel}_ho"], check=True)
    return out_tsv


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--panel", choices=["global", "regional", "eas", "nweur", "eas374", "all"], default="all")
    ap.add_argument("--summary", default=None, help="Write the combined summary TSV here (default: summary_data/)")
    args = ap.parse_args()

    fig_dir = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "figures"))
    env = (os.environ["PLINK2_BIN"], os.environ["LDPRIO_BIN"],
           os.environ.get("THIN_BIN", os.path.normpath(os.path.join(SCRIPT_DIR, "..", "thin_tool", "target", "release", "thin"))),
           os.environ["SMARTPCA_BIN"], os.environ.get("AADR_HO_BFILE", os.environ.get("HO_BFILE")),
           os.environ.get("WORKDIR", "/tmp/ldprio_paper_benchmarks"), int(os.environ.get("THREADS", "8")))

    panels = ["global", "regional", "eas", "nweur", "eas374"] if args.panel == "all" else [args.panel]
    tsvs = [run_panel(p, env, fig_dir) for p in panels]
    out = args.summary or os.path.normpath(os.path.join(SCRIPT_DIR, "..", "summary_data",
                                                        f"loadings_by_arm_ho_{args.panel}.tsv"))
    with open(out, "w") as fout:
        for i, t in enumerate(tsvs):
            lines = open(t).readlines()
            fout.writelines(lines if i == 0 else lines[1:])
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
