use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::Command;

use ldprio::ld::{build_ld_graph, LdMatrix};
use ldprio::plink::{excess_het_p, scan_bed, Bim, Fam, QcFilters};

/// Simple deterministic PRNG (xorshift64*) so tests are 100% reproducible with zero deps.
struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed.max(1))
    }
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)
    }
    fn gen_range(&mut self, n: usize) -> usize {
        (self.next_u64() as usize) % n
    }
}

/// Write a PLINK 1 SNP-major fileset from a `(n_snps x n_samples)` matrix of codes:
/// 0 = hom A1 (dosage 0), 1 = missing, 2 = het (dosage 1), 3 = hom A2 (dosage 2).
fn write_plink_fileset(
    prefix: &Path,
    fam_rows: &[(&str, &str)],
    bim_rows: &[(&str, &str, usize, &str, &str)], // (chrom, id, bp, a1, a2)
    geno: &[Vec<u8>],
) {
    let n_fam = fam_rows.len();
    let rec = n_fam.div_ceil(4);

    // .fam
    {
        let mut w = BufWriter::new(File::create(prefix.with_extension("fam")).unwrap());
        for (fid, iid) in fam_rows {
            writeln!(w, "{}\t{}\t0\t0\t0\t-9", fid, iid).unwrap();
        }
    }
    // .bim
    {
        let mut w = BufWriter::new(File::create(prefix.with_extension("bim")).unwrap());
        for (chrom, id, bp, a1, a2) in bim_rows {
            writeln!(w, "{}\t{}\t0\t{}\t{}\t{}", chrom, id, bp, a1, a2).unwrap();
        }
    }
    // .bed
    {
        let mut w = BufWriter::new(File::create(prefix.with_extension("bed")).unwrap());
        w.write_all(&[0x6c, 0x1b, 0x01]).unwrap();
        let mut buf = vec![0u8; rec];
        for snp in geno {
            buf.fill(0);
            for (s, &code) in snp.iter().enumerate() {
                buf[s / 4] |= (code & 3) << ((s % 4) * 2);
            }
            w.write_all(&buf).unwrap();
        }
    }
}

fn ldprio_bin() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_ldprio"))
}

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("ldprio_val_{}_{}", name, std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Naive independent f64 Pearson r^2 over jointly non-missing dosages.
fn naive_r2(a: &[u8], b: &[u8]) -> Option<f64> {
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for (&ca, &cb) in a.iter().zip(b.iter()) {
        if ca == 1 || cb == 1 {
            continue;
        }
        let xa = match ca {
            0 => 0.0,
            2 => 1.0,
            3 => 2.0,
            _ => unreachable!(),
        };
        let xb = match cb {
            0 => 0.0,
            2 => 1.0,
            3 => 2.0,
            _ => unreachable!(),
        };
        xs.push(xa);
        ys.push(xb);
    }
    let n = xs.len() as f64;
    if n < 2.0 {
        return None;
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut vx = 0.0;
    let mut vy = 0.0;
    let mut cov = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        vx += dx * dx;
        vy += dy * dy;
        cov += dx * dy;
    }
    if vx <= 0.0 || vy <= 0.0 {
        return None;
    }
    Some((cov * cov) / (vx * vy))
}

#[test]
fn test_bitwise_r2_exact_against_naive_with_heavy_missingness_and_edge_cases() {
    let dir = temp_dir("r2_exact");
    let mut rng = Rng::new(42);

    // 137 samples (non-multiple of 64 to stress tail word masking!)
    let n_samples = 137;
    let fam_rows: Vec<(String, String)> = (0..n_samples)
        .map(|i| ("F".to_string(), format!("S{}", i)))
        .collect();
    let fam_refs: Vec<(&str, &str)> = fam_rows
        .iter()
        .map(|(f, i)| (f.as_str(), i.as_str()))
        .collect();

    let n_snps = 60;
    let mut geno: Vec<Vec<u8>> = Vec::with_capacity(n_snps);

    // Special edge-case SNPs first:
    geno.push(vec![0; n_samples]); // 0: monomorphic hom A1
    geno.push(vec![3; n_samples]); // 1: monomorphic hom A2
    geno.push(vec![2; n_samples]); // 2: 100% het (MAF=0.5, variance=0!)
    geno.push(vec![1; n_samples]); // 3: all missing
    let mut single_call = vec![1; n_samples];
    single_call[77] = 2;
    geno.push(single_call); // 4: only 1 called sample

    // 5: base polymorphic SNP with 25% missingness
    let base: Vec<u8> = (0..n_samples)
        .map(|_| {
            let r = rng.next_f64();
            if r < 0.25 {
                1
            } else if r < 0.50 {
                0
            } else if r < 0.75 {
                2
            } else {
                3
            }
        })
        .collect();
    // 6: exact positive clone (r^2 = 1.0)
    let pos_clone = base.clone();
    // 7: exact flipped clone (r = -1.0, r^2 = 1.0)
    let neg_clone: Vec<u8> = base
        .iter()
        .map(|&c| match c {
            0 => 3,
            3 => 0,
            other => other,
        })
        .collect();
    geno.push(base);
    geno.push(pos_clone);
    geno.push(neg_clone);

    // Remaining SNPs: random genotypes with 0%..45% missingness + some correlated copies
    while geno.len() < n_snps {
        let miss_rate = rng.next_f64() * 0.45;
        let copy_from = if rng.next_f64() < 0.35 && geno.len() > 8 {
            Some(5 + (rng.next_u64() as usize) % (geno.len() - 5))
        } else {
            None
        };
        let snp: Vec<u8> = (0..n_samples)
            .map(|s| {
                if rng.next_f64() < miss_rate {
                    return 1;
                }
                if let Some(src) = copy_from {
                    if rng.next_f64() < 0.85 && geno[src][s] != 1 {
                        return geno[src][s];
                    }
                }
                match rng.next_u64() % 3 {
                    0 => 0,
                    1 => 2,
                    _ => 3,
                }
            })
            .collect();
        geno.push(snp);
    }

    let bim_ids: Vec<String> = (0..n_snps).map(|k| format!("rs{}", k)).collect();
    let bim_rows: Vec<(&str, &str, usize, &str, &str)> = bim_ids
        .iter()
        .enumerate()
        .map(|(k, id)| ("1", id.as_str(), (k + 1) * 1000, "A", "C"))
        .collect();

    let prefix = dir.join("panel");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);

    let bim = Bim::read(&prefix.with_extension("bim")).unwrap();
    let all_samples: Vec<usize> = (0..n_samples).collect();
    let (_, _, ld_mat, _): (_, _, LdMatrix, _) = scan_bed(
        &prefix.with_extension("bed"),
        n_samples,
        bim.n_input,
        &bim.variants,
        &all_samples[..5],
        &all_samples,
        QcFilters::default(),
    )
    .unwrap();

    // Check constant-SNP flags
    assert!(ld_mat.is_constant[0], "monomorphic hom A1 must be constant");
    assert!(ld_mat.is_constant[1], "monomorphic hom A2 must be constant");
    assert!(ld_mat.is_constant[2], "100% het must be constant (var=0)");
    assert!(ld_mat.is_constant[3], "all-missing must be constant");
    assert!(ld_mat.is_constant[4], "single-call must be constant");

    // Check perfect LD positive & negative clones at threshold = 1.0
    assert!(ld_mat.pair_r2_ge(5, 6, 1.0));
    assert!(ld_mat.pair_r2_ge(5, 7, 1.0));

    // Exhaustively compare ALL pairs against naive f64 Pearson r^2 across multiple thresholds
    for &thresh in &[0.1, 0.25, 0.4, 0.7, 0.99, 1.0] {
        for a in 0..n_snps {
            for b in (a + 1)..n_snps {
                let got = ld_mat.pair_r2_ge(a, b, thresh);
                let expected_r2 = naive_r2(&geno[a], &geno[b]);
                let expected = expected_r2.map(|r2| r2 >= thresh - 1e-12).unwrap_or(false);
                let strictly_below = expected_r2.map(|r2| r2 < thresh - 1e-12).unwrap_or(true);
                if got {
                    assert!(
                        expected,
                        "false positive at ({}, {}) thresh={}: naive={:?}",
                        a, b, thresh, expected_r2
                    );
                } else {
                    assert!(
                        strictly_below || (expected_r2.unwrap() - thresh).abs() < 1e-12,
                        "false negative at ({}, {}) thresh={}: naive={:?}",
                        a, b, thresh, expected_r2
                    );
                }
            }
        }
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_multipass_cleanup_and_non_autosomal_interleaving_and_transversions() {
    let dir = temp_dir("multipass_edge");
    let mut rng = Rng::new(1337);

    // 60 LD diploids + 2 priority samples (with duplicate IID across different FIDs!)
    // plus 1 zero-call priority sample
    let mut fam_owned: Vec<(String, String)> = (0..60)
        .map(|i| ("LD".to_string(), format!("M{}", i)))
        .collect();
    fam_owned.push(("FAM1".to_string(), "DUP".to_string()));
    fam_owned.push(("FAM2".to_string(), "DUP".to_string()));
    fam_owned.push(("FAM3".to_string(), "EMPTY".to_string()));
    let n_fam = fam_owned.len();
    let fam_refs: Vec<(&str, &str)> = fam_owned
        .iter()
        .map(|(f, i)| (f.as_str(), i.as_str()))
        .collect();

    // Build a chain on chr1 where window=5 misses long-range LD at distance 7..12
    // until intermediate SNPs are dropped (forces multiple cleanup passes!).
    // Also interleave non-autosomal SNPs (X, MT, chrUn, 0) at start, middle, and end,
    // and use zero-padded "01" and "chr02".
    let mut bim_owned: Vec<(String, String, usize, String, String)> = Vec::new();
    let mut geno: Vec<Vec<u8>> = Vec::new();

    let mut push_snp = |chrom: &str, id: &str, bp: usize, a1: &str, a2: &str, row: Vec<u8>| {
        bim_owned.push((
            chrom.to_string(),
            id.to_string(),
            bp,
            a1.to_string(),
            a2.to_string(),
        ));
        geno.push(row);
    };

    // Leading non-autosomal SNPs
    push_snp("X", "x_start", 100, "A", "T", vec![0; n_fam]);
    push_snp("0", "zero_start", 200, "A", "T", vec![0; n_fam]);

    // Base genotype pattern A (used at positions 0 and 12 — outside window=6 initially,
    // inside window=6 after intermediate block SNPs are pruned!)
    let pat_a: Vec<u8> = (0..60)
        .map(|_| match rng.next_u64() % 3 {
            0 => 0,
            1 => 2,
            _ => 3,
        })
        .collect();
    // Base genotype pattern B (independent of A, used for filler blocks)
    let pat_b: Vec<u8> = (0..60)
        .map(|_| match rng.next_u64() % 3 {
            0 => 0,
            1 => 2,
            _ => 3,
        })
        .collect();
    let pat_c: Vec<u8> = (0..60)
        .map(|_| match rng.next_u64() % 3 {
            0 => 0,
            1 => 2,
            _ => 3,
        })
        .collect();

    // Helper to extend 60 LD genotypes with 3 priority sample calls
    let make_row = |ld_pat: &[u8], p1: u8, p2: u8| {
        let mut r = ld_pat.to_vec();
        r.push(p1);
        r.push(p2);
        r.push(1); // EMPTY always missing
        r
    };

    // SNP 0 (chr01): pattern A, non-priority
    push_snp("01", "a_nonprio", 1000, "A", "G", make_row(&pat_a, 1, 1));
    // SNPs 1..6: 6 copies of pattern B (will collapse to 1 SNP in pass 1!)
    for i in 0..6 {
        let (a1, a2) = if i == 3 { ("A", "C") } else { ("C", "T") }; // only i==3 is transversion!
        push_snp(
            "01",
            &format!("b_block_{}", i),
            2000 + i * 100,
            a1,
            a2,
            make_row(&pat_b, 1, 1),
        );
    }
    // Interleaved non-autosomal SNP right in the middle!
    push_snp("MT", "mt_mid", 5000, "A", "C", make_row(&pat_a, 0, 0));

    // SNPs 7..12: 6 copies of pattern C (will collapse to 1 SNP in pass 1!)
    for i in 0..6 {
        push_snp(
            "01",
            &format!("c_block_{}", i),
            6000 + i * 100,
            "G",
            "A",
            make_row(&pat_c, 1, 1),
        );
    }
    // SNP 13: pattern A again, covered by priority sample FAM1/DUP!
    // Distance from SNP 0 is 13 (> window=6), so pass 1 keeps BOTH a_nonprio and a_prio.
    // After pass 1 collapses blocks B and C to 1 SNP each, distance becomes 3 (< window=6),
    // so cleanup pass 1 MUST catch (a_nonprio, a_prio) and KEEP a_prio (priority-aware)!
    push_snp("01", "a_prio", 9000, "A", "G", make_row(&pat_a, 0, 1));

    // Chr2: tied block with FAM2/DUP covering both a transition and a transversion
    push_snp("chr02", "c2_ti", 1000, "C", "T", make_row(&pat_b, 1, 0));
    push_snp("chr02", "c2_tv", 2000, "A", "T", make_row(&pat_b, 1, 0));

    // Trailing non-autosomal SNP
    push_snp("chrUn_gl000220", "un_end", 100, "A", "C", make_row(&pat_a, 0, 0));

    let bim_refs: Vec<(&str, &str, usize, &str, &str)> = bim_owned
        .iter()
        .map(|(c, id, bp, a1, a2)| (c.as_str(), id.as_str(), *bp, a1.as_str(), a2.as_str()))
        .collect();
    let prefix = dir.join("multi");
    write_plink_fileset(&prefix, &fam_refs, &bim_refs, &geno);

    // Write sample lists
    let ld_list = dir.join("ld.txt");
    fs::write(
        &ld_list,
        (0..60).map(|i| format!("M{}\n", i)).collect::<String>(),
    )
    .unwrap();
    let prio_list = dir.join("prio.txt");
    fs::write(&prio_list, "FAM1\tDUP\nFAM2\tDUP\nFAM3\tEMPTY\n").unwrap();

    // 1. Ambiguous IID without FID must fail
    let bad_prio = dir.join("bad_prio.txt");
    fs::write(&bad_prio, "DUP\n").unwrap();
    let bad_out = Command::new(ldprio_bin())
        .args([
            "--bfile",
            prefix.to_str().unwrap(),
            "--priority-samples",
            bad_prio.to_str().unwrap(),
            "--ld-samples",
            ld_list.to_str().unwrap(),
            "--out",
            dir.join("bad").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!bad_out.status.success(), "ambiguous IID should fail");

    // 2. Run with window=6, --transv, --make-bed, --report
    let out_prefix = dir.join("pruned");
    let res = Command::new(ldprio_bin())
        .args([
            "--bfile",
            prefix.to_str().unwrap(),
            "--priority-samples",
            prio_list.to_str().unwrap(),
            "--ld-samples",
            ld_list.to_str().unwrap(),
            "--window",
            "6",
            "--r2",
            "0.4",
            "--transv",
            "--make-bed",
            "--report",
            "--out",
            out_prefix.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(res.status.success(), "ldprio failed:\n{}", stderr);

    let kept: Vec<String> = fs::read_to_string(out_prefix.with_extension("snplist"))
        .unwrap()
        .lines()
        .map(|s| s.to_string())
        .collect();

    // Cleanup must have resolved (a_nonprio, a_prio) in favour of a_prio!
    assert!(kept.contains(&"a_prio".to_string()), "a_prio must survive cleanup: {:?}", kept);
    assert!(!kept.contains(&"a_nonprio".to_string()), "a_nonprio must be dropped in cleanup: {:?}", kept);
    // Transversion preference must pick b_block_3 in block B and c2_tv on chr2!
    assert!(kept.contains(&"b_block_3".to_string()), "b_block_3 (TV) must win block B: {:?}", kept);
    assert!(kept.contains(&"c2_tv".to_string()), "c2_tv (TV) must win tied chr2 block: {:?}", kept);
    assert!(!kept.contains(&"c2_ti".to_string()), "c2_ti must be dropped: {:?}", kept);
    // Non-autosomal SNPs must be excluded
    assert!(!kept.iter().any(|s| s == "x_start" || s == "mt_mid" || s == "un_end" || s == "zero_start"));

    // Verify HTML report disambiguates FAM1/DUP and FAM2/DUP
    let html = fs::read_to_string(format!("{}.report.html", out_prefix.display())).unwrap();
    assert!(html.contains("FAM1/DUP"), "report must disambiguate FAM1/DUP");
    assert!(html.contains("FAM2/DUP"), "report must disambiguate FAM2/DUP");
    assert!(html.contains("EMPTY"), "report must include EMPTY sample");

    // 3. Round-trip verification: re-scan the written --make-bed output and verify 0 LD pairs!
    let out_fam = Fam::read(&out_prefix.with_extension("fam")).unwrap();
    let out_bim = Bim::read(&out_prefix.with_extension("bim")).unwrap();
    let ld_idx: Vec<usize> = (0..60).collect();
    let (_, _, out_ld, _) = scan_bed(
        &out_prefix.with_extension("bed"),
        out_fam.samples.len(),
        out_bim.n_input,
        &out_bim.variants,
        &[60, 61, 62],
        &ld_idx,
        QcFilters::default(),
    )
    .unwrap();
    let all_out: Vec<usize> = (0..out_bim.variants.len()).collect();
    let (_, residual_pairs) = build_ld_graph(&out_ld, &all_out, &out_bim.variants, 6, 0.4);
    assert_eq!(residual_pairs, 0, "pruned .bed output must have 0 residual LD pairs");

    // 4. --max-cleanup 1 must fail (exit non-zero) because cleanup pass 1 removes a_nonprio
    // and never gets a pass 2 to verify 0 pairs
    let out_no_conv = dir.join("noconv");
    let res_nc = Command::new(ldprio_bin())
        .args([
            "--bfile",
            prefix.to_str().unwrap(),
            "--priority-samples",
            prio_list.to_str().unwrap(),
            "--ld-samples",
            ld_list.to_str().unwrap(),
            "--window",
            "6",
            "--r2",
            "0.4",
            "--max-cleanup",
            "1",
            "--out",
            out_no_conv.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!res_nc.status.success(), "unconverged run must exit non-zero");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_large_scale_100k_snps_stability_and_thread_determinism() {
    let dir = temp_dir("scale_100k");
    let mut rng = Rng::new(20261120);

    // 100,000 SNPs across 22 chromosomes, 200 LD samples + 50 priority samples (>40 -> histogram!)
    let n_ld = 200;
    let n_prio = 50;
    let n_fam = n_ld + n_prio;
    let n_snps = 100_000;

    let mut fam_owned = Vec::with_capacity(n_fam);
    for i in 0..n_ld {
        fam_owned.push(("MOD".to_string(), format!("M{}", i)));
    }
    for i in 0..n_prio {
        fam_owned.push(("ANC".to_string(), format!("A{}", i)));
    }
    let fam_refs: Vec<(&str, &str)> = fam_owned
        .iter()
        .map(|(f, i)| (f.as_str(), i.as_str()))
        .collect();

    // Generate Markov-chain decaying LD across 22 chromosomes + 5% missingness in LD samples
    // and 1%..15% varying coverage in ancient priority samples.
    let rec = n_fam.div_ceil(4);
    let prefix = dir.join("big100k");

    // Write .fam
    {
        let mut w = BufWriter::new(File::create(prefix.with_extension("fam")).unwrap());
        for (fid, iid) in &fam_refs {
            writeln!(w, "{}\t{}\t0\t0\t0\t-9", fid, iid).unwrap();
        }
    }

    // Stream-write .bim and .bed directly (low memory)
    let mut bim_w = BufWriter::with_capacity(1 << 20, File::create(prefix.with_extension("bim")).unwrap());
    let mut bed_w = BufWriter::with_capacity(1 << 20, File::create(prefix.with_extension("bed")).unwrap());
    bed_w.write_all(&[0x6c, 0x1b, 0x01]).unwrap();

    // Per-ancient coverage probabilities (0.5% to 15%)
    let anc_cov: Vec<f64> = (0..n_prio)
        .map(|i| 0.005 + 0.145 * (i as f64) / ((n_prio - 1) as f64))
        .collect();

    let mut cur_hap1 = vec![0u8; n_ld];
    let mut cur_hap2 = vec![0u8; n_ld];
    let mut row_buf = vec![0u8; rec];
    let alleles = [("A", "G"), ("C", "T"), ("A", "C"), ("G", "T")];

    let snps_per_chr = n_snps / 22;
    for k in 0..n_snps {
        let chrom = (k / snps_per_chr).min(21) + 1;
        let is_chr_start = k % snps_per_chr == 0 && k / snps_per_chr < 22;
        let (a1, a2) = alleles[(rng.next_u64() as usize) % 4];
        writeln!(bim_w, "{}\tsnp_{}\t0\t{}\t{}\t{}", chrom, k, (k - (chrom - 1) * snps_per_chr + 1) * 100, a1, a2).unwrap();

        row_buf.fill(0);
        // Evolve haplotypes with recombination prob 0.08 per SNP (strong local LD blocks)
        let recomb = is_chr_start;
        for s in 0..n_ld {
            if recomb || rng.next_f64() < 0.08 {
                cur_hap1[s] = (rng.next_u64() & 1) as u8;
            }
            if recomb || rng.next_f64() < 0.08 {
                cur_hap2[s] = (rng.next_u64() & 1) as u8;
            }
            let code = if rng.next_f64() < 0.03 {
                1u8 // 3% missing in LD samples
            } else {
                match cur_hap1[s] + cur_hap2[s] {
                    0 => 0,
                    1 => 2,
                    _ => 3,
                }
            };
            row_buf[s / 4] |= code << ((s % 4) * 2);
        }
        // Ancient pseudo-haploid calls
        for (a, &cov) in anc_cov.iter().enumerate() {
            let s = n_ld + a;
            let code = if rng.next_f64() < cov {
                if (rng.next_u64() & 1) == 0 { 0 } else { 3 }
            } else {
                1
            };
            row_buf[s / 4] |= code << ((s % 4) * 2);
        }
        bed_w.write_all(&row_buf).unwrap();
    }
    bim_w.flush().unwrap();
    bed_w.flush().unwrap();

    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();
    let prio_list = dir.join("prio.txt");
    fs::write(&prio_list, (0..n_prio).map(|i| format!("A{}\n", i)).collect::<String>()).unwrap();

    // Run with --threads 1 and with default (all cores) using default --weighting adaptive,
    // verify bit-for-bit identical output!
    let out_t1 = dir.join("out_t1");
    let res_t1 = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--priority-samples", prio_list.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--window", "200", "--r2", "0.4",
            "--weighting", "adaptive",
            "--threads", "1",
            "--out", out_t1.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(res_t1.status.success(), "1-thread run failed:\n{}", String::from_utf8_lossy(&res_t1.stderr));

    let out_mt = dir.join("out_mt");
    let t0 = std::time::Instant::now();
    let res_mt = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--priority-samples", prio_list.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--window", "200", "--r2", "0.4",
            "--weighting", "adaptive",
            "--make-bed", "--report",
            "--out", out_mt.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    let elapsed = t0.elapsed();
    let stderr_mt = String::from_utf8_lossy(&res_mt.stderr);
    assert!(res_mt.status.success(), "MT run failed:\n{}", stderr_mt);
    eprintln!("[100k benchmark] wall time: {:.2}s\n{}", elapsed.as_secs_f64(), stderr_mt);

    // 1. Thread determinism: 1-thread and multi-thread snplists MUST be byte-for-byte identical
    let s1 = fs::read(out_t1.with_extension("snplist")).unwrap();
    let sm = fs::read(out_mt.with_extension("snplist")).unwrap();
    assert_eq!(s1, sm, "single-threaded and multi-threaded outputs must be identical");

    // 2. HTML histogram report rendered cleanly (>40 priority samples)
    let html = fs::read_to_string(format!("{}.report.html", out_mt.display())).unwrap();
    assert!(html.contains("class=\"hist\""), "expected histogram for 50 priority samples");
    assert!(html.contains("15 samples with the fewest SNPs kept"));

    // 3. Independent round-trip verification of the written --make-bed output: 0 residual LD pairs
    let out_fam = Fam::read(&out_mt.with_extension("fam")).unwrap();
    let out_bim = Bim::read(&out_mt.with_extension("bim")).unwrap();
    let ld_idx: Vec<usize> = (0..n_ld).collect();
    let prio_idx: Vec<usize> = (n_ld..n_fam).collect();
    let (_, _, out_ld, _) = scan_bed(
        &out_mt.with_extension("bed"),
        out_fam.samples.len(),
        out_bim.n_input,
        &out_bim.variants,
        &prio_idx,
        &ld_idx,
        QcFilters::default(),
    )
    .unwrap();
    let all_out: Vec<usize> = (0..out_bim.variants.len()).collect();
    let (_, residual) = build_ld_graph(&out_ld, &all_out, &out_bim.variants, 200, 0.4);
    assert_eq!(residual, 0, "100k pruned output must have 0 residual LD pairs");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_ld_sample_qc_filters_geno_maf_excess_het() {
    // 1. Unit-check exact one-sided excess-heterozygosity p-value P(H >= H_obs | HWE)
    assert!(excess_het_p(50, 25, 25) > 0.5); // perfect HWE -> large p
    assert!((excess_het_p(0, 100, 0) - 1.0).abs() < 1e-12); // monomorphic -> 1.0
    assert!((excess_het_p(0, 50, 50) - 1.0).abs() < 1e-12); // Wahlund hom excess -> p == 1.0 (kept!)
    assert!(excess_het_p(100, 0, 0) < 1e-20); // 100% het paralog -> tiny p (dropped!)
    assert!(excess_het_p(80, 10, 10) < 1e-8); // strong excess het -> tiny p (dropped!)
    assert!((excess_het_p(1, 199, 0) - 1.0).abs() < 1e-12); // rare singleton -> p == 1.0 (kept!)

    // 2. End-to-end CLI test of --geno, --maf, --excess-het (calculated ONLY on --ld-samples!)
    let dir = temp_dir("qc_filters");
    let n_ld = 100usize;
    let n_prio = 2usize;
    let mut fam_owned = Vec::new();
    for i in 0..n_ld {
        fam_owned.push(("LD".to_string(), format!("M{}", i)));
    }
    for i in 0..n_prio {
        fam_owned.push(("ANC".to_string(), format!("A{}", i)));
    }
    let fam_refs: Vec<(&str, &str)> = fam_owned
        .iter()
        .map(|(f, i)| (f.as_str(), i.as_str()))
        .collect();

    // 5 SNPs:
    // snp_good (chr1): 0% miss, MAF=0.5, exact HWE (25 hom1, 50 het, 25 hom2) -> PASS
    let mut snp_good = Vec::with_capacity(n_ld + n_prio);
    snp_good.extend(std::iter::repeat_n(0, 25));
    snp_good.extend(std::iter::repeat_n(2, 50));
    snp_good.extend(std::iter::repeat_n(3, 25));
    snp_good.extend([0, 3]);

    // snp_high_miss (chr1): 20% missing in LD samples (> --geno 0.10) -> FAIL geno
    let mut snp_high_miss = snp_good.clone();
    for g in snp_high_miss.iter_mut().take(20) {
        *g = 1;
    }

    // snp_low_maf (chr1): 1 het out of 100 LD samples (MAF = 0.005 < --maf 0.01) -> FAIL maf
    let mut snp_low_maf = vec![0u8; n_ld + n_prio];
    snp_low_maf[0] = 2;
    snp_low_maf[n_ld] = 3;

    // snp_paralog (chr1): 10 hom1, 80 het, 10 hom2 (excess_het = +0.60 > 0.25) -> FAIL excess-het
    let mut snp_paralog = Vec::with_capacity(n_ld + n_prio);
    snp_paralog.extend(std::iter::repeat_n(0, 10));
    snp_paralog.extend(std::iter::repeat_n(2, 80));
    snp_paralog.extend(std::iter::repeat_n(3, 10));
    snp_paralog.extend([0, 3]);

    // snp_wahlund (chr2): 50 hom1, 0 het, 50 hom2 (excess_het = -1.0 <= 0.25) -> PASS!
    let mut snp_wahlund = Vec::with_capacity(n_ld + n_prio);
    snp_wahlund.extend(std::iter::repeat_n(0, 50));
    snp_wahlund.extend(std::iter::repeat_n(3, 50));
    snp_wahlund.extend([3, 1]);

    let bim_rows = [
        ("1", "snp_good", 1000, "A", "C"),
        ("1", "snp_high_miss", 2000, "A", "G"),
        ("1", "snp_low_maf", 3000, "C", "T"),
        ("1", "snp_paralog", 4000, "G", "T"),
        ("2", "snp_wahlund", 5000, "A", "T"),
    ];
    let geno = vec![snp_good, snp_high_miss, snp_low_maf, snp_paralog, snp_wahlund];

    let prefix = dir.join("qc_panel");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();
    let prio_list = dir.join("prio.txt");
    fs::write(&prio_list, "A0\nA1\n").unwrap();

    let out_prefix = dir.join("qc_out");
    let res = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--priority-samples", prio_list.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--geno", "0.10",
            "--maf", "0.01",
            "--excess-het", "auto",
            "--make-bed", "--report",
            "--out", out_prefix.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(res.status.success(), "QC run failed:\n{}", stderr);

    let kept: Vec<String> = fs::read_to_string(out_prefix.with_extension("snplist"))
        .unwrap()
        .lines()
        .map(|s| s.to_string())
        .collect();
    assert_eq!(kept, vec!["snp_good", "snp_wahlund"], "stderr:\n{}", stderr);

    let html = fs::read_to_string(format!("{}.report.html", out_prefix.display())).unwrap();
    assert!(html.contains("After LD-sample QC"));
    assert!(html.contains("3 dropped"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_backfill_recovers_orphaned_priority_snp_after_cleanup() {
    // Reproduces the exact B -- C -- D cleanup-orphan scenario:
    // - Pass 1 (window=6): C (non-prio) is in LD with B (priority, distant from D? No:
    //   let B be in LD with C ONLY, and C be in LD with distant D which is > window=6 away!).
    //   Wait: if B is priority and C is priority (higher weight than B), pass 1 keeps C and
    //   drops B; D (even higher weight than C) is > window=6 away from C so pass 1 keeps D too.
    //   After pass 1 collapses filler blocks between C and D, cleanup pass 1 sees (C, D),
    //   keeps D and drops C! Now B has NO LD with D or any kept SNP -> backfill MUST recover B!
    let dir = temp_dir("backfill_bcd");
    let mut rng = Rng::new(7777);
    let n_ld = 60usize;
    let n_prio = 3usize; // P0 (most calls -> lowest weight, covers B), P1 (med, covers C), P2 (fewest -> highest weight, covers D)
    let n_fam = n_ld + n_prio;

    let mut fam_owned = Vec::new();
    for i in 0..n_ld {
        fam_owned.push(("LD".to_string(), format!("M{}", i)));
    }
    for i in 0..n_prio {
        fam_owned.push(("ANC".to_string(), format!("P{}", i)));
    }
    let fam_refs: Vec<(&str, &str)> = fam_owned.iter().map(|(f, i)| (f.as_str(), i.as_str())).collect();

    // Construct genotypes for B, C, D such that:
    // r^2(B, C) >= 0.4, r^2(C, D) >= 0.4, AND r^2(B, D) < 0.1!
    // Easy: take independent random halves!
    // C = 60 samples (random 0/2/3).
    // B agrees with C on first 45 samples (r^2 ~ 0.56), random on last 15.
    // D agrees with C on last 45 samples (r^2 ~ 0.56), flipped/independent on first 15?
    // Even cleaner: deterministic orthogonal construction on 60 samples:
    // C[0..30] = 0, C[30..60] = 3 (binary +/-1)
    // B[0..25] = 0, B[25..30] = 3, B[30..55] = 3, B[55..60] = 0 -> agreement with C = 50/60 -> r = 2/3, r^2 = 0.444!
    // D[0..5] = 3, D[5..30] = 0, D[30..35] = 0, D[35..60] = 3 -> agreement with C = 50/60 -> r = 2/3, r^2 = 0.444!
    // Agreement(B, D) = 40/60 -> r = 1/3, r^2 = 0.111 < 0.4!
    let mut pat_c = vec![0u8; n_ld];
    let mut pat_b = vec![0u8; n_ld];
    let mut pat_d = vec![0u8; n_ld];
    for i in 0..n_ld {
        pat_c[i] = if i < 30 { 0 } else { 3 };
        pat_b[i] = if (0..25).contains(&i) || (55..60).contains(&i) { 0 } else { 3 };
        pat_d[i] = if (5..30).contains(&i) || (30..35).contains(&i) { 0 } else { 3 };
    }
    // Two filler patterns independent of B, C, D
    let pat_f1: Vec<u8> = (0..n_ld).map(|_| match rng.next_u64() % 3 { 0 => 0, 1 => 2, _ => 3 }).collect();
    let pat_f2: Vec<u8> = (0..n_ld).map(|_| match rng.next_u64() % 3 { 0 => 0, 1 => 2, _ => 3 }).collect();

    let make_row = |ld_pat: &[u8], p0: u8, p1: u8, p2: u8| {
        let mut r = ld_pat.to_vec();
        r.push(p0);
        r.push(p1);
        r.push(p2);
        r
    };

    let mut bim_owned: Vec<(String, String, usize, String, String)> = Vec::new();
    let mut geno: Vec<Vec<u8>> = Vec::new();
    let mut push = |chr: &str, id: &str, bp: usize, row: Vec<u8>| {
        bim_owned.push((chr.to_string(), id.to_string(), bp, "A".to_string(), "C".to_string()));
        geno.push(row);
    };

    // Chr1: B (pos 0, covered by P0), C (pos 1, covered by P1),
    // 6 copies of F1 (pos 2..7), 6 copies of F2 (pos 8..13),
    // D (pos 14, covered by P2) -> distance(C, D) = 13 > window=6!
    push("1", "snp_B", 1000, make_row(&pat_b, 0, 1, 1));
    push("1", "snp_C", 2000, make_row(&pat_c, 1, 0, 1));
    for i in 0..6 {
        push("1", &format!("f1_{}", i), 3000 + i * 100, make_row(&pat_f1, 1, 1, 1));
    }
    for i in 0..6 {
        push("1", &format!("f2_{}", i), 5000 + i * 100, make_row(&pat_f2, 1, 1, 1));
    }
    push("1", "snp_D", 9000, make_row(&pat_d, 1, 1, 0));

    // Give P0 10 extra calls on chr2, P1 3 extra calls on chr2, P2 0 extra calls
    // so under `--weighting inverse`, weight(P2) > weight(P1) > weight(P0):
    // Pass 1 keeps C (drops B) and keeps D; cleanup keeps D (drops C); backfill MUST recover B!
    for i in 0..10 {
        let rand_pat: Vec<u8> = (0..n_ld).map(|_| match rng.next_u64() % 3 { 0 => 0, 1 => 2, _ => 3 }).collect();
        let p1_call = if i < 3 { 0 } else { 1 };
        push("2", &format!("c2_{}", i), 1000 + i * 1000, make_row(&rand_pat, 0, p1_call, 1));
    }

    let bim_refs: Vec<(&str, &str, usize, &str, &str)> = bim_owned
        .iter()
        .map(|(c, id, bp, a1, a2)| (c.as_str(), id.as_str(), *bp, a1.as_str(), a2.as_str()))
        .collect();
    let prefix = dir.join("bcd");
    write_plink_fileset(&prefix, &fam_refs, &bim_refs, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();
    let prio_list = dir.join("prio.txt");
    fs::write(&prio_list, "P0\nP1\nP2\n").unwrap();

    let out_prefix = dir.join("bcd_out");
    let res = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--priority-samples", prio_list.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--window", "6",
            "--r2", "0.4",
            "--weighting", "inverse",
            "--make-bed", "--report",
            "--out", out_prefix.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(res.status.success(), "backfill run failed:\n{}", stderr);

    let kept: Vec<String> = fs::read_to_string(out_prefix.with_extension("snplist"))
        .unwrap()
        .lines()
        .map(|s| s.to_string())
        .collect();

    assert!(kept.contains(&"snp_D".to_string()), "snp_D must be kept: {:?}", kept);
    assert!(!kept.contains(&"snp_C".to_string()), "snp_C must be dropped in cleanup: {:?}", kept);
    assert!(kept.contains(&"snp_B".to_string()), "snp_B MUST be recovered by backfill! stderr:\n{}", stderr);
    assert!(stderr.contains("backfill: recovered"), "expected backfill log line:\n{}", stderr);

    // Independent verification: final output MUST still have 0 residual LD within window=6!
    let out_fam = Fam::read(&out_prefix.with_extension("fam")).unwrap();
    let out_bim = Bim::read(&out_prefix.with_extension("bim")).unwrap();
    let ld_idx: Vec<usize> = (0..n_ld).collect();
    let prio_idx: Vec<usize> = (n_ld..n_fam).collect();
    let (_, _, out_ld, _) = scan_bed(
        &out_prefix.with_extension("bed"),
        out_fam.samples.len(),
        out_bim.n_input,
        &out_bim.variants,
        &prio_idx,
        &ld_idx,
        QcFilters::default(),
    )
    .unwrap();
    let all_out: Vec<usize> = (0..out_bim.variants.len()).collect();
    let (_, residual) = build_ld_graph(&out_ld, &all_out, &out_bim.variants, 6, 0.4);
    assert_eq!(residual, 0, "backfilled output must still have 0 residual LD!");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_window_kb_single_pass_independent_and_maximal_and_input_checks() {
    // Irregularly spaced SNPs (tight clusters + big gaps) on two chromosomes, with
    // haplotype-block LD and missingness. In --window-kb mode the output must be:
    //   (a) LD-independent: no kept pair within the bp window has r2 >= threshold,
    //   (b) maximal: every dropped SNP has a kept LD partner within the bp window,
    //   (c) reached in one pass: cleanup pass 1 finds 0 residual pairs.
    let dir = temp_dir("window_kb");
    let mut rng = Rng::new(20261121);
    let (n_ld, n_prio) = (60usize, 4usize);
    let n = n_ld + n_prio;
    let mut fam_owned = Vec::new();
    for i in 0..n_ld {
        fam_owned.push(("LD".to_string(), format!("M{}", i)));
    }
    for i in 0..n_prio {
        fam_owned.push(("ANC".to_string(), format!("A{}", i)));
    }
    let fam_refs: Vec<(&str, &str)> = fam_owned.iter().map(|(f, i)| (f.as_str(), i.as_str())).collect();

    let mut bim_owned: Vec<(String, String, usize)> = Vec::new();
    let mut geno: Vec<Vec<u8>> = Vec::new();
    for chrom in ["1", "2"] {
        let mut hap = vec![[0u8; 2]; n];
        let mut pos = 10_000usize;
        for j in 0..400 {
            // spacing: mostly 1-8 kb, occasionally a 30-150 kb gap
            pos += if rng.next_f64() < 0.08 {
                30_000 + (rng.next_u64() % 120_000) as usize
            } else {
                1_000 + (rng.next_u64() % 7_000) as usize
            };
            if j == 0 || rng.next_f64() < 0.12 {
                let f = 0.1 + 0.8 * rng.next_f64();
                for hs in hap.iter_mut() {
                    for x in hs.iter_mut() {
                        *x = (rng.next_f64() < f) as u8;
                    }
                }
            } else {
                for hs in hap.iter_mut() {
                    for x in hs.iter_mut() {
                        if rng.next_f64() < 0.05 {
                            *x ^= 1;
                        }
                    }
                }
            }
            let row: Vec<u8> = (0..n)
                .map(|s| {
                    let miss = if s < n_ld { 0.05 } else { 0.7 };
                    if rng.next_f64() < miss {
                        1
                    } else {
                        match hap[s][0] + hap[s][1] {
                            0 => 0,
                            1 => 2,
                            _ => 3,
                        }
                    }
                })
                .collect();
            bim_owned.push((chrom.to_string(), format!("{}_{}", chrom, pos), pos));
            geno.push(row);
        }
    }
    let bim_rows: Vec<(&str, &str, usize, &str, &str)> =
        bim_owned.iter().map(|(c, id, p)| (c.as_str(), id.as_str(), *p, "A", "C")).collect();
    let prefix = dir.join("kb_panel");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();
    let prio_list = dir.join("prio.txt");
    fs::write(&prio_list, (0..n_prio).map(|i| format!("A{}\n", i)).collect::<String>()).unwrap();

    let (kb, thr) = (25.0f64, 0.3f64);
    let max_bp = (kb * 1000.0) as usize;
    let run = |extra: &[&str], out: &Path| {
        let mut args: Vec<String> = vec![
            "--bfile".into(), prefix.to_str().unwrap().into(),
            "--priority-samples".into(), prio_list.to_str().unwrap().into(),
            "--ld-samples".into(), ld_list.to_str().unwrap().into(),
            "--r2".into(), thr.to_string(),
            "--out".into(), out.to_str().unwrap().into(),
        ];
        args.extend(extra.iter().map(|s| s.to_string()));
        Command::new(ldprio_bin()).args(&args).output().unwrap()
    };

    for weighting in ["adaptive", "inverse", "fair"] {
        let out = dir.join(format!("out_{}", weighting));
        let res = run(&["--window-kb", &kb.to_string(), "--weighting", weighting], &out);
        let stderr = String::from_utf8_lossy(&res.stderr);
        assert!(res.status.success(), "{} run failed:\n{}", weighting, stderr);
        assert!(stderr.contains("verification: 0 residual pairs"),
            "{}: kb window must be independent after the first pass:\n{}", weighting, stderr);
        assert!(!stderr.contains("backfill"), "{}: no backfill expected in kb mode", weighting);

        let kept: std::collections::HashSet<String> = fs::read_to_string(out.with_extension("snplist"))
            .unwrap().lines().map(|s| s.to_string()).collect();
        let ld_of = |k: usize| geno[k][..n_ld].to_vec();
        let in_window = |a: usize, b: usize| {
            bim_owned[a].0 == bim_owned[b].0 && bim_owned[a].2.abs_diff(bim_owned[b].2) <= max_bp
        };
        let is_kept = |k: usize| kept.contains(&bim_owned[k].1);
        let m = bim_owned.len();
        for a in 0..m {
            for b in (a + 1)..m {
                if !in_window(a, b) {
                    continue;
                }
                let r2 = naive_r2(&ld_of(a), &ld_of(b)).unwrap_or(0.0);
                // (a) independence
                assert!(!(is_kept(a) && is_kept(b) && r2 >= thr + 1e-9),
                    "{}: kept pair {} / {} has r2={} within {} kb", weighting, bim_owned[a].1, bim_owned[b].1, r2, kb);
            }
        }
        // (b) maximality: every dropped SNP is blocked by some kept SNP within the window
        for a in (0..m).filter(|&a| !is_kept(a)) {
            let blocked = (0..m).any(|b| b != a && is_kept(b) && in_window(a, b)
                && naive_r2(&ld_of(a), &ld_of(b)).unwrap_or(0.0) >= thr - 1e-9);
            assert!(blocked, "{}: dropped {} has no kept LD partner within {} kb", weighting, bim_owned[a].1, kb);
        }
        assert!(kept.len() < m, "test data should contain LD to prune");
    }

    // Report shows the kb window
    let out = dir.join("out_report");
    let res = run(&["--window-kb", "25", "--report"], &out);
    assert!(res.status.success());
    let html = fs::read_to_string(format!("{}.report.html", out.display())).unwrap();
    assert!(html.contains("25 kb"), "report should describe the kb window");
    assert!(html.contains("LD verification"), "report should label the single kb pass as verification");

    // --window and --window-kb are mutually exclusive
    let res = run(&["--window-kb", "25", "--window", "50"], &dir.join("out_conflict"));
    assert!(!res.status.success());

    // Non-positive or sub-1-bp kb rejected
    let res = run(&["--window-kb", "0"], &dir.join("out_zero"));
    assert!(!res.status.success());
    assert!(String::from_utf8_lossy(&res.stderr).contains("--window-kb must be a positive number"));
    let res = run(&["--window-kb", "0.0001"], &dir.join("out_tiny"));
    assert!(!res.status.success());
    assert!(String::from_utf8_lossy(&res.stderr).contains("--window-kb must be a positive number"));

    // Unsorted positions rejected in both window modes
    let mut swapped = bim_rows.clone();
    swapped.swap(10, 11);
    let unsorted = dir.join("unsorted");
    write_plink_fileset(&unsorted, &fam_refs, &swapped, &geno);
    let base_args = |p: &Path, out: &Path, kb_mode: bool| {
        let mut a: Vec<String> = vec![
            "--bfile".into(), p.to_str().unwrap().into(),
            "--priority-samples".into(), prio_list.to_str().unwrap().into(),
            "--ld-samples".into(), ld_list.to_str().unwrap().into(),
            "--out".into(), out.to_str().unwrap().into(),
        ];
        if kb_mode {
            a.extend(["--window-kb".to_string(), "25".to_string()]);
        }
        Command::new(ldprio_bin()).args(&a).output().unwrap()
    };
    let res = base_args(&unsorted, &dir.join("o1"), true);
    assert!(!res.status.success());
    assert!(String::from_utf8_lossy(&res.stderr).contains("sorted by position"));
    let res = base_args(&unsorted, &dir.join("o2"), false);
    assert!(!res.status.success());
    assert!(String::from_utf8_lossy(&res.stderr).contains("sorted by position"));

    // Missing positions (0) rejected in kb mode
    let mut nopos = bim_rows.clone();
    nopos[5].2 = 0;
    let zero = dir.join("zeropos");
    write_plink_fileset(&zero, &fam_refs, &nopos, &geno);
    let res = base_args(&zero, &dir.join("o3"), true);
    assert!(!res.status.success());
    assert!(String::from_utf8_lossy(&res.stderr).contains("needs base-pair positions"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_priority_count_note_above_ten_samples() {
    // The "priority samples compete" note appears with more than 10 nominated samples, not with 10.
    let dir = temp_dir("prio_note");
    let mut rng = Rng::new(7);
    let (n_ld, n_prio) = (40usize, 11usize);
    let n = n_ld + n_prio;
    let fam_owned: Vec<(String, String)> = (0..n)
        .map(|i| if i < n_ld { ("LD".to_string(), format!("M{}", i)) } else { ("ANC".to_string(), format!("A{}", i - n_ld)) })
        .collect();
    let fam_refs: Vec<(&str, &str)> = fam_owned.iter().map(|(f, i)| (f.as_str(), i.as_str())).collect();
    let ids: Vec<String> = (0..60).map(|j| format!("s{}", j)).collect();
    let bim_rows: Vec<(&str, &str, usize, &str, &str)> =
        ids.iter().enumerate().map(|(j, id)| ("1", id.as_str(), 1000 * (j + 1), "A", "C")).collect();
    let geno: Vec<Vec<u8>> = (0..60)
        .map(|_| (0..n).map(|s| if s >= n_ld && rng.next_f64() < 0.5 { 1 } else { [0u8, 2, 3][(rng.next_u64() % 3) as usize] }).collect())
        .collect();
    let prefix = dir.join("panel");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();

    for (k, expect_note) in [(10usize, false), (11usize, true)] {
        let prio_list = dir.join(format!("prio{}.txt", k));
        fs::write(&prio_list, (0..k).map(|i| format!("A{}\n", i)).collect::<String>()).unwrap();
        let out = dir.join(format!("out{}", k));
        let res = Command::new(ldprio_bin())
            .args([
                "--bfile", prefix.to_str().unwrap(),
                "--priority-samples", prio_list.to_str().unwrap(),
                "--ld-samples", ld_list.to_str().unwrap(),
                "--report",
                "--out", out.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&res.stderr);
        assert!(res.status.success(), "run with {} priority samples failed:\n{}", k, stderr);
        assert_eq!(stderr.contains("priority samples nominated"), expect_note, "K={}:\n{}", k, stderr);
        assert!(!stderr.contains("priority pool is"), "old pool warning must be gone");
        let html = fs::read_to_string(format!("{}.report.html", out.display())).unwrap();
        assert_eq!(html.contains("Choosing priority samples"), expect_note, "report note K={}", k);
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_autosome_num_duplicate_fam_ids_and_qc_report_wording() {
    let dir = temp_dir("autosome_num");
    let mut rng = Rng::new(11);
    let (n_ld, n_prio) = (40usize, 2usize);
    let n = n_ld + n_prio;
    let fam_owned: Vec<(String, String)> = (0..n)
        .map(|i| if i < n_ld { ("LD".to_string(), format!("M{}", i)) } else { ("ANC".to_string(), format!("A{}", i - n_ld)) })
        .collect();
    let fam_refs: Vec<(&str, &str)> = fam_owned.iter().map(|(f, i)| (f.as_str(), i.as_str())).collect();
    // Independent random SNPs on numeric chromosomes 1, 23, 25 and 38 (e.g. a dog panel)
    let chroms = ["1", "23", "25", "38"];
    let ids: Vec<String> = (0..40).map(|j| format!("c{}_s{}", chroms[j / 10], j)).collect();
    let bim_rows: Vec<(&str, &str, usize, &str, &str)> = ids
        .iter()
        .enumerate()
        .map(|(j, id)| (chroms[j / 10], id.as_str(), 1000 * (j + 1), "A", "C"))
        .collect();
    let geno: Vec<Vec<u8>> = (0..40)
        .map(|_| (0..n).map(|_| [0u8, 2, 3][(rng.next_u64() % 3) as usize]).collect())
        .collect();
    let prefix = dir.join("panel");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();
    let prio_list = dir.join("prio.txt");
    fs::write(&prio_list, "A0\nA1\n").unwrap();

    let run = |bfile: &Path, extra: &[&str], out: &Path| {
        let mut args: Vec<String> = vec![
            "--bfile".into(), bfile.to_str().unwrap().into(),
            "--priority-samples".into(), prio_list.to_str().unwrap().into(),
            "--ld-samples".into(), ld_list.to_str().unwrap().into(),
            "--r2".into(), "0.9".into(),
            "--out".into(), out.to_str().unwrap().into(),
        ];
        args.extend(extra.iter().map(|s| s.to_string()));
        Command::new(ldprio_bin()).args(&args).output().unwrap()
    };
    let kept_chroms = |out: &Path| -> Vec<String> {
        let mut c: Vec<String> = fs::read_to_string(out.with_extension("snplist"))
            .unwrap()
            .lines()
            .map(|id| id.split('_').next().unwrap().to_string())
            .collect();
        c.dedup();
        c
    };

    // Default: human autosomes only (chromosome 1 here; 23/25/38 dropped)
    let out = dir.join("default");
    let res = run(&prefix, &["--report"], &out);
    assert!(res.status.success(), "{}", String::from_utf8_lossy(&res.stderr));
    assert_eq!(kept_chroms(&out), vec!["c1"]);
    assert!(String::from_utf8_lossy(&res.stderr).contains("30 non-autosomal dropped"));
    // No QC -> report describes calls "in the input panel"
    let html = fs::read_to_string(format!("{}.report.html", out.display())).unwrap();
    assert!(html.contains("in the input panel") && !html.contains("passing LD-sample QC"));

    // --autosome-num 25 keeps 1, 23, 25 (but not 38); 38 keeps everything
    let out = dir.join("n25");
    assert!(run(&prefix, &["--autosome-num", "25"], &out).status.success());
    assert_eq!(kept_chroms(&out), vec!["c1", "c23", "c25"]);
    let out = dir.join("n38");
    assert!(run(&prefix, &["--autosome-num", "38", "--window-kb", "5"], &out).status.success());
    assert_eq!(kept_chroms(&out), vec!["c1", "c23", "c25", "c38"]);
    // Out-of-range values rejected
    assert!(!run(&prefix, &["--autosome-num", "0"], &dir.join("n0")).status.success());
    assert!(!run(&prefix, &["--autosome-num", "96"], &dir.join("n96")).status.success());

    // With QC -> report describes calls "among SNPs passing LD-sample QC"
    let out = dir.join("qc");
    assert!(run(&prefix, &["--maf", "0.01", "--report"], &out).status.success());
    let html = fs::read_to_string(format!("{}.report.html", out.display())).unwrap();
    assert!(html.contains("passing LD-sample QC") && !html.contains("in the input panel"));

    // Duplicate FID/IID row in the .fam is rejected (not silently resolved)
    let dup = dir.join("dup");
    let mut fam_dup = fam_refs.clone();
    fam_dup[5] = fam_dup[4];
    write_plink_fileset(&dup, &fam_dup, &bim_rows, &geno);
    let res = run(&dup, &[], &dir.join("dup_out"));
    assert!(!res.status.success());
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(stderr.contains("duplicate sample ID") && stderr.contains("LD M4"), "{}", stderr);

    // Malformed .bim line (<4 columns) is rejected loudly instead of silently skipped
    let bad_bim = dir.join("bad_bim");
    write_plink_fileset(&bad_bim, &fam_refs, &bim_rows, &geno);
    fs::write(bad_bim.with_extension("bim"), "1\tonly_two_cols\n").unwrap();
    let res = run(&bad_bim, &[], &dir.join("bad_bim_out"));
    assert!(!res.status.success());
    assert!(String::from_utf8_lossy(&res.stderr).contains("malformed .bim line"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_exclude_bed_boundaries_and_residual_ld_flag() {
    use ldprio::plink::read_bed_regions;

    let dir = temp_dir("exclude_bed");
    let n_ld = 40usize;
    let mut fam_owned = Vec::new();
    for i in 0..n_ld {
        fam_owned.push(("LD".to_string(), format!("M{}", i)));
    }
    fam_owned.push(("ANC".to_string(), "A0".to_string()));
    let fam_refs: Vec<(&str, &str)> = fam_owned
        .iter()
        .map(|(f, i)| (f.as_str(), i.as_str()))
        .collect();

    // Exact 0-based half-open BED boundary test: BED [1000, 2000) excludes 1001..=2000, keeps 1000 and 2001!
    let mut rng = Rng::new(2026);
    let bim_rows = [
        ("6", "s_at_start", 1000usize, "A", "C"),  // pos == start -> KEPT
        ("6", "s_start_p1", 1001usize, "A", "G"),  // start < pos <= end -> EXCLUDED
        ("6", "s_mid", 1500usize, "C", "T"),       // EXCLUDED
        ("6", "s_at_end", 2000usize, "G", "T"),    // pos == end -> EXCLUDED
        ("6", "s_end_p1", 2001usize, "A", "T"),    // pos > end -> KEPT
        ("8", "s_chr8_in", 5000usize, "A", "C"),   // chr8 [4000, 6000) -> EXCLUDED
        ("8", "s_chr8_out", 7000usize, "G", "C"),  // KEPT
    ];
    let mut geno = Vec::new();
    for _ in 0..bim_rows.len() {
        let mut row = Vec::with_capacity(n_ld + 1);
        for _ in 0..n_ld {
            row.push([0u8, 2, 3][rng.gen_range(3)]);
        }
        row.push(0);
        geno.push(row);
    }

    let prefix = dir.join("bed_panel");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();
    let prio_list = dir.join("prio.txt");
    fs::write(&prio_list, "A0\n").unwrap();

    // BED accepts both "6" and "chr8", skips chrX/chrM with warning, plus comments
    let bed_path = dir.join("regions.bed");
    fs::write(
        &bed_path,
        "#chrom\tstart\tend\tname\n6\t1000\t2000\tboundary_test\nchr8\t4000\t6000\tchr_prefix_test\nchrX\t100\t500\tx_skip\nMT\t1\t100\tmt_skip\n",
    )
    .unwrap();

    let out_prefix = dir.join("bed_out");
    let res = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--priority-samples", prio_list.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--exclude-bed", bed_path.to_str().unwrap(),
            "--residual-ld",
            "--report",
            "--out", out_prefix.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(res.status.success(), "exclude-bed run failed:\n{}", stderr);
    assert!(stderr.contains("4 SNPs excluded across 2 region(s)"), "{}", stderr);
    assert!(stderr.contains("skipped 2 non-autosomal/unplaced/zero-length region line(s)"), "{}", stderr);
    assert!(stderr.contains("residual LD (<= 1 Mb):"), "{}", stderr);

    let kept: Vec<String> = fs::read_to_string(out_prefix.with_extension("snplist"))
        .unwrap()
        .lines()
        .map(|s| s.to_string())
        .collect();
    assert_eq!(kept, vec!["s_at_start", "s_end_p1", "s_chr8_out"]);

    let html = fs::read_to_string(format!("{}.report.html", out_prefix.display())).unwrap();
    assert!(html.contains("Excluded BED regions"));
    assert!(html.contains("Residual LD"));

    // Unresolvable chromosome name must error
    let bad_bed = dir.join("bad.bed");
    fs::write(&bad_bed, "chrUnicorn\t100\t200\n").unwrap();
    assert!(read_bed_regions(&bad_bed, 22).is_err());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_ld_scan_decay_long_range_and_build_labels() {
    let dir = temp_dir("ld_scan_planted");
    let mut rng = Rng::new(4242);
    let n_ld = 120usize;
    let fam_owned: Vec<(String, String)> = (0..n_ld)
        .map(|i| ("LD".to_string(), format!("M{}", i)))
        .collect();
    let fam_refs: Vec<(&str, &str)> = fam_owned
        .iter()
        .map(|(f, i)| (f.as_str(), i.as_str()))
        .collect();

    // Build 3 chromosomes (chr1, chr2, chr6):
    // - chr1 & chr2: independent SNPs every 50 kb across 6 Mb (no long-range LD)
    // - chr6: 25 Mb..35 Mb every 50 kb, with a planted 2 Mb long-range LD block at 27.0-29.0 Mb
    //   (all SNPs in 27.0-29.0 Mb share a single common haplotype) plus ONE isolated noisy copy at 33.5 Mb
    let mut bim_owned: Vec<(String, String, usize, String, String)> = Vec::new();
    let mut geno: Vec<Vec<u8>> = Vec::new();

    let rand_snp = |rng: &mut Rng| -> Vec<u8> {
        (0..n_ld).map(|_| [0u8, 2, 3][rng.gen_range(3)]).collect()
    };

    for &chr in &["1", "2"] {
        for k in 0..120usize {
            let pos = (k + 1) * 50_000;
            bim_owned.push((chr.to_string(), format!("c{}_{}", chr, k), pos, "A".to_string(), "C".to_string()));
            geno.push(rand_snp(&mut rng));
        }
    }

    let planted_hap = rand_snp(&mut rng);
    for k in 0..200usize {
        let pos = 25_000_000 + k * 50_000;
        bim_owned.push(("6".to_string(), format!("c6_{}", k), pos, "A".to_string(), "G".to_string()));
        if (27_000_000..=29_000_000).contains(&pos) {
            geno.push(planted_hap.clone());
        } else if pos == 33_500_000 {
            // Single isolated noisy hit 4.5 Mb away: must NOT widen the flagged region to 33.5 Mb!
            geno.push(planted_hap.clone());
        } else {
            geno.push(rand_snp(&mut rng));
        }
    }

    let bim_rows: Vec<(&str, &str, usize, &str, &str)> = bim_owned
        .iter()
        .map(|(c, id, p, a1, a2)| (c.as_str(), id.as_str(), *p, a1.as_str(), a2.as_str()))
        .collect();

    let prefix = dir.join("scan_panel");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();

    // 1. Default --ld-scan (generic region_1 label, no --priority-samples required)
    let out_def = dir.join("scan_def");
    let res = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--ld-scan",
            "--scan-max-kb", "5000",
            "--out", out_def.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(res.status.success(), "--ld-scan failed:\n{}", stderr);

    let bed = fs::read_to_string(format!("{}.ldscan.regions.bed", out_def.display())).unwrap();
    let data_lines: Vec<&str> = bed.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).collect();
    assert_eq!(data_lines.len(), 1, "expected exactly 1 flagged region on chr6, got:\n{}", bed);
    let cols: Vec<&str> = data_lines[0].split('\t').collect();
    assert_eq!(cols[0], "6");
    let start: u64 = cols[1].parse().unwrap();
    let end: u64 = cols[2].parse().unwrap();
    assert!(start <= 27_000_000 && end >= 29_000_000, "region must cover planted block: {}..{}", start, end);
    assert!(end <= 30_000_000, "single noisy hit at 33.5 Mb must not widen region (end={})", end);
    assert_eq!(cols[3], "region_1", "default label must be generic region_1");

    // 2. With --annotate-build hg19, chr6:27-29 Mb is labelled MHC
    let out_hg19 = dir.join("scan_hg19");
    let res2 = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--ld-scan",
            "--annotate-build", "hg19",
            "--out", out_hg19.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(res2.status.success());
    let bed_hg19 = fs::read_to_string(format!("{}.ldscan.regions.bed", out_hg19.display())).unwrap();
    assert!(bed_hg19.contains("\tMHC\t"), "expected MHC label with --annotate-build hg19:\n{}", bed_hg19);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_ld_scan_structured_reference_warns_without_false_regions() {
    // Two strongly diverged populations (60 PopA + 60 PopB) -> high trans lambda (> 1.5),
    // structure warning emitted, and NO false long-range regions flagged from structure alone!
    let dir = temp_dir("ld_scan_struct");
    let mut rng = Rng::new(9090);
    let n_pop = 60usize;
    let n_ld = 2 * n_pop;
    let fam_owned: Vec<(String, String)> = (0..n_ld)
        .map(|i| ("LD".to_string(), format!("M{}", i)))
        .collect();
    let fam_refs: Vec<(&str, &str)> = fam_owned
        .iter()
        .map(|(f, i)| (f.as_str(), i.as_str()))
        .collect();

    let mut bim_owned: Vec<(String, String, usize, String, String)> = Vec::new();
    let mut geno: Vec<Vec<u8>> = Vec::new();

    for &chr in &["1", "2", "3"] {
        for k in 0..100usize {
            let pos = (k + 1) * 50_000;
            bim_owned.push((chr.to_string(), format!("c{}_{}", chr, k), pos, "A".to_string(), "C".to_string()));
            // PopA freq p1=0.15, PopB freq p2=0.85 -> unlinked SNPs correlate purely via population structure!
            let mut row = Vec::with_capacity(n_ld);
            for pop in 0..2 {
                let p = if pop == 0 { 15usize } else { 85usize };
                for _ in 0..n_pop {
                    let a1 = usize::from(rng.gen_range(100) < p);
                    let a2 = usize::from(rng.gen_range(100) < p);
                    let code = match a1 + a2 {
                        0 => 0u8,
                        1 => 2u8,
                        _ => 3u8,
                    };
                    row.push(code);
                }
            }
            geno.push(row);
        }
    }

    let bim_rows: Vec<(&str, &str, usize, &str, &str)> = bim_owned
        .iter()
        .map(|(c, id, p, a1, a2)| (c.as_str(), id.as_str(), *p, a1.as_str(), a2.as_str()))
        .collect();

    let prefix = dir.join("struct_panel");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();

    let out_prefix = dir.join("struct_scan");
    let res = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--ld-scan",
            "--r2", "0.4",
            "--out", out_prefix.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(res.status.success(), "structured scan failed:\n{}", stderr);
    assert!(
        stderr.contains("WARNING: LD reference is strongly structured"),
        "expected structure warning:\n{}",
        stderr
    );

    let bed = fs::read_to_string(format!("{}.ldscan.regions.bed", out_prefix.display())).unwrap();
    let data_lines: Vec<&str> = bed.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).collect();
    assert!(
        data_lines.is_empty(),
        "structure alone must not flag false long-range regions, got:\n{}",
        bed
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_ld_scan_known_decay_dstar_zero_hit_bound_and_min_max_kb() {
    // Plant 250 kb LD blocks on chr1 and chr2 (every SNP within a 250 kb block is identical,
    // independent across blocks) -> d* should recover ~250-300 kb, trans hits == 0 -> bound 3e-6,
    // and --scan-max-kb < 1000 must be rejected.
    let dir = temp_dir("ld_scan_decay_dstar");
    let mut rng = Rng::new(31415);
    let n_ld = 120usize;
    let fam_owned: Vec<(String, String)> = (0..n_ld)
        .map(|i| ("LD".to_string(), format!("M{}", i)))
        .collect();
    let fam_refs: Vec<(&str, &str)> = fam_owned
        .iter()
        .map(|(f, i)| (f.as_str(), i.as_str()))
        .collect();

    let mut bim_owned: Vec<(String, String, usize, String, String)> = Vec::new();
    let mut geno: Vec<Vec<u8>> = Vec::new();
    for &chr in &["1", "2"] {
        for blk in 0..24usize {
            let hap: Vec<u8> = (0..n_ld).map(|_| [0u8, 2, 3][rng.gen_range(3)]).collect();
            for sub in 0..10usize {
                let pos = blk * 250_000 + sub * 25_000 + 1_000;
                bim_owned.push((
                    chr.to_string(),
                    format!("c{}_b{}_{}", chr, blk, sub),
                    pos,
                    "A".to_string(),
                    "C".to_string(),
                ));
                geno.push(hap.clone());
            }
        }
    }
    let bim_rows: Vec<(&str, &str, usize, &str, &str)> = bim_owned
        .iter()
        .map(|(c, id, p, a1, a2)| (c.as_str(), id.as_str(), *p, a1.as_str(), a2.as_str()))
        .collect();

    let prefix = dir.join("decay_panel");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();

    // --scan-max-kb 1000 must error (needs 3500..=50000 for 3-5 Mb cis baseline and >= 1 Mb scan)
    let bad_res = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--ld-scan",
            "--scan-max-kb", "1000",
            "--out", dir.join("bad_max").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!bad_res.status.success());
    assert!(String::from_utf8_lossy(&bad_res.stderr).contains("between 3500 and 50000"));

    // Valid scan: should recover d* == 250 kb (blocks are 225 kb wide, 0 LD >= 250 kb)
    // and report 0-hit 95% bound < 3.0e-6.
    let out_ok = dir.join("decay_ok");
    let ok_res = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--ld-scan",
            "--out", out_ok.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&ok_res.stderr);
    assert!(ok_res.status.success(), "decay scan failed:\n{}", stderr);
    assert!(stderr.contains("< 3.0e-6 (0 hits; 95% bound)"), "{}", stderr);
    assert!(
        stderr.contains("--window-kb 250") || stderr.contains("--window-kb 300"),
        "expected d* in 250-300 kb for 250 kb planted blocks:\n{}",
        stderr
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_ld_scan_non_convergent_dstar_and_small_ld_warning() {
    // Plant 3 Mb LD blocks on chr1 & chr2 with 12 LD samples (< 30) ->
    // excess LD does NOT converge within 2 Mb, prints remaining tail & "Recommended: none",
    // and emits the < 30 LD-samples warning.
    let dir = temp_dir("ld_scan_nonconv");
    let mut rng = Rng::new(77889);
    let n_ld = 12usize;
    let fam_owned: Vec<(String, String)> = (0..n_ld)
        .map(|i| ("LD".to_string(), format!("M{}", i)))
        .collect();
    let fam_refs: Vec<(&str, &str)> = fam_owned
        .iter()
        .map(|(f, i)| (f.as_str(), i.as_str()))
        .collect();

    let mut bim_owned: Vec<(String, String, usize, String, String)> = Vec::new();
    let mut geno: Vec<Vec<u8>> = Vec::new();
    for &chr in &["1", "2"] {
        for blk in 0..3usize {
            // Non-constant haplotype across 12 samples
            let mut hap: Vec<u8> = (0..n_ld).map(|_| [0u8, 2, 3][rng.gen_range(3)]).collect();
            hap[0] = 0;
            hap[1] = 3;
            for sub in 0..60usize {
                let pos = blk * 3_500_000 + sub * 50_000 + 1_000;
                bim_owned.push((
                    chr.to_string(),
                    format!("c{}_b{}_{}", chr, blk, sub),
                    pos,
                    "A".to_string(),
                    "G".to_string(),
                ));
                geno.push(hap.clone());
            }
        }
    }
    let bim_rows: Vec<(&str, &str, usize, &str, &str)> = bim_owned
        .iter()
        .map(|(c, id, p, a1, a2)| (c.as_str(), id.as_str(), *p, a1.as_str(), a2.as_str()))
        .collect();

    let prefix = dir.join("nonconv_panel");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();

    let out_p = dir.join("nonconv_out");
    let res = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--ld-scan",
            "--out", out_p.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(res.status.success(), "nonconv scan failed:\n{}", stderr);
    assert!(stderr.contains("WARNING: LD is estimated from only 12 sample(s)"), "{}", stderr);
    assert!(stderr.contains("did NOT fall <= 0.01 per SNP"), "{}", stderr);
    assert!(stderr.contains("Recommended: none"), "{}", stderr);
    assert!(!stderr.contains("remaining = 0.0000"), "remaining tail must be non-zero:\n{}", stderr);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_ld_scan_single_chromosome_rejected() {
    let dir = temp_dir("ld_scan_one_chr");
    let mut rng = Rng::new(12345);
    let n_ld = 40usize;
    let fam_owned: Vec<(String, String)> = (0..n_ld)
        .map(|i| ("LD".to_string(), format!("M{}", i)))
        .collect();
    let fam_refs: Vec<(&str, &str)> = fam_owned
        .iter()
        .map(|(f, i)| (f.as_str(), i.as_str()))
        .collect();

    let mut bim_owned: Vec<(String, String, usize, String, String)> = Vec::new();
    let mut geno: Vec<Vec<u8>> = Vec::new();
    for k in 0..100usize {
        bim_owned.push(("1".to_string(), format!("s{}", k), (k + 1) * 50_000, "A".to_string(), "C".to_string()));
        geno.push((0..n_ld).map(|_| [0u8, 2, 3][rng.gen_range(3)]).collect());
    }
    let bim_rows: Vec<(&str, &str, usize, &str, &str)> = bim_owned
        .iter()
        .map(|(c, id, p, a1, a2)| (c.as_str(), id.as_str(), *p, a1.as_str(), a2.as_str()))
        .collect();

    let prefix = dir.join("one_chr");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();

    let res = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--ld-scan",
            "--out", dir.join("out").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!res.status.success());
    assert!(
        String::from_utf8_lossy(&res.stderr).contains("at least 2 autosomes"),
        "{}",
        String::from_utf8_lossy(&res.stderr)
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_ld_scan_short_chromosomes_full_coverage_note_and_bed_skips() {
    use ldprio::plink::read_bed_regions;

    let dir = temp_dir("ld_scan_short_chr");
    let mut rng = Rng::new(54321);
    let n_ld = 40usize;
    let fam_owned: Vec<(String, String)> = (0..n_ld)
        .map(|i| ("LD".to_string(), format!("M{}", i)))
        .collect();
    let fam_refs: Vec<(&str, &str)> = fam_owned
        .iter()
        .map(|(f, i)| (f.as_str(), i.as_str()))
        .collect();

    // 180 SNPs per chromosome (< default --window 200) -> full-coverage note, not "0 kb"
    let mut bim_owned: Vec<(String, String, usize, String, String)> = Vec::new();
    let mut geno: Vec<Vec<u8>> = Vec::new();
    for &chr in &["1", "2"] {
        for k in 0..180usize {
            bim_owned.push((chr.to_string(), format!("c{}_{}", chr, k), (k + 1) * 50_000, "A".to_string(), "T".to_string()));
            geno.push((0..n_ld).map(|_| [0u8, 2, 3][rng.gen_range(3)]).collect());
        }
    }
    let bim_rows: Vec<(&str, &str, usize, &str, &str)> = bim_owned
        .iter()
        .map(|(c, id, p, a1, a2)| (c.as_str(), id.as_str(), *p, a1.as_str(), a2.as_str()))
        .collect();

    let prefix = dir.join("short_chr");
    write_plink_fileset(&prefix, &fam_refs, &bim_rows, &geno);
    let ld_list = dir.join("ld.txt");
    fs::write(&ld_list, (0..n_ld).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();

    let out_p = dir.join("short_out");
    let res = Command::new(ldprio_bin())
        .args([
            "--bfile", prefix.to_str().unwrap(),
            "--ld-samples", ld_list.to_str().unwrap(),
            "--ld-scan",
            "--out", out_p.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);
    assert!(res.status.success(), "short chr scan failed:\n{}", stderr);
    assert!(stderr.contains("covers each chromosome in full"), "{}", stderr);
    assert!(!stderr.contains("spans a\n   median of 0 kb"), "{}", stderr);

    // Common BED quirks: header line, chrUn_*, *_random, hs37d5, and zero-length interval
    let bed_p = dir.join("quirky.bed");
    fs::write(
        &bed_p,
        "chrom\tstart\tend\tname\n\
         chr1\t1000\t2000\tkeep_me\n\
         chr1\t3000\t3000\tzero_len\n\
         chrUn_gl000220\t100\t500\tunplaced\n\
         chr1_random\t100\t500\trandom_contig\n\
         hs37d5\t100\t500\tdecoy\n",
    )
    .unwrap();
    let (regs, skipped) = read_bed_regions(&bed_p, 22).unwrap();
    assert_eq!(regs.len(), 1);
    assert_eq!(regs[0].name, "keep_me");
    assert_eq!(skipped, 4);

    let _ = fs::remove_dir_all(&dir);
}

/// Small two-chromosome panel with real LD: 40 diploid LD samples plus one priority sample.
/// Returns `(fam_rows, bim_rows as (chrom, id, bp), genotypes)`.
#[allow(clippy::type_complexity)]
fn safety_panel() -> (Vec<(String, String)>, Vec<(String, String, usize)>, Vec<Vec<u8>>) {
    let n_ld = 40usize;
    let mut fam: Vec<(String, String)> = (0..n_ld).map(|i| ("LD".into(), format!("M{}", i))).collect();
    fam.push(("ANC".into(), "A0".into()));
    let mut rng = Rng::new(777);
    let (mut bim, mut geno) = (Vec::new(), Vec::new());
    for chrom in 1..=2 {
        let mut row: Vec<u8> = (0..n_ld).map(|_| [0u8, 2, 3][rng.gen_range(3)]).collect();
        for i in 0..150usize {
            for g in row.iter_mut() {
                if rng.gen_range(10) == 0 {
                    *g = [0u8, 2, 3][rng.gen_range(3)];
                }
            }
            let mut full = row.clone();
            full.push(if i % 3 == 0 { 0 } else { 1 });
            geno.push(full);
            bim.push((chrom.to_string(), format!("c{}_{}", chrom, i), (i + 1) * 1000));
        }
    }
    (fam, bim, geno)
}

fn write_safety_panel(prefix: &Path, bim: &[(String, String, usize)], geno: &[Vec<u8>], fam: &[(String, String)]) {
    let f: Vec<(&str, &str)> = fam.iter().map(|(a, b)| (a.as_str(), b.as_str())).collect();
    let b: Vec<(&str, &str, usize, &str, &str)> = bim
        .iter()
        .map(|(c, id, bp)| (c.as_str(), id.as_str(), *bp, "A", "C"))
        .collect();
    write_plink_fileset(prefix, &f, &b, geno);
    let dir = prefix.parent().unwrap();
    fs::write(dir.join("ld.txt"), (0..40).map(|i| format!("M{}\n", i)).collect::<String>()).unwrap();
    fs::write(dir.join("prio.txt"), "A0\n").unwrap();
}

/// Run ldprio on `<dir>/<bfile>`; returns `(success, stderr)`.
fn run_safety(dir: &Path, bfile: &str, out: &str, extra: &[&str]) -> (bool, String) {
    let res = Command::new(ldprio_bin())
        .current_dir(dir)
        .args(["--bfile", bfile, "--out", out, "--priority-samples", "prio.txt", "--ld-samples", "ld.txt"])
        .args(extra)
        .output()
        .unwrap();
    (res.status.success(), String::from_utf8_lossy(&res.stderr).into_owned())
}

#[test]
fn test_unsorted_bim_rejected_in_variant_window() {
    let dir = temp_dir("unsorted_window");
    let (fam, mut bim, mut geno) = safety_panel();

    // No positions at all: order cannot be checked and is not needed for a variant window
    let nopos: Vec<_> = bim.iter().map(|(c, id, _)| (c.clone(), id.clone(), 0usize)).collect();
    write_safety_panel(&dir.join("nopos"), &nopos, &geno, &fam);
    let (ok, err) = run_safety(&dir, "nopos", "out_nopos", &[]);
    assert!(ok, "{}", err);

    write_safety_panel(&dir.join("sorted"), &bim, &geno, &fam);
    assert!(run_safety(&dir, "sorted", "out_sorted", &[]).0);

    bim.swap(10, 90);
    geno.swap(10, 90);
    write_safety_panel(&dir.join("unsorted"), &bim, &geno, &fam);
    let (ok, err) = run_safety(&dir, "unsorted", "out_unsorted", &[]);
    assert!(!ok);
    assert!(err.contains("--window needs the .bim sorted by position"), "{}", err);
    assert!(!dir.join("out_unsorted.snplist").exists());
    let _ = fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn test_make_bed_never_overwrites_linked_input() {
    let dir = temp_dir("linked_input");
    let (fam, bim, geno) = safety_panel();
    write_safety_panel(&dir.join("in"), &bim, &geno, &fam);
    for ext in ["bed", "bim", "fam"] {
        let input = dir.join(format!("in.{}", ext));
        let before = fs::read(&input).unwrap();
        for hard in [false, true] {
            let out = dir.join(format!("out.{}", ext));
            if hard {
                fs::hard_link(&input, &out).unwrap();
            } else {
                std::os::unix::fs::symlink(&input, &out).unwrap();
            }
            let (ok, err) = run_safety(&dir, "in", "out", &["--make-bed"]);
            assert!(!ok, "{} (hard link: {}) was not refused", ext, hard);
            assert!(err.contains("ERROR"), "{}", err);
            assert_eq!(fs::read(&input).unwrap(), before, "input .{} was modified", ext);
            fs::remove_file(&out).unwrap();
        }
    }
    assert!(run_safety(&dir, "in", "out", &["--make-bed"]).0);
    let _ = fs::remove_dir_all(&dir);
}

/// `/dev/full` accepts opens but fails every write, so an unflushed buffer would go unnoticed.
#[cfg(target_os = "linux")]
#[test]
fn test_failed_final_write_is_reported() {
    let dir = temp_dir("dev_full");
    let (fam, bim, geno) = safety_panel();
    write_safety_panel(&dir.join("in"), &bim, &geno, &fam);
    std::os::unix::fs::symlink("/dev/full", dir.join("a.snplist")).unwrap();
    let (ok, err) = run_safety(&dir, "in", "a", &[]);
    assert!(!ok && err.contains("ERROR: writing a.snplist"), "{}", err);
    for f in ["ldscan.txt", "ldscan.decay.tsv", "ldscan.regions.bed"] {
        let out = f.replace('.', "_");
        std::os::unix::fs::symlink("/dev/full", dir.join(format!("{}.{}", out, f))).unwrap();
        let (ok, err) = run_safety(&dir, "in", &out, &["--ld-scan"]);
        assert!(!ok && err.contains(&format!("ERROR: writing {}.{}", out, f)), "{}", err);
    }
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_step_warning_report_bed_count_and_scan_command_qc_flags() {
    let dir = temp_dir("step_report_scan");
    let (fam, mut bim, mut geno) = safety_panel();
    bim.push(("X".into(), "x1".into(), 5000));
    geno.push(geno[0].clone());
    write_safety_panel(&dir.join("in"), &bim, &geno, &fam);
    fs::write(dir.join("r.bed"), "1\t0\t20000\tr\n").unwrap();

    let (ok, err) = run_safety(&dir, "in", "o", &["--exclude-bed", "r.bed", "--report", "--step", "5"]);
    assert!(ok, "{}", err);
    assert!(err.contains("WARNING: --step 5 is ignored"), "{}", err);
    let html = fs::read_to_string(dir.join("o.report.html")).unwrap();
    assert!(html.contains("<dt>Non-autosomal SNPs dropped</dt><dd>1</dd>"));
    assert!(html.contains("After --exclude-bed") && html.contains("20 excluded"));

    let (ok, err) = run_safety(&dir, "in", "p", &[]);
    assert!(ok && !err.contains("--step"), "{}", err);

    // Two weakly linked chromosomes of 150 kb: the scan converges and prints both commands
    let (ok, _) = run_safety(&dir, "in", "s", &["--ld-scan", "--maf", "0.02", "--geno", "0.1", "--excess-het", "1e-9"]);
    assert!(ok);
    let txt = fs::read_to_string(dir.join("s.ldscan.txt")).unwrap();
    let line = |tag: &str| txt.lines().find(|l| l.trim_start().starts_with(tag)).unwrap_or("").to_string();
    assert!(line("ldprio  ").contains("--maf 0.02 --geno 0.1 --excess-het 1e-9"), "{}", txt);
    assert!(line("PLINK  ").contains("--maf 0.02 --geno 0.1"), "{}", txt);
    assert!(!line("PLINK  ").contains("excess-het"), "{}", txt);
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_exclude_bed_headers_and_extra_contigs() {
    use ldprio::plink::read_bed_regions;
    let dir = temp_dir("bed_headers");
    let p = dir.join("r.bed");
    for header in ["chrom\tchromStart\tchromEnd", "chr\tstart\tend", "# note\nCHR\tSTART\tEND"] {
        fs::write(&p, format!("{}\n1\t0\t100\n", header)).unwrap();
        let (r, skipped) = read_bed_regions(&p, 22).unwrap();
        assert_eq!((r.len(), skipped), (1, 0), "{}", header);
    }
    fs::write(&p, "1\t0\t100\nchrZ\t1\t9\nW\t1\t9\nNC_007605\t1\t9\nHLA-A*01:01\t1\t9\nchrUn_KN707606v1_decoy\t1\t9\n").unwrap();
    let (r, skipped) = read_bed_regions(&p, 22).unwrap();
    assert_eq!((r.len(), skipped), (1, 5));
    // A header anywhere but first, or a RefSeq autosome name, must still be an error
    for bad in ["1\t0\t100\nchr\tstart\tend\n", "NC_000001.11\t0\t100\n"] {
        fs::write(&p, bad).unwrap();
        assert!(read_bed_regions(&p, 22).is_err(), "{}", bad);
    }
    let _ = fs::remove_dir_all(&dir);
}
