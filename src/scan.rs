use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Write};

use rayon::prelude::*;

use crate::ld::LdMatrix;
use crate::plink::Variant;
use crate::report::fmt_int;

/// Human genome build for optional known long-range LD & pericentromeric region labels.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenomeBuild {
    Hg19,
    Hg38,
}

impl GenomeBuild {
    pub fn as_str(&self) -> &'static str {
        match self {
            GenomeBuild::Hg19 => "hg19",
            GenomeBuild::Hg38 => "hg38",
        }
    }
}

/// Configuration for `--ld-scan`.
#[derive(Debug, Clone)]
pub struct ScanConfig {
    pub r2_thresh: f64,
    pub current_window: Option<usize>,
    pub current_window_kb: Option<f64>,
    pub scan_max_kb: u64,
    pub scan_anchors: usize,
    pub annotate_build: Option<GenomeBuild>,
    pub n_trans_pairs: usize,
    /// QC flags used by the scan (e.g. ` --maf 0.01`), repeated in both suggested commands
    pub qc_flags: String,
    /// As `qc_flags`, for flags PLINK does not have (`--excess-het`)
    pub ldprio_only_flags: String,
}

impl Default for ScanConfig {
    fn default() -> Self {
        Self {
            r2_thresh: 0.4,
            current_window: Some(200),
            current_window_kb: None,
            scan_max_kb: 5_000,
            scan_anchors: 20_000,
            annotate_build: None,
            n_trans_pairs: 1_000_000,
            qc_flags: String::new(),
            ldprio_only_flags: String::new(),
        }
    }
}

/// Empirical inter-chromosomal background LD summary.
#[derive(Debug, Clone)]
pub struct BackgroundStats {
    pub pairs_tested: u64,
    pub lambda: f64,
    pub hits_at_thresh: u64,
    pub p0_raw: f64,
    pub p0_conservative: f64,
    pub grid_p0: Vec<(f64, f64)>, // (threshold, conservative p0)
    pub structure_warning: bool,
}

/// Distance-binned LD decay statistics.
#[derive(Debug, Clone)]
pub struct DecayBin {
    pub start_kb: u64,
    pub end_kb: u64,
    pub pairs_tested: u64,
    pub n_hits: u64,
    pub share: f64,
    pub excess: f64,
    pub excess_edges_per_snp: f64,
    pub p50: f64,
    pub p95: f64,
    pub p99: f64,
}

/// A flagged long-range LD region (0-based half-open BED coordinates).
#[derive(Debug, Clone)]
pub struct LongRangeRegion {
    pub chrom: u8,
    pub start: u64,
    pub end: u64,
    pub name: String,
    /// Unique long-range SNP pairs with r^2 >= threshold touching this region.
    pub n_pairs: u64,
    /// Distance-matched cis-null expected pair count.
    pub expected: f64,
    pub max_dist_kb: u64,
    pub max_r2: f64,
    pub n_snps: usize,
    pub n_priority_pool_snps: Option<usize>,
    pub min_p_val: f64,
    pub is_strong: bool,
}

/// Physical span summary of the user's current variant-count window.
#[derive(Debug, Clone, Copy)]
pub struct WindowSpanSummary {
    pub median_kb: f64,
    pub p25_kb: f64,
    pub p75_kb: f64,
    pub p05_kb: f64,
    pub p95_kb: f64,
    pub frac_reaching_dstar: f64,
}

/// Full result of `--ld-scan`.
#[derive(Debug, Clone)]
pub struct ScanResult {
    pub n_ld_samples: usize,
    pub n_snps: usize,
    pub r2_thresh: f64,
    pub current_window: Option<usize>,
    pub current_window_kb: Option<f64>,
    pub background: BackgroundStats,
    pub dstar_initial_kb: u64,
    pub dstar_kb: u64,
    pub dstar_converged: bool,
    pub tail_edges_at_dstar: f64,
    pub cis_plateau_rate: f64,
    pub cis_plateau_warning: bool,
    pub equiv_variant_window_95: usize,
    pub mean_partners_dstar: f64,
    pub chance_edges_per_snp: f64,
    pub chance_warning: bool,
    pub suggested_r2: Option<f64>,
    pub current_span: Option<WindowSpanSummary>,
    pub decay_bins: Vec<DecayBin>,
    /// Strong long-range LD regions (written to `.ldscan.regions.bed`).
    pub regions: Vec<LongRangeRegion>,
    /// Moderate long-range LD regions (reported in summary text only, not in BED).
    pub moderate_regions: Vec<LongRangeRegion>,
    /// Total post-QC SNPs falling inside strong BED regions.
    pub total_bed_snps: usize,
    /// Total priority-pool SNPs falling inside strong BED regions (if `--priority-samples` supplied).
    pub total_bed_priority_pool_snps: Option<usize>,
    /// QC flags to repeat in the suggested commands (see `ScanConfig`)
    pub qc_flags: String,
    pub ldprio_only_flags: String,
}

const THRESH_GRID: [f64; 7] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8];
const TAIL_EDGE_BUDGET: f64 = 0.01;
const BIN_BP: u64 = 500_000;
const MERGE_GAP_BP: u64 = 1_000_000;
const ANCHOR_SPACING_BP: u64 = 25_000;
const CHANCE_EDGE_WARN: f64 = 0.01;
const STRUCTURE_LAMBDA_WARN: f64 = 1.5;

/// Deterministic SplitMix64 PRNG (zero external dependencies).
#[derive(Clone)]
struct SplitMix64(u64);

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self(seed)
    }
    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    #[inline]
    fn gen_range(&mut self, upper: usize) -> usize {
        (self.next_u64() as usize) % upper
    }
}

/// Natural log of Gamma(x) via Lanczos approximation (accurate to ~1e-13 for x > 0).
fn ln_gamma(x: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = x - 1.0;
    let mut acc = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        acc += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + acc.ln()
}

/// Upper tail of Poisson(lambda): P(X >= k) = P(a = k, x = lambda) (regularized lower gamma).
pub fn poisson_upper_tail(k: u64, lambda: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if lambda <= 0.0 {
        return 0.0;
    }
    let a = k as f64;
    let x = lambda;
    let gln = ln_gamma(a);
    let max_iter = 500usize.max((a.sqrt().ceil() as usize).saturating_mul(20)).min(200_000);
    if x < a + 1.0 {
        let mut ap = a;
        let mut sum = 1.0 / a;
        let mut del = sum;
        for _ in 0..max_iter {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if del.abs() < sum.abs() * 1e-14 {
                break;
            }
        }
        let log_val = -x + a * x.ln() - gln;
        if log_val < -745.0 {
            0.0
        } else {
            (sum * log_val.exp()).clamp(0.0, 1.0)
        }
    } else {
        let fpmin = 1e-300_f64;
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / fpmin;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..=max_iter {
            let an = -(i as f64) * ((i as f64) - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < fpmin {
                d = fpmin;
            }
            c = b + an / c;
            if c.abs() < fpmin {
                c = fpmin;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-14 {
                break;
            }
        }
        let log_val = -x + a * x.ln() - gln;
        let q = if log_val < -745.0 {
            0.0
        } else {
            (log_val.exp() * h).clamp(0.0, 1.0)
        };
        (1.0 - q).clamp(0.0, 1.0)
    }
}

/// Group variant indices by chromosome, sorted by base-pair position.
fn group_by_chrom(variants: &[Variant]) -> Vec<Vec<usize>> {
    let n_chrom = 1 + variants.iter().map(|v| v.chrom as usize).max().unwrap_or(0);
    let mut by_chrom: Vec<Vec<usize>> = vec![Vec::new(); n_chrom];
    for (idx, v) in variants.iter().enumerate() {
        by_chrom[v.chrom as usize].push(idx);
    }
    for chr_list in &mut by_chrom {
        chr_list.sort_by_key(|&k| variants[k].pos);
    }
    by_chrom
}

/// Analysis 0: estimate empirical inter-chromosomal background LD from sampled trans pairs.
pub fn estimate_background(
    ld: &LdMatrix,
    variants: &[Variant],
    r2_thresh: f64,
    n_pairs: usize,
) -> BackgroundStats {
    let by_chrom = group_by_chrom(variants);
    let active_chrs: Vec<Vec<usize>> = by_chrom
        .into_iter()
        .map(|list| {
            list.into_iter()
                .filter(|&k| !ld.is_constant[k])
                .collect::<Vec<_>>()
        })
        .filter(|list| !list.is_empty())
        .collect();

    if active_chrs.len() < 2 || n_pairs == 0 {
        let grid_p0 = THRESH_GRID.iter().map(|&t| (t, 3e-6)).collect();
        return BackgroundStats {
            pairs_tested: 0,
            lambda: 1.0,
            hits_at_thresh: 0,
            p0_raw: 0.0,
            p0_conservative: 3e-6,
            grid_p0,
            structure_warning: false,
        };
    }

    let total_snps: usize = active_chrs.iter().map(|c| c.len()).sum();
    let mut flat_snps: Vec<(usize, usize)> = Vec::with_capacity(total_snps);
    for (ci, list) in active_chrs.iter().enumerate() {
        for &snp in list {
            flat_snps.push((ci, snp));
        }
    }

    const N_CHUNKS: usize = 16;
    let base_chunk = n_pairs / N_CHUNKS;
    let rem = n_pairs % N_CHUNKS;

    #[derive(Default)]
    struct BgAcc {
        tested: u64,
        sum_nr2: f64,
        hits_thresh: u64,
        hits_grid: [u64; 7],
    }

    let chunk_accs: Vec<BgAcc> = (0..N_CHUNKS)
        .into_par_iter()
        .map(|chunk_id| {
            let target = base_chunk + usize::from(chunk_id < rem);
            let mut rng = SplitMix64::new(
                0x517cc1b727220a95u64 ^ (chunk_id as u64 + 1).wrapping_mul(0x9e3779b97f4a7c15),
            );
            let mut local = BgAcc::default();
            let mut attempts = 0usize;
            let max_attempts = target.saturating_mul(10).max(1000);
            while (local.tested as usize) < target && attempts < max_attempts {
                attempts += 1;
                let (c1, s1) = flat_snps[rng.gen_range(total_snps)];
                let (c2, s2) = flat_snps[rng.gen_range(total_snps)];
                if c1 == c2 {
                    continue;
                }
                let Some((r2, n)) = ld.pair_r2(s1, s2) else {
                    continue;
                };
                local.tested += 1;
                local.sum_nr2 += (n as f64) * r2;
                if r2 >= r2_thresh {
                    local.hits_thresh += 1;
                }
                for (gi, &gt) in THRESH_GRID.iter().enumerate() {
                    if r2 >= gt {
                        local.hits_grid[gi] += 1;
                    }
                }
            }
            local
        })
        .collect();
    let mut acc = BgAcc::default();
    for b in chunk_accs {
        acc.tested += b.tested;
        acc.sum_nr2 += b.sum_nr2;
        acc.hits_thresh += b.hits_thresh;
        for i in 0..7 {
            acc.hits_grid[i] += b.hits_grid[i];
        }
    }

    if acc.tested == 0 {
        let grid_p0 = THRESH_GRID.iter().map(|&t| (t, 0.0)).collect();
        return BackgroundStats {
            pairs_tested: 0,
            lambda: 1.0,
            hits_at_thresh: 0,
            p0_raw: 0.0,
            p0_conservative: 0.0,
            grid_p0,
            structure_warning: false,
        };
    }
    let tested_f = acc.tested as f64;
    let lambda = acc.sum_nr2 / tested_f;
    let p0_raw = (acc.hits_thresh as f64) / tested_f;
    let p0_conservative = if acc.hits_thresh > 0 {
        p0_raw
    } else {
        3.0 / tested_f
    };
    let grid_p0 = THRESH_GRID
        .iter()
        .enumerate()
        .map(|(gi, &gt)| {
            let p = if acc.hits_grid[gi] > 0 {
                (acc.hits_grid[gi] as f64) / tested_f
            } else {
                3.0 / tested_f
            };
            (gt, p)
        })
        .collect();

    BackgroundStats {
        pairs_tested: acc.tested,
        lambda,
        hits_at_thresh: acc.hits_thresh,
        p0_raw,
        p0_conservative,
        grid_p0,
        structure_warning: lambda > STRUCTURE_LAMBDA_WARN,
    }
}

/// Build distance bin edges in kb: 25 kb up to 1000 kb, 100 kb up to 2000 kb, 250 kb beyond.
fn build_decay_bin_edges_kb(max_kb: u64) -> Vec<(u64, u64)> {
    let mut edges = Vec::new();
    let mut cur = 0u64;
    while cur < max_kb {
        let step = if cur < 1_000 {
            25
        } else if cur < 2_000 {
            100
        } else {
            250
        };
        let next = (cur + step).min(max_kb);
        edges.push((cur, next));
        cur = next;
    }
    edges
}

#[inline]
fn decay_bin_index(dist_bp: u64, max_kb: u64, n_bins: usize) -> Option<usize> {
    let kb = dist_bp / 1000;
    if kb >= max_kb {
        return None;
    }
    let idx = if kb < 1_000 {
        (kb / 25) as usize
    } else if kb < 2_000 {
        40 + ((kb - 1_000) / 100) as usize
    } else {
        50 + ((kb - 2_000) / 250) as usize
    };
    if idx < n_bins {
        Some(idx)
    } else {
        None
    }
}

const R2_HIST_BINS: usize = 1000;

#[derive(Clone)]
struct DecayBinAcc {
    pairs: u64,
    hits: u64,
    hist: Vec<u64>,
}

impl DecayBinAcc {
    fn new() -> Self {
        Self {
            pairs: 0,
            hits: 0,
            hist: vec![0u64; R2_HIST_BINS],
        }
    }
    fn merge(&mut self, other: &Self) {
        self.pairs += other.pairs;
        self.hits += other.hits;
        for (a, &b) in self.hist.iter_mut().zip(&other.hist) {
            *a += b;
        }
    }
    fn quantile(&self, q: f64) -> f64 {
        if self.pairs == 0 {
            return 0.0;
        }
        let target = ((self.pairs as f64) * q).ceil() as u64;
        let mut cum = 0u64;
        for (i, &c) in self.hist.iter().enumerate() {
            cum += c;
            if cum >= target {
                return (i as f64 + 0.5) / (R2_HIST_BINS as f64);
            }
        }
        1.0
    }
}

/// Deterministic reservoir/sorted sample of up to `k` indices from `0..n`.
fn sample_indices(n: usize, k: usize, seed: u64) -> Vec<usize> {
    if k >= n {
        return (0..n).collect();
    }
    let mut rng = SplitMix64::new(seed);
    let mut chosen: Vec<usize> = (0..k).collect();
    for i in k..n {
        let j = rng.gen_range(i + 1);
        if j < k {
            chosen[j] = i;
        }
    }
    chosen.sort_unstable();
    chosen
}

fn in_regions(v: &Variant, regions: &[LongRangeRegion]) -> bool {
    regions
        .iter()
        .any(|r| v.chrom == r.chrom && v.pos > r.start && v.pos <= r.end)
}

struct DecayOutput {
    bins: Vec<DecayBin>,
    per_chr_counts: Vec<Vec<(u64, u64)>>,
    per_chr_anchors: Vec<usize>,
}

/// Compute distance-binned LD decay curve, optionally excluding `excluded_regions`.
#[allow(clippy::too_many_arguments)]
fn compute_decay(
    ld: &LdMatrix,
    variants: &[Variant],
    by_chrom: &[Vec<usize>],
    max_kb: u64,
    n_anchors: usize,
    r2_thresh: f64,
    p0: f64,
    excluded_regions: &[LongRangeRegion],
) -> DecayOutput {
    let edges = build_decay_bin_edges_kb(max_kb);
    let n_bins = edges.len();
    let max_bp = max_kb * 1000;

    let mut candidates: Vec<(usize, usize)> = Vec::new();
    for (c, chr_list) in by_chrom.iter().enumerate() {
        for (idx_in_chr, &snp) in chr_list.iter().enumerate() {
            if !ld.is_constant[snp] && !in_regions(&variants[snp], excluded_regions) {
                candidates.push((c, idx_in_chr));
            }
        }
    }
    let picked = sample_indices(candidates.len(), n_anchors, 0x243f6a8885a308d3);
    let anchors: Vec<(usize, usize)> = picked.into_iter().map(|i| candidates[i]).collect();
    let n_anchors_used = anchors.len().max(1);

    let n_chrom = by_chrom.len();
    let mut per_chr_anchors = vec![0usize; n_chrom];
    for &(c, _) in &anchors {
        per_chr_anchors[c] += 1;
    }

    const CHUNK: usize = 256;
    let chunks: Vec<&[(usize, usize)]> = anchors.chunks(CHUNK).collect();

    let (global_acc, per_chr_counts) = chunks
        .par_iter()
        .map(|chunk| {
            let mut g_acc: Vec<DecayBinAcc> = (0..n_bins).map(|_| DecayBinAcc::new()).collect();
            let mut c_acc: Vec<Vec<(u64, u64)>> = vec![vec![(0u64, 0u64); n_bins]; n_chrom];
            for &(c, i) in *chunk {
                let chr_list = &by_chrom[c];
                let snp_u = chr_list[i];
                let pos_u = variants[snp_u].pos;
                for &snp_v in &chr_list[(i + 1)..] {
                    let dist = variants[snp_v].pos.saturating_sub(pos_u);
                    if dist >= max_bp {
                        break;
                    }
                    if ld.is_constant[snp_v] || in_regions(&variants[snp_v], excluded_regions) {
                        continue;
                    }
                    let Some(bi) = decay_bin_index(dist, max_kb, n_bins) else {
                        continue;
                    };
                    let Some((r2, _)) = ld.pair_r2(snp_u, snp_v) else {
                        continue;
                    };
                    let slot = &mut g_acc[bi];
                    slot.pairs += 1;
                    let hbin = ((r2 * R2_HIST_BINS as f64) as usize).min(R2_HIST_BINS - 1);
                    slot.hist[hbin] += 1;
                    c_acc[c][bi].0 += 1;
                    if r2 >= r2_thresh {
                        slot.hits += 1;
                        c_acc[c][bi].1 += 1;
                    }
                }
            }
            (g_acc, c_acc)
        })
        .reduce(
            || {
                (
                    (0..n_bins).map(|_| DecayBinAcc::new()).collect(),
                    vec![vec![(0u64, 0u64); n_bins]; n_chrom],
                )
            },
            |(mut g1, mut c1), (g2, c2)| {
                for (a, b) in g1.iter_mut().zip(&g2) {
                    a.merge(b);
                }
                for (chr_a, chr_b) in c1.iter_mut().zip(&c2) {
                    for (pa, pb) in chr_a.iter_mut().zip(chr_b) {
                        pa.0 += pb.0;
                        pa.1 += pb.1;
                    }
                }
                (g1, c1)
            },
        );

    let bins: Vec<DecayBin> = edges
        .iter()
        .zip(&global_acc)
        .map(|(&(start_kb, end_kb), acc)| {
            let share = if acc.pairs > 0 {
                (acc.hits as f64) / (acc.pairs as f64)
            } else {
                0.0
            };
            let excess = (share - p0).max(0.0);
            // Both upstream and downstream directions -> 2 * downstream partners per anchor * excess
            let excess_edges_per_snp = 2.0 * (acc.pairs as f64 / n_anchors_used as f64) * excess;
            DecayBin {
                start_kb,
                end_kb,
                pairs_tested: acc.pairs,
                n_hits: acc.hits,
                share,
                excess,
                excess_edges_per_snp,
                p50: acc.quantile(0.50),
                p95: acc.quantile(0.95),
                p99: acc.quantile(0.99),
            }
        })
        .collect();

    DecayOutput {
        bins,
        per_chr_counts,
        per_chr_anchors,
    }
}

/// Cumulative-tail d*: smallest distance (rounded up to 50 kb) where the sum of
/// expected excess linked edges per SNP across all bins beyond d* (up to `tail_cap_kb`)
/// is at most `TAIL_EDGE_BUDGET` (0.01). Returns `(dstar_kb, tail_edges_at_dstar, converged)`.
/// If the tail never falls <= budget within `tail_cap_kb`, returns `(tail_cap_kb, remaining_tail, false)`.
fn find_dstar_cumulative_tail(
    edges: &[(u64, u64)],
    counts: &[(u64, u64)],
    n_anchors: usize,
    p0: f64,
    tail_cap_kb: u64,
) -> Option<(u64, f64, bool)> {
    if n_anchors == 0 {
        return None;
    }
    let active_len = edges
        .iter()
        .take_while(|&&(s, _)| s < tail_cap_kb)
        .count();
    if active_len == 0 {
        return None;
    }
    let mut bin_edges = vec![0.0f64; active_len];
    let mut any_pairs = false;
    for i in 0..active_len {
        let (pairs, hits) = counts[i];
        if pairs > 0 {
            any_pairs = true;
            let share = (hits as f64) / (pairs as f64);
            let excess = (share - p0).max(0.0);
            if excess > 0.0 {
                let expected = (pairs as f64) * p0;
                // Only count bins significantly above baseline (p < 0.01) so sampling-noise
                // flicker around p0 in structured references cannot destabilise d*.
                if expected == 0.0 || poisson_upper_tail(hits, expected) < 0.01 {
                    bin_edges[i] = 2.0 * (pairs as f64 / n_anchors as f64) * excess;
                }
            }
        }
    }
    if !any_pairs {
        return None;
    }
    // Suffix sum: suffix[i] = sum_{j >= i} bin_edges[j] = expected residual edges beyond edges[i].start_kb
    let mut suffix = vec![0.0f64; active_len + 1];
    for i in (0..active_len).rev() {
        suffix[i] = suffix[i + 1] + bin_edges[i];
    }
    for i in 0..active_len {
        if suffix[i] <= TAIL_EDGE_BUDGET {
            let raw_kb = edges[i].0.max(50);
            let rounded = raw_kb.div_ceil(50) * 50;
            return Some((rounded, suffix[i], true));
        }
    }
    // Did not converge within tail_cap_kb: report cap and actual remaining tail in the last bin
    let last_kb = edges[active_len - 1].1.max(50);
    let rounded = last_kb.div_ceil(50) * 50;
    Some((rounded, suffix[active_len - 1], false))
}

/// Estimate the far-distance cis plateau rate from bins in `[3000 kb, max_kb]`
/// (or the last 40% of bins if `max_kb < 3500`), floored by `p0_raw`.
/// Captures flat long-range cis correlation from cryptic relatedness or recent shared ancestry.
fn estimate_cis_plateau(edges: &[(u64, u64)], counts: &[(u64, u64)], p0_raw: f64) -> f64 {
    let max_kb = edges.last().map(|&(_, e)| e).unwrap_or(5_000);
    let plateau_start_kb = if max_kb >= 3_500 { 3_000 } else { (max_kb * 3) / 5 };
    let mut rates: Vec<f64> = Vec::new();
    for (&(s, _), &(p, h)) in edges.iter().zip(counts) {
        if s >= plateau_start_kb && p >= 100 {
            rates.push((h as f64) / (p as f64));
        }
    }
    if rates.is_empty() {
        return p0_raw;
    }
    rates.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    rates[rates.len() / 2].max(p0_raw)
}

/// Build distance-matched empirical cis-null hit rate per decay bin using the median
/// across chromosomes (so localized long-range regions like MHC on chr6 cannot inflate
/// the null), floored by `max(p0_conservative, cis_plateau)`.
fn build_cis_null_rates(
    per_chr_counts: &[Vec<(u64, u64)>],
    n_bins: usize,
    floor_rate: f64,
) -> Vec<f64> {
    let mut rates = vec![floor_rate; n_bins];
    for (bi, rate_slot) in rates.iter_mut().enumerate() {
        let mut chr_rates: Vec<f64> = Vec::new();
        for chr in per_chr_counts.iter().skip(1) {
            let (p, h) = chr[bi];
            if p >= 100 {
                chr_rates.push((h as f64) / (p as f64));
            }
        }
        if !chr_rates.is_empty() {
            chr_rates.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let med = chr_rates[chr_rates.len() / 2];
            *rate_slot = med.max(floor_rate);
        }
    }
    rates
}

/// Known human long-range LD regions and centromere midpoints (bp) for optional labelling.
fn known_human_label(chrom: u8, start: u64, end: u64, build: GenomeBuild) -> Option<String> {
    let loci: &[(u8, u64, u64, &str)] = match build {
        GenomeBuild::Hg19 => &[
            (2, 135_000_000, 138_500_000, "LCT"),
            (6, 25_000_000, 34_500_000, "MHC"),
            (8, 7_000_000, 13_000_000, "8p23.1_inv"),
            (17, 43_000_000, 45_500_000, "17q21.31_inv"),
        ],
        GenomeBuild::Hg38 => &[
            (2, 134_500_000, 138_000_000, "LCT"),
            (6, 25_000_000, 34_500_000, "MHC"),
            (8, 7_000_000, 13_000_000, "8p23.1_inv"),
            (17, 45_000_000, 47_500_000, "17q21.31_inv"),
        ],
    };
    for &(c, s, e, name) in loci {
        if chrom == c && start < e && end > s {
            return Some(name.to_string());
        }
    }
    // Approximate human autosomal centromere intervals (hg19 / hg38) ± 3 Mb pericentromeric zone
    let centromeres: &[(u8, u64, u64)] = match build {
        GenomeBuild::Hg19 => &[
            (1, 121_500_000, 128_900_000),
            (2, 90_500_000, 96_800_000),
            (3, 87_900_000, 93_900_000),
            (4, 48_200_000, 52_700_000),
            (5, 46_100_000, 50_700_000),
            (6, 58_700_000, 63_300_000),
            (7, 58_000_000, 61_700_000),
            (8, 43_100_000, 48_100_000),
            (9, 47_300_000, 50_700_000),
            (10, 38_000_000, 42_300_000),
            (11, 51_600_000, 55_700_000),
            (12, 33_300_000, 38_200_000),
            (13, 16_000_000, 19_000_000),
            (14, 16_000_000, 19_000_000),
            (15, 17_000_000, 20_000_000),
            (16, 35_300_000, 46_400_000),
            (17, 22_200_000, 25_800_000),
            (18, 15_400_000, 19_000_000),
            (19, 24_400_000, 28_600_000),
            (20, 26_300_000, 30_000_000),
            (21, 11_200_000, 14_300_000),
            (22, 13_000_000, 16_500_000),
        ],
        GenomeBuild::Hg38 => &[
            (1, 122_000_000, 125_200_000),
            (2, 92_100_000, 94_100_000),
            (3, 90_700_000, 93_600_000),
            (4, 49_700_000, 51_700_000),
            (5, 46_400_000, 50_100_000),
            (6, 58_500_000, 59_900_000),
            (7, 58_100_000, 60_900_000),
            (8, 44_000_000, 45_900_000),
            (9, 43_200_000, 45_500_000),
            (10, 39_600_000, 41_600_000),
            (11, 51_000_000, 54_400_000),
            (12, 34_700_000, 37_200_000),
            (13, 16_000_000, 18_100_000),
            (14, 16_000_000, 18_200_000),
            (15, 17_000_000, 19_800_000),
            (16, 36_300_000, 38_300_000),
            (17, 22_800_000, 26_800_000),
            (18, 15_400_000, 20_900_000),
            (19, 24_400_000, 27_200_000),
            (20, 26_400_000, 30_100_000),
            (21, 10_800_000, 13_000_000),
            (22, 12_900_000, 15_100_000),
        ],
    };
    const PERI_PAD: u64 = 3_000_000;
    for &(c, cs, ce) in centromeres {
        if chrom == c && start < ce.saturating_add(PERI_PAD) && end > cs.saturating_sub(PERI_PAD) {
            return Some(format!("chr{}_pericentromeric", c));
        }
    }
    None
}

/// Assign unique names to regions: sequential `region_1, region_2, ...` for unlabelled
/// regions, and `_1, _2` suffixes when a known label appears more than once.
fn assign_unique_names(regions: &mut [LongRangeRegion], build: Option<GenomeBuild>) {
    let mut base_names: Vec<Option<String>> = regions
        .iter()
        .map(|r| build.and_then(|b| known_human_label(r.chrom, r.start, r.end, b)))
        .collect();

    let mut counts: HashMap<String, usize> = HashMap::new();
    for name in base_names.iter().flatten() {
        *counts.entry(name.clone()).or_insert(0) += 1;
    }

    let mut seen: HashMap<String, usize> = HashMap::new();
    let mut generic_idx = 0usize;
    for (r, bn) in regions.iter_mut().zip(base_names.drain(..)) {
        if let Some(base) = bn {
            if counts[&base] > 1 {
                let k = seen.entry(base.clone()).or_insert(0);
                *k += 1;
                r.name = format!("{}_{}", base, k);
            } else {
                r.name = base;
            }
        } else {
            generic_idx += 1;
            r.name = format!("region_{}", generic_idx);
        }
    }
}

/// Analysis 2: physically spaced anchor scan for long-range LD regions using the
/// distance-matched empirical cis-null. Returns `(strong_regions, moderate_regions)`.
#[allow(clippy::too_many_arguments)]
fn scan_long_range_regions(
    ld: &LdMatrix,
    variants: &[Variant],
    by_chrom: &[Vec<usize>],
    min_dist_bp: u64,
    max_dist_bp: u64,
    max_kb: u64,
    r2_thresh: f64,
    cis_null_rates: &[f64],
    annotate_build: Option<GenomeBuild>,
    priority_mask: Option<&[bool]>,
) -> (Vec<LongRangeRegion>, Vec<LongRangeRegion>) {
    if min_dist_bp >= max_dist_bp {
        return (Vec::new(), Vec::new());
    }

    let mut anchors: Vec<(usize, usize)> = Vec::new();
    for (c, chr_list) in by_chrom.iter().enumerate() {
        let mut last_pos: Option<u64> = None;
        for (i, &snp) in chr_list.iter().enumerate() {
            if ld.is_constant[snp] {
                continue;
            }
            let pos = variants[snp].pos;
            if last_pos.is_none_or(|lp| pos.saturating_sub(lp) >= ANCHOR_SPACING_BP) {
                anchors.push((c, i));
                last_pos = Some(pos);
            }
        }
    }

    let n_chrom = by_chrom.len();
    let n_decay_bins = cis_null_rates.len();
    let fallback_rate = *cis_null_rates.last().unwrap_or(&3e-6);
    let max_bin_per_chr: Vec<usize> = by_chrom
        .iter()
        .map(|chr_list| {
            chr_list
                .last()
                .map(|&k| (variants[k].pos.saturating_sub(1) / BIN_BP) as usize + 1)
                .unwrap_or(0)
        })
        .collect();

    #[derive(Clone, Default)]
    struct BinStat {
        pairs: u64,
        hits: u64,
        expected: f64,
        max_dist_bp: u64,
        max_r2: f64,
    }

    // Store unique hit pairs per chromosome: (bu, bv, dist_bp, r2)
    type HitPair = (usize, usize, u64, f64);

    const CHUNK: usize = 128;
    let chunks: Vec<&[(usize, usize)]> = anchors.chunks(CHUNK).collect();

    let (bin_stats, hit_pairs_by_chr): (Vec<Vec<BinStat>>, Vec<Vec<HitPair>>) = chunks
        .par_iter()
        .map(|chunk| {
            let mut local: Vec<Vec<BinStat>> = max_bin_per_chr
                .iter()
                .map(|&nb| vec![BinStat::default(); nb])
                .collect();
            let mut local_hits: Vec<Vec<HitPair>> = vec![Vec::new(); n_chrom];
            for &(c, i) in *chunk {
                let chr_list = &by_chrom[c];
                let snp_u = chr_list[i];
                let pos_u = variants[snp_u].pos;
                let bu = (pos_u.saturating_sub(1) / BIN_BP) as usize;
                let target_lo = pos_u.saturating_add(min_dist_bp);
                let j_start = chr_list[(i + 1)..]
                    .partition_point(|&k| variants[k].pos < target_lo)
                    + (i + 1);
                for &snp_v in &chr_list[j_start..] {
                    let dist = variants[snp_v].pos.saturating_sub(pos_u);
                    if dist > max_dist_bp {
                        break;
                    }
                    if ld.is_constant[snp_v] {
                        continue;
                    }
                    let Some((r2, _)) = ld.pair_r2(snp_u, snp_v) else {
                        continue;
                    };
                    let p_exp = decay_bin_index(dist, max_kb, n_decay_bins)
                        .map(|bi| cis_null_rates[bi])
                        .unwrap_or(fallback_rate);
                    let bv = (variants[snp_v].pos.saturating_sub(1) / BIN_BP) as usize;
                    local[c][bu].pairs += 1;
                    local[c][bu].expected += p_exp;
                    if bv != bu {
                        local[c][bv].pairs += 1;
                        local[c][bv].expected += p_exp;
                    }
                    if r2 >= r2_thresh {
                        local_hits[c].push((bu, bv, dist, r2));
                        local[c][bu].hits += 1;
                        if dist > local[c][bu].max_dist_bp {
                            local[c][bu].max_dist_bp = dist;
                        }
                        if r2 > local[c][bu].max_r2 {
                            local[c][bu].max_r2 = r2;
                        }
                        if bv != bu {
                            local[c][bv].hits += 1;
                            if dist > local[c][bv].max_dist_bp {
                                local[c][bv].max_dist_bp = dist;
                            }
                            if r2 > local[c][bv].max_r2 {
                                local[c][bv].max_r2 = r2;
                            }
                        }
                    }
                }
            }
            (local, local_hits)
        })
        .reduce(
            || {
                (
                    max_bin_per_chr
                        .iter()
                        .map(|&nb| vec![BinStat::default(); nb])
                        .collect(),
                    vec![Vec::new(); n_chrom],
                )
            },
            |(mut a, mut ha), (b, hb)| {
                for (ca, cb) in a.iter_mut().zip(&b) {
                    for (ba, bb) in ca.iter_mut().zip(cb) {
                        ba.pairs += bb.pairs;
                        ba.hits += bb.hits;
                        ba.expected += bb.expected;
                        if bb.max_dist_bp > ba.max_dist_bp {
                            ba.max_dist_bp = bb.max_dist_bp;
                        }
                        if bb.max_r2 > ba.max_r2 {
                            ba.max_r2 = bb.max_r2;
                        }
                    }
                }
                for (ca, cb) in ha.iter_mut().zip(hb) {
                    ca.extend(cb);
                }
                (a, ha)
            },
        );

    let n_tested_bins: usize = bin_stats
        .iter()
        .map(|chr| chr.iter().filter(|b| b.pairs > 0).count())
        .sum();
    if n_tested_bins == 0 {
        return (Vec::new(), Vec::new());
    }
    let alpha = 0.05 / (n_tested_bins as f64);
    let strong_alpha = alpha * 1e-3;

    let mut strong: Vec<LongRangeRegion> = Vec::new();
    let mut moderate: Vec<LongRangeRegion> = Vec::new();

    for c in 1..n_chrom {
        let chr_bins = &bin_stats[c];
        // Flagged bins: (bin_idx, hits, expected, p_val, max_dist_bp, max_r2)
        let mut flagged: Vec<(usize, u64, f64, f64, u64, f64)> = Vec::new();
        for (bi, st) in chr_bins.iter().enumerate() {
            if st.pairs == 0 || st.hits < 10 {
                continue;
            }
            let expected = st.expected;
            if (st.hits as f64) <= expected * 3.0 {
                continue;
            }
            let p_val = poisson_upper_tail(st.hits, expected);
            if p_val < alpha {
                flagged.push((bi, st.hits, expected, p_val, st.max_dist_bp, st.max_r2));
            }
        }
        if flagged.is_empty() {
            continue;
        }

        let mut idx = 0usize;
        while idx < flagged.len() {
            let first_bi = flagged[idx].0;
            let mut last_bi = first_bi;
            let mut n_bins_in_region = 1usize;
            let mut sum_bin_hits = flagged[idx].1;
            let mut sum_bin_exp = flagged[idx].2;
            let mut min_p = flagged[idx].3;
            let mut max_dist = flagged[idx].4;
            let mut max_r2 = flagged[idx].5;
            idx += 1;

            while idx < flagged.len() {
                let next_bi = flagged[idx].0;
                let prev_end = (last_bi as u64 + 1) * BIN_BP;
                let next_start = (next_bi as u64) * BIN_BP;
                if next_start.saturating_sub(prev_end) < MERGE_GAP_BP {
                    last_bi = next_bi;
                    n_bins_in_region += 1;
                    sum_bin_hits += flagged[idx].1;
                    sum_bin_exp += flagged[idx].2;
                    if flagged[idx].3 < min_p {
                        min_p = flagged[idx].3;
                    }
                    if flagged[idx].4 > max_dist {
                        max_dist = flagged[idx].4;
                    }
                    if flagged[idx].5 > max_r2 {
                        max_r2 = flagged[idx].5;
                    }
                    idx += 1;
                } else {
                    break;
                }
            }

            // Drop single-bin regions unless strongly significant
            if n_bins_in_region == 1 && !(min_p < strong_alpha && sum_bin_hits >= 20) {
                continue;
            }

            // Exact unique pair count touching [first_bi..=last_bi] (no double-counting!)
            let mut unique_pairs = 0u64;
            for &(bu, bv, _, _) in &hit_pairs_by_chr[c] {
                let u_in = bu >= first_bi && bu <= last_bi;
                let v_in = bv >= first_bi && bv <= last_bi;
                if u_in || v_in {
                    unique_pairs += 1;
                }
            }
            // Scale expected proportionally to deduplication factor so fold enrichment is exact
            let dedup_ratio = if sum_bin_hits > 0 {
                (unique_pairs as f64) / (sum_bin_hits as f64)
            } else {
                1.0
            };
            let expected_pairs = sum_bin_exp * dedup_ratio;

            let start = (first_bi as u64) * BIN_BP;
            let end = (last_bi as u64 + 1) * BIN_BP;

            let mut n_snps = 0usize;
            let mut n_prio = 0usize;
            for &snp in &by_chrom[c] {
                let pos = variants[snp].pos;
                if pos > start && pos <= end {
                    n_snps += 1;
                    if let Some(pm) = priority_mask {
                        if pm[snp] {
                            n_prio += 1;
                        }
                    }
                }
            }

            let fold = if expected_pairs > 0.0 {
                (unique_pairs as f64) / expected_pairs
            } else {
                f64::INFINITY
            };
            let is_strong = (unique_pairs >= 50 && fold >= 5.0)
                || (n_bins_in_region >= 2 && unique_pairs >= 25 && fold >= 5.0);

            let reg = LongRangeRegion {
                chrom: c as u8,
                start,
                end,
                name: String::new(),
                n_pairs: unique_pairs,
                expected: expected_pairs,
                max_dist_kb: max_dist / 1000,
                max_r2,
                n_snps,
                n_priority_pool_snps: priority_mask.map(|_| n_prio),
                min_p_val: min_p,
                is_strong,
            };
            if is_strong {
                strong.push(reg);
            } else {
                moderate.push(reg);
            }
        }
    }

    assign_unique_names(&mut strong, annotate_build);
    assign_unique_names(&mut moderate, annotate_build);

    (strong, moderate)
}

fn percentile_f64(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let idx = (((sorted.len() - 1) as f64) * q).round() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

fn percentile_usize(sorted: &[usize], q: f64) -> usize {
    if sorted.is_empty() {
        return 0;
    }
    let idx = (((sorted.len() - 1) as f64) * q).round() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

/// Run the complete `--ld-scan` pipeline (Analyses 0–4).
/// Requires at least 2 autosomes with polymorphic SNPs to estimate inter-chromosomal background.
pub fn run_ld_scan(
    ld: &LdMatrix,
    variants: &[Variant],
    n_ld_samples: usize,
    cfg: &ScanConfig,
    priority_mask: Option<&[bool]>,
) -> Result<ScanResult, String> {
    let by_chrom = group_by_chrom(variants);
    let n_poly_chrs = by_chrom
        .iter()
        .skip(1)
        .filter(|list| list.iter().any(|&k| !ld.is_constant[k]))
        .count();
    if n_poly_chrs < 2 {
        return Err(
            "ERROR: --ld-scan requires at least 2 autosomes with polymorphic SNPs to estimate inter-chromosomal background LD".to_string(),
        );
    }

    // 0. Empirical inter-chromosomal background
    let background = estimate_background(ld, variants, cfg.r2_thresh, cfg.n_trans_pairs);
    if background.pairs_tested == 0 {
        return Err(
            "ERROR: --ld-scan found 0 testable inter-chromosomal SNP pairs in --ld-samples".to_string(),
        );
    }

    // 1. Initial LD decay, far-distance cis plateau, & per-chromosome median d*_0
    let edges = build_decay_bin_edges_kb(cfg.scan_max_kb);
    let init_decay = compute_decay(
        ld,
        variants,
        &by_chrom,
        cfg.scan_max_kb,
        cfg.scan_anchors,
        cfg.r2_thresh,
        background.p0_raw,
        &[],
    );
    let init_g_counts: Vec<(u64, u64)> = init_decay
        .bins
        .iter()
        .map(|b| (b.pairs_tested, b.n_hits))
        .collect();
    let init_cis_plateau = estimate_cis_plateau(&edges, &init_g_counts, background.p0_raw);

    let tail_cap_kb = cfg.scan_max_kb.min(2_000);
    let mut chr_dstars: Vec<u64> = (1..by_chrom.len())
        .filter_map(|c| {
            find_dstar_cumulative_tail(
                &edges,
                &init_decay.per_chr_counts[c],
                init_decay.per_chr_anchors[c],
                init_cis_plateau,
                tail_cap_kb,
            )
            .map(|(d, _, _)| d)
        })
        .collect();
    chr_dstars.sort_unstable();
    let total_init_anchors: usize = init_decay.per_chr_anchors.iter().sum();
    let dstar_initial_kb = if !chr_dstars.is_empty() {
        chr_dstars[chr_dstars.len() / 2]
    } else {
        find_dstar_cumulative_tail(
            &edges,
            &init_g_counts,
            total_init_anchors,
            init_cis_plateau,
            tail_cap_kb,
        )
        .map(|(d, _, _)| d)
        .unwrap_or(500)
    };

    // 2. Long-range LD regions (fixed 1 Mb floor to scan_max_kb, decoupled from d*_0)
    let cis_floor = background.p0_conservative.max(init_cis_plateau);
    let cis_null_rates = build_cis_null_rates(&init_decay.per_chr_counts, edges.len(), cis_floor);
    let min_long_bp = 1_000_000u64;
    let max_long_bp = cfg.scan_max_kb * 1000;
    let (raw_regions, raw_moderate) = scan_long_range_regions(
        ld,
        variants,
        &by_chrom,
        min_long_bp,
        max_long_bp,
        cfg.scan_max_kb,
        cfg.r2_thresh,
        &cis_null_rates,
        cfg.annotate_build,
        priority_mask,
    );

    // Check slow-decay withholding rule BEFORE computing final d* so that when regions
    // are withheld (.ldscan.regions.bed is empty), d* is computed without excluding them.
    let init_cis_warning =
        init_cis_plateau > background.p0_conservative * 1.5 && init_cis_plateau >= 2e-5;
    let (regions, moderate_regions) = if init_cis_warning {
        let mut all_mod = raw_regions;
        all_mod.extend(raw_moderate);
        all_mod.sort_by_key(|r| (r.chrom, r.start, r.end));
        assign_unique_names(&mut all_mod, cfg.annotate_build);
        (Vec::new(), all_mod)
    } else {
        (raw_regions, raw_moderate)
    };

    // 3. Final decay curve & cumulative-tail d* (excluding ONLY regions written to .ldscan.regions.bed)
    let final_decay = if regions.is_empty() {
        init_decay
    } else {
        compute_decay(
            ld,
            variants,
            &by_chrom,
            cfg.scan_max_kb,
            cfg.scan_anchors,
            cfg.r2_thresh,
            background.p0_raw,
            &regions,
        )
    };
    let final_anchors: usize = final_decay.per_chr_anchors.iter().sum();
    let final_counts: Vec<(u64, u64)> = final_decay
        .bins
        .iter()
        .map(|b| (b.pairs_tested, b.n_hits))
        .collect();
    let cis_plateau_rate = estimate_cis_plateau(&edges, &final_counts, background.p0_raw);
    let cis_plateau_warning = init_cis_warning
        || (cis_plateau_rate > background.p0_conservative * 1.5 && cis_plateau_rate >= 2e-5);
    let (dstar_kb, tail_edges_at_dstar, dstar_converged) = find_dstar_cumulative_tail(
        &edges,
        &final_counts,
        final_anchors,
        cis_plateau_rate,
        tail_cap_kb,
    )
    .unwrap_or((tail_cap_kb, 0.0, false));
    let dstar_bp = dstar_kb * 1000;

    // Align decay_bins excess columns with the exact cis_plateau_rate baseline used for d*
    let mut final_bins = final_decay.bins;
    let final_anchors_f = final_anchors.max(1) as f64;
    for b in &mut final_bins {
        b.excess = (b.share - cis_plateau_rate).max(0.0);
        b.excess_edges_per_snp = 2.0 * (b.pairs_tested as f64 / final_anchors_f) * b.excess;
    }

    // Physical span of user's current variant-count window + variant count reaching d*
    let mut cur_spans_kb: Vec<f64> = Vec::new();
    let mut reaching_dstar = 0usize;
    let mut snps_within_dstar: Vec<usize> = Vec::new();
    let mut total_downstream_dstar: u64 = 0;

    let w_step = cfg.current_window.map(|w| w.saturating_sub(1)).unwrap_or(0);
    for chr_list in &by_chrom {
        let len = chr_list.len();
        if len < 2 {
            continue;
        }
        let mut right = 0usize;
        for (i, &snp_u) in chr_list.iter().enumerate() {
            let pos_u = variants[snp_u].pos;
            if w_step > 0 && i + w_step < len {
                let span_bp = variants[chr_list[i + w_step]].pos.saturating_sub(pos_u);
                cur_spans_kb.push((span_bp as f64) / 1000.0);
                if span_bp >= dstar_bp {
                    reaching_dstar += 1;
                }
            }
            if right < i + 1 {
                right = i + 1;
            }
            while right < len && variants[chr_list[right]].pos.saturating_sub(pos_u) < dstar_bp {
                right += 1;
            }
            let cnt = right - (i + 1);
            snps_within_dstar.push(cnt);
            total_downstream_dstar += cnt as u64;
        }
    }
    cur_spans_kb.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    snps_within_dstar.sort_unstable();

    let current_span = if cfg.current_window.is_some() && !cur_spans_kb.is_empty() {
        Some(WindowSpanSummary {
            median_kb: percentile_f64(&cur_spans_kb, 0.50),
            p25_kb: percentile_f64(&cur_spans_kb, 0.25),
            p75_kb: percentile_f64(&cur_spans_kb, 0.75),
            p05_kb: percentile_f64(&cur_spans_kb, 0.05),
            p95_kb: percentile_f64(&cur_spans_kb, 0.95),
            frac_reaching_dstar: (reaching_dstar as f64) / (cur_spans_kb.len() as f64),
        })
    } else {
        None
    };
    let equiv_variant_window_95 = percentile_usize(&snps_within_dstar, 0.95) + 1;

    // 4. Background-calibrated chance-edge warning
    let mean_partners_dstar = if snps_within_dstar.is_empty() {
        0.0
    } else {
        2.0 * (total_downstream_dstar as f64) / (snps_within_dstar.len() as f64)
    };
    let chance_edges_per_snp = mean_partners_dstar * background.p0_conservative;
    let chance_warning = chance_edges_per_snp > CHANCE_EDGE_WARN;
    let suggested_r2 = background
        .grid_p0
        .iter()
        .find(|&&(_, p)| mean_partners_dstar * p <= CHANCE_EDGE_WARN)
        .map(|&(t, _)| t);

    let total_bed_snps: usize = regions.iter().map(|r| r.n_snps).sum();
    let total_bed_priority_pool_snps: Option<usize> = priority_mask.map(|_| {
        regions
            .iter()
            .filter_map(|r| r.n_priority_pool_snps)
            .sum()
    });

    Ok(ScanResult {
        n_ld_samples,
        n_snps: variants.len(),
        r2_thresh: cfg.r2_thresh,
        current_window: cfg.current_window,
        current_window_kb: cfg.current_window_kb,
        background,
        dstar_initial_kb,
        dstar_kb,
        dstar_converged,
        tail_edges_at_dstar,
        cis_plateau_rate,
        cis_plateau_warning,
        equiv_variant_window_95,
        mean_partners_dstar,
        chance_edges_per_snp,
        chance_warning,
        suggested_r2,
        current_span,
        decay_bins: final_bins,
        regions,
        moderate_regions,
        total_bed_snps,
        total_bed_priority_pool_snps,
        qc_flags: cfg.qc_flags.clone(),
        ldprio_only_flags: cfg.ldprio_only_flags.clone(),
    })
}

/// Format the human-readable summary (`<out>.ldscan.txt` and stderr).
pub fn format_scan_summary(res: &ScanResult, out_prefix: &str) -> String {
    let mut s = String::new();
    s.push_str(&format!(
        "ldprio --ld-scan summary ({} reference samples, {} post-QC SNPs, r^2 >= {})\n\n",
        fmt_int(res.n_ld_samples),
        fmt_int(res.n_snps),
        res.r2_thresh
    ));

    // ---- 1. Recommended pruning command (answer first) ----------------------
    s.push_str("1. Recommended pruning command\n");
    let dstar_caveat = if res.background.structure_warning {
        format!(
            " [UNRELIABLE: strongly structured reference, lambda = {:.2}]",
            res.background.lambda
        )
    } else {
        String::new()
    };
    if !res.dstar_converged {
        s.push_str(&format!(
            "   Recommended: none (linked pairs did NOT fall <= {} per SNP within {} kb; remaining = {:.4}){}\n",
            TAIL_EDGE_BUDGET, res.dstar_kb, res.tail_edges_at_dstar, dstar_caveat
        ));
        s.push_str("   Consider a larger or more homogeneous --ld-samples reference.\n");
    } else {
        let bed_flag = if !res.regions.is_empty() {
            format!("--exclude-bed {}.ldscan.regions.bed ", out_prefix)
        } else {
            String::new()
        };
        s.push_str(&format!(
            "   ldprio  {}--window-kb {} --r2 {}{}{}{}\n",
            bed_flag, res.dstar_kb, res.r2_thresh, res.qc_flags, res.ldprio_only_flags, dstar_caveat
        ));
        s.push_str(&format!(
            "   PLINK   --indep-pairwise {}kb 1 {}{}\n\n",
            res.dstar_kb, res.r2_thresh, res.qc_flags
        ));
        s.push_str(&format!(
            "   Why {} kb: beyond {} kb, fewer than {} linked pairs per SNP remain (est. {:.4}).\n",
            res.dstar_kb, res.dstar_kb, TAIL_EDGE_BUDGET, res.tail_edges_at_dstar
        ));
    }

    if let Some(w) = res.current_window {
        if let Some(span) = res.current_span {
            s.push_str(&format!(
                "   Current --window {} spans a median of {:.0} kb [IQR {:.0}-{:.0} kb; 5-95% {:.0}-{:.0} kb]\n   and reaches {} kb at {:.1}% of sites (~{} SNPs needed for 95% coverage).\n",
                w,
                span.median_kb,
                span.p25_kb,
                span.p75_kb,
                span.p05_kb,
                span.p95_kb,
                res.dstar_kb,
                100.0 * span.frac_reaching_dstar,
                fmt_int(res.equiv_variant_window_95)
            ));
        } else {
            s.push_str(&format!(
                "   Current --window {} covers each chromosome in full (fewer than {} SNPs per chromosome).\n",
                w, w
            ));
        }
    } else if let Some(kb) = res.current_window_kb {
        s.push_str(&format!(
            "   Your --window-kb {:.0} is {} the recommended {} kb (~{} SNPs needed for 95% coverage).\n",
            kb,
            if kb >= res.dstar_kb as f64 { "at or above" } else { "below" },
            res.dstar_kb,
            fmt_int(res.equiv_variant_window_95)
        ));
    }
    s.push('\n');

    // ---- 2. Reference quality check -----------------------------------------
    let ref_status = if res.background.structure_warning || res.chance_warning {
        "WARNING"
    } else if res.cis_plateau_warning {
        "NOTE"
    } else {
        "OK"
    };
    s.push_str(&format!("2. Reference quality check: {}\n", ref_status));
    let p0_tag = if res.background.hits_at_thresh == 0 {
        format!("< {:.1e} (0 hits; 95% bound)", res.background.p0_conservative)
    } else {
        format!("{:.2e}", res.background.p0_raw)
    };
    s.push_str(&format!(
        "   Unlinked SNPs ({} pairs on different chromosomes): inflation lambda = {:.2}; false-LD rate = {}\n",
        fmt_int(res.background.pairs_tested as usize),
        res.background.lambda,
        p0_tag
    ));
    if res.background.structure_warning {
        s.push_str(
            "   WARNING: LD reference is strongly structured; unlinked SNPs are correlated,\n   and long-range LD regions (e.g. MHC) are detected best in homogeneous references.\n   Consider a more homogeneous --ld-samples reference.\n",
        );
    }
    if res.cis_plateau_warning {
        s.push_str(&format!(
            "   NOTE: Slow LD decay beyond 1 Mb (3-5 Mb cis rate = {:.2e} vs trans background);\n   reference may be admixed or contain relatives. Consider a more homogeneous reference\n   before applying an exclusion BED.\n",
            res.cis_plateau_rate
        ));
    }
    if res.chance_warning {
        let severity = if res.chance_edges_per_snp <= 0.02 {
            "slightly above"
        } else {
            "well above"
        };
        s.push_str(&format!(
            "   Expected false-LD pairs at {} kb: {:.3} per SNP (WARNING: {} 0.01 target)\n",
            res.dstar_kb, res.chance_edges_per_snp, severity
        ));
        if res.background.structure_warning {
            s.push_str("   Primary fix: use a more homogeneous LD reference.\n");
        }
        if let Some(t_sug) = res.suggested_r2 {
            s.push_str(&format!(
                "   Or raise --r2 to {} to keep false-LD pairs <= 0.01 (at current {} kb).\n",
                t_sug, res.dstar_kb
            ));
        } else {
            s.push_str("   Reference is too small or structured to keep false-LD pairs <= 0.01 even at r^2 0.8.\n");
        }
    } else {
        s.push_str(&format!(
            "   Expected false-LD pairs at {} kb: {:.4} per SNP (OK; target <= 0.01)\n",
            res.dstar_kb, res.chance_edges_per_snp
        ));
    }
    s.push('\n');

    // ---- 3. Long-range LD regions (> 1 Mb) ----------------------------------
    s.push_str("3. Long-range LD regions (> 1 Mb)\n");
    let total_prio_note = match res.total_bed_priority_pool_snps {
        Some(p) => format!(", {} priority-pool SNPs", fmt_int(p)),
        None => String::new(),
    };
    if res.regions.is_empty() {
        if res.cis_plateau_warning && !res.moderate_regions.is_empty() {
            let n_strong_tier = res.moderate_regions.iter().filter(|r| r.is_strong).count();
            let n_mod_tier = res.moderate_regions.len() - n_strong_tier;
            s.push_str(&format!(
                "   0 regions written to {}.ldscan.regions.bed (withheld due to slow LD decay).\n",
                out_prefix
            ));
            s.push_str(&format!(
                "   {} candidate regions ({} strong-tier, {} moderate) were withheld; use a more homogeneous --ld-samples reference.\n",
                res.moderate_regions.len(),
                n_strong_tier,
                n_mod_tier
            ));
        } else {
            s.push_str("   0 strong regions flagged.\n");
        }
    } else {
        let prov = if res.background.structure_warning {
            " [PROVISIONAL: strongly structured reference]"
        } else {
            ""
        };
        s.push_str(&format!(
            "   {} strong regions written to {}.ldscan.regions.bed ({} SNPs, {:.2}% of panel{}){}\n",
            res.regions.len(),
            out_prefix,
            fmt_int(res.total_bed_snps),
            100.0 * (res.total_bed_snps as f64) / (res.n_snps.max(1) as f64),
            total_prio_note,
            prov
        ));
        // Show top 8 regions by pair count so the terminal summary stays concise
        let mut ranked: Vec<&LongRangeRegion> = res.regions.iter().collect();
        ranked.sort_by(|a, b| b.n_pairs.cmp(&a.n_pairs).then_with(|| a.chrom.cmp(&b.chrom)));
        let show_n = ranked.len().min(8);
        s.push_str(&format!(
            "   Top {} by linked pairs (full sorted list in BED):\n",
            show_n
        ));
        for r in ranked.iter().take(show_n) {
            let prio_str = match r.n_priority_pool_snps {
                Some(p) => format!("; {} priority-pool SNPs", fmt_int(p)),
                None => String::new(),
            };
            s.push_str(&format!(
                "     chr{}:{:.1}-{:.1} Mb  {:<24} {:>5} pairs ({:.1} exp)  {:>6} SNPs{}\n",
                r.chrom,
                (r.start as f64) / 1e6,
                (r.end as f64) / 1e6,
                r.name,
                fmt_int(r.n_pairs as usize),
                r.expected,
                fmt_int(r.n_snps),
                prio_str
            ));
        }
        if res.regions.len() > show_n {
            s.push_str(&format!(
                "     ... and {} more region(s) in {}.ldscan.regions.bed\n",
                res.regions.len() - show_n,
                out_prefix
            ));
        }
        if res.regions.iter().any(|r| r.name.contains("pericentromeric")) {
            s.push_str(
                "   (Pericentromeric pairs reflect real LD across centromere gaps, as in Price et al. 2008;\n    a physical --window-kb cannot span assembly gaps without --exclude-bed.)\n",
            );
        }
        if !res.moderate_regions.is_empty() {
            s.push_str(&format!(
                "   ({} additional moderate region(s) below BED threshold omitted from BED.)\n",
                res.moderate_regions.len()
            ));
        }
    }
    s
}

/// Write `<out>.ldscan.txt`, `<out>.ldscan.decay.tsv`, and `<out>.ldscan.regions.bed`.
pub fn write_scan_outputs(out_prefix: &str, res: &ScanResult) -> Result<(String, String, String), String> {
    let txt_path = format!("{}.ldscan.txt", out_prefix);
    let decay_path = format!("{}.ldscan.decay.tsv", out_prefix);
    let bed_path = format!("{}.ldscan.regions.bed", out_prefix);

    {
        let f = File::create(&txt_path)
            .map_err(|e| format!("ERROR: failed to create {}: {}", txt_path, e))?;
        let mut w = BufWriter::new(f);
        w.write_all(format_scan_summary(res, out_prefix).as_bytes())
            .and_then(|_| w.flush())
            .map_err(|e| format!("ERROR: writing {}: {}", txt_path, e))?;
    }

    {
        let f = File::create(&decay_path)
            .map_err(|e| format!("ERROR: failed to create {}: {}", decay_path, e))?;
        let mut w = BufWriter::new(f);
        writeln!(
            w,
            "start_kb\tend_kb\tpairs_tested\tn_hits\tshare_ge_r2\texcess_over_bg\texcess_edges_per_snp\tp50_r2\tp95_r2\tp99_r2"
        )
        .map_err(|e| format!("ERROR: writing {}: {}", decay_path, e))?;
        for b in &res.decay_bins {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{:.6e}\t{:.6e}\t{:.6e}\t{:.4}\t{:.4}\t{:.4}",
                b.start_kb,
                b.end_kb,
                b.pairs_tested,
                b.n_hits,
                b.share,
                b.excess,
                b.excess_edges_per_snp,
                b.p50,
                b.p95,
                b.p99
            )
            .map_err(|e| format!("ERROR: writing {}: {}", decay_path, e))?;
        }
        w.flush()
            .map_err(|e| format!("ERROR: writing {}: {}", decay_path, e))?;
    }

    {
        let f = File::create(&bed_path)
            .map_err(|e| format!("ERROR: failed to create {}: {}", bed_path, e))?;
        let mut w = BufWriter::new(f);
        if res.cis_plateau_warning && res.regions.is_empty() && !res.moderate_regions.is_empty() {
            writeln!(
                w,
                "# Regions withheld due to slow >1 Mb LD decay (admixed/related reference); use a more homogeneous --ld-samples set"
            )
            .map_err(|e| format!("ERROR: writing {}: {}", bed_path, e))?;
        }
        writeln!(w, "#chrom\tstart\tend\tname\tn_pairs\texpected\tmax_dist_kb\tmax_r2")
            .map_err(|e| format!("ERROR: writing {}: {}", bed_path, e))?;
        for r in &res.regions {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{:.4}",
                r.chrom, r.start, r.end, r.name, r.n_pairs, r.expected, r.max_dist_kb, r.max_r2
            )
            .map_err(|e| format!("ERROR: writing {}: {}", bed_path, e))?;
        }
        w.flush()
            .map_err(|e| format!("ERROR: writing {}: {}", bed_path, e))?;
    }

    Ok((txt_path, decay_path, bed_path))
}

/// Validate that all autosomal variants have non-zero base-pair positions (and optionally sorted order).
pub fn validate_scan_positions(
    variants: &[Variant],
    autosome_num: u8,
    flag: &str,
    require_sorted: bool,
) -> Result<(), String> {
    let n_nopos = variants.iter().filter(|v| v.pos == 0).count();
    if n_nopos > 0 {
        return Err(format!(
            "ERROR: {} needs base-pair positions, but {} autosomal SNP(s) have position 0 or none in the .bim",
            flag,
            fmt_int(n_nopos)
        ));
    }
    if require_sorted {
        validate_sorted_positions(variants, autosome_num, flag)?;
    }
    Ok(())
}

/// Check that positions are non-decreasing within each chromosome. Variants without a
/// position (0) are skipped, so a .bim that has no positions at all is accepted.
pub fn validate_sorted_positions(
    variants: &[Variant],
    autosome_num: u8,
    flag: &str,
) -> Result<(), String> {
    let mut last: Vec<Option<(u64, &str)>> = vec![None; autosome_num as usize + 1];
    for v in variants.iter().filter(|v| v.pos > 0) {
        let c = v.chrom as usize;
        if let Some((p, prev)) = last[c] {
            if v.pos < p {
                return Err(format!(
                    "ERROR: {} needs the .bim sorted by position within each chromosome; {} (chr {}, {}) comes after {} ({})\n  Sort first, e.g. plink --bfile <in> --make-bed --out <sorted>",
                    flag, v.id, v.chrom, v.pos, prev, p
                ));
            }
        }
        last[c] = Some((v.pos, v.id.as_str()));
    }
    Ok(())
}
