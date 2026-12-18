use rayon::prelude::*;

use crate::plink::Variant;

pub struct LdMatrix {
    pub n_words: usize,
    pub valid: Vec<u64>,
    pub het: Vec<u64>,
    pub hom2: Vec<u64>,
    pub is_constant: Vec<bool>,
}

impl LdMatrix {
    /// Raw numerator, variances, and jointly called sample count for unphased genotype Pearson r^2.
    /// Returns `None` if either variant is constant or zero-variance on jointly called samples.
    #[inline]
    fn pair_stats(&self, a: usize, b: usize) -> Option<(f64, f64, f64, u64)> {
        if self.is_constant[a] || self.is_constant[b] {
            return None;
        }
        let nw = self.n_words;
        let oa = a * nw;
        let ob = b * nw;

        let va = &self.valid[oa..oa + nw];
        let ha = &self.het[oa..oa + nw];
        let ta = &self.hom2[oa..oa + nw];

        let vb = &self.valid[ob..ob + nw];
        let hb = &self.het[ob..ob + nw];
        let tb = &self.hom2[ob..ob + nw];

        let mut n = 0u64;
        let mut s_ha = 0u64;
        let mut s_ta = 0u64;
        let mut s_hb = 0u64;
        let mut s_tb = 0u64;
        let mut s_hh = 0u64;
        let mut s_ht = 0u64;
        let mut s_th = 0u64;
        let mut s_tt = 0u64;

        for w in 0..nw {
            let v = va[w] & vb[w];
            if v == 0 {
                continue;
            }
            n += v.count_ones() as u64;
            let h1 = ha[w] & v;
            let t1 = ta[w] & v;
            let h2 = hb[w] & v;
            let t2 = tb[w] & v;

            s_ha += h1.count_ones() as u64;
            s_ta += t1.count_ones() as u64;
            s_hb += h2.count_ones() as u64;
            s_tb += t2.count_ones() as u64;

            s_hh += (h1 & h2).count_ones() as u64;
            s_ht += (h1 & t2).count_ones() as u64;
            s_th += (t1 & h2).count_ones() as u64;
            s_tt += (t1 & t2).count_ones() as u64;
        }

        if n == 0 {
            return None;
        }
        let nf = n as f64;
        let sx = (s_ha + 2 * s_ta) as f64;
        let sx2 = (s_ha + 4 * s_ta) as f64;
        let sy = (s_hb + 2 * s_tb) as f64;
        let sy2 = (s_hb + 4 * s_tb) as f64;
        let sxy = (s_hh + 2 * (s_ht + s_th) + 4 * s_tt) as f64;

        let var_x = nf * sx2 - sx * sx;
        let var_y = nf * sy2 - sy * sy;
        if var_x <= 0.0 || var_y <= 0.0 {
            return None;
        }
        let num = nf * sxy - sx * sy;
        Some((num, var_x, var_y, n))
    }

    /// Exact unphased genotype Pearson r^2 and jointly called sample count `n`.
    /// Returns `None` if either variant is constant or zero-variance on jointly called samples.
    #[inline]
    pub fn pair_r2(&self, a: usize, b: usize) -> Option<(f64, u64)> {
        let (num, var_x, var_y, n) = self.pair_stats(a, b)?;
        let r2 = ((num * num) / (var_x * var_y)).clamp(0.0, 1.0);
        Some((r2, n))
    }

    /// Exact unphased genotype Pearson r^2 >= threshold over jointly non-missing LD samples.
    #[inline]
    pub fn pair_r2_ge(&self, a: usize, b: usize, r2_thresh: f64) -> bool {
        let Some((num, var_x, var_y, _)) = self.pair_stats(a, b) else {
            return false;
        };
        num * num >= r2_thresh * var_x * var_y
    }
}

/// Summary of residual LD pairs with r^2 >= threshold within a physical distance on a pruned panel.
#[derive(Debug, Clone, Copy, Default)]
pub struct ResidualLdCounts {
    pub pairs_tested: u64,
    pub total_hits: u64,
    pub hits_le_300kb: u64,
    pub hits_gt_300kb: u64,
}

/// Count SNP pairs in `kept` with r^2 >= `r2_thresh` within `max_bp` on the same chromosome.
pub fn count_residual_ld_within_bp(
    ld: &LdMatrix,
    kept: &[usize],
    variants: &[Variant],
    max_bp: u64,
    r2_thresh: f64,
) -> ResidualLdCounts {
    if kept.len() < 2 || max_bp == 0 {
        return ResidualLdCounts::default();
    }
    let n_chrom = 1 + kept.iter().map(|&k| variants[k].chrom as usize).max().unwrap_or(0);
    let mut by_chrom: Vec<Vec<usize>> = vec![Vec::new(); n_chrom];
    for &k in kept {
        by_chrom[variants[k].chrom as usize].push(k);
    }
    for chr_list in &mut by_chrom {
        chr_list.sort_by_key(|&k| variants[k].pos);
    }

    const CHUNK: usize = 256;
    let mut tasks: Vec<(usize, usize, usize)> = Vec::new();
    for (c, chr_list) in by_chrom.iter().enumerate() {
        let len = chr_list.len();
        if len < 2 {
            continue;
        }
        let mut start = 0;
        while start + 1 < len {
            let end = (start + CHUNK).min(len - 1);
            tasks.push((c, start, end));
            start = end;
        }
    }

    tasks
        .par_iter()
        .map(|&(c, start, end)| {
            let chr_list = &by_chrom[c];
            let mut out = ResidualLdCounts::default();
            for i in start..end {
                let snp_u = chr_list[i];
                if ld.is_constant[snp_u] {
                    continue;
                }
                let pos_u = variants[snp_u].pos;
                for &snp_v in &chr_list[(i + 1)..] {
                    let dist = variants[snp_v].pos.saturating_sub(pos_u);
                    if dist > max_bp {
                        break;
                    }
                    if ld.is_constant[snp_v] {
                        continue;
                    }
                    out.pairs_tested += 1;
                    if ld.pair_r2_ge(snp_u, snp_v, r2_thresh) {
                        out.total_hits += 1;
                        if dist <= 300_000 {
                            out.hits_le_300kb += 1;
                        } else {
                            out.hits_gt_300kb += 1;
                        }
                    }
                }
            }
            out
        })
        .reduce(ResidualLdCounts::default, |mut a, b| {
            a.pairs_tested += b.pairs_tested;
            a.total_hits += b.total_hits;
            a.hits_le_300kb += b.hits_le_300kb;
            a.hits_gt_300kb += b.hits_gt_300kb;
            a
        })
}

/// LD window: a count of variants (counted within `surviving`, PLINK-style) or a
/// physical distance in base pairs (fixed, independent of which SNPs survive).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Window {
    Variants(usize),
    Bp(u64),
}

impl Window {
    pub fn describe(&self) -> String {
        match *self {
            Window::Variants(w) => format!("{} variants", w),
            Window::Bp(bp) => format!("{} kb", (bp as f64) / 1000.0),
        }
    }
}

/// Compact Compressed Sparse Row (CSR) adjacency list for the LD conflict graph.
/// Stores all neighbor indices in one flat `Vec<u32>` instead of `m` heap allocations.
pub struct AdjList {
    offsets: Vec<usize>,
    neighbors: Vec<u32>,
}

impl AdjList {
    #[inline]
    pub fn empty(m: usize) -> Self {
        Self {
            offsets: vec![0; m + 1],
            neighbors: Vec::new(),
        }
    }

    #[inline]
    pub fn neighbors(&self, u: usize) -> &[u32] {
        &self.neighbors[self.offsets[u]..self.offsets[u + 1]]
    }
}

/// Build the sparse LD conflict graph over `surviving` (autosomal SNP indices)
/// within `window` variants on the same chromosome, parallelized with rayon.
/// Returns `(adj, n_pairs)` where `adj` is indexed by `0..surviving.len()`.
pub fn build_ld_graph(
    ld: &LdMatrix,
    surviving: &[usize],
    variants: &[Variant],
    window: usize,
    r2_thresh: f64,
) -> (AdjList, usize) {
    build_ld_graph_window(ld, surviving, variants, Window::Variants(window), r2_thresh)
}

/// As [`build_ld_graph`], for either window type. With `Window::Bp(d)`, pairs on the
/// same chromosome whose positions differ by at most `d` bp are tested; positions
/// must be non-decreasing within each chromosome in `surviving` order.
pub fn build_ld_graph_window(
    ld: &LdMatrix,
    surviving: &[usize],
    variants: &[Variant],
    window: Window,
    r2_thresh: f64,
) -> (AdjList, usize) {
    let m = surviving.len();
    if m < 2 || window == Window::Variants(0) || window == Window::Variants(1) {
        return (AdjList::empty(m), 0);
    }

    // Group local positions 0..m by chromosome (preserving genomic order)
    let n_chrom = 1 + surviving.iter().map(|&k| variants[k].chrom as usize).max().unwrap_or(0);
    let mut by_chrom: Vec<Vec<usize>> = vec![Vec::new(); n_chrom];
    for (local_idx, &auto_idx) in surviving.iter().enumerate() {
        by_chrom[variants[auto_idx].chrom as usize].push(local_idx);
    }

    // Flatten into parallel work units: chunks of 256 anchor SNPs per chromosome
    const CHUNK: usize = 256;
    let mut tasks: Vec<(usize, usize, usize)> = Vec::new();
    for (c, chr_list) in by_chrom.iter().enumerate() {
        let len = chr_list.len();
        if len < 2 {
            continue;
        }
        let mut start = 0;
        while start + 1 < len {
            let end = (start + CHUNK).min(len - 1);
            tasks.push((c, start, end));
            start = end;
        }
    }

    let edge_chunks: Vec<Vec<(u32, u32)>> = tasks
        .par_iter()
        .map(|&(c, start, end)| {
            let chr_pos = &by_chrom[c];
            let chr_len = chr_pos.len();
            let mut edges = Vec::new();
            for i in start..end {
                let u = chr_pos[i];
                let snp_u = surviving[u];
                if ld.is_constant[snp_u] {
                    continue;
                }
                match window {
                    Window::Variants(w) => {
                        let j_end = (i + w).min(chr_len);
                        for &v in &chr_pos[(i + 1)..j_end] {
                            let snp_v = surviving[v];
                            if ld.pair_r2_ge(snp_u, snp_v, r2_thresh) {
                                edges.push((u as u32, v as u32));
                            }
                        }
                    }
                    Window::Bp(max_bp) => {
                        let pos_u = variants[snp_u].pos;
                        for &v in &chr_pos[(i + 1)..] {
                            let snp_v = surviving[v];
                            if variants[snp_v].pos.saturating_sub(pos_u) > max_bp {
                                break;
                            }
                            if ld.pair_r2_ge(snp_u, snp_v, r2_thresh) {
                                edges.push((u as u32, v as u32));
                            }
                        }
                    }
                }
            }
            edges
        })
        .collect();

    // Two-pass CSR construction (preserving exact edge insertion order)
    let mut deg = vec![0usize; m];
    let mut n_pairs = 0usize;
    for chunk in &edge_chunks {
        n_pairs += chunk.len();
        for &(u, v) in chunk {
            deg[u as usize] += 1;
            deg[v as usize] += 1;
        }
    }
    let mut offsets = Vec::with_capacity(m + 1);
    let mut acc = 0usize;
    offsets.push(0);
    for &d in &deg {
        acc += d;
        offsets.push(acc);
    }
    let mut cursor = offsets[..m].to_vec();
    let mut neighbors = vec![0u32; acc];
    for chunk in edge_chunks {
        for (u, v) in chunk {
            let ui = u as usize;
            let vi = v as usize;
            neighbors[cursor[ui]] = v;
            cursor[ui] += 1;
            neighbors[cursor[vi]] = u;
            cursor[vi] += 1;
        }
    }
    (AdjList { offsets, neighbors }, n_pairs)
}

/// Find all dropped autosomal SNPs that have zero LD partners (>= `r2_thresh`)
/// within `±(window - 1)` variants of their insertion position in `kept` on the
/// same chromosome. Runs in parallel across chromosomes.
pub fn find_backfill_candidates(
    ld: &LdMatrix,
    kept: &[usize],
    variants: &[Variant],
    window: usize,
    r2_thresh: f64,
) -> Vec<usize> {
    let n_snps = variants.len();
    if window < 2 || kept.len() == n_snps {
        return Vec::new();
    }

    let mut is_kept = vec![false; n_snps];
    for &k in kept {
        is_kept[k] = true;
    }

    // Group kept and dropped SNPs by chromosome (both sorted by auto_idx = genomic order)
    let n_chrom = 1 + variants.iter().map(|v| v.chrom as usize).max().unwrap_or(0);
    let mut kept_by_chr: Vec<Vec<usize>> = vec![Vec::new(); n_chrom];
    let mut drop_by_chr: Vec<Vec<usize>> = vec![Vec::new(); n_chrom];
    for (k, v) in variants.iter().enumerate() {
        if is_kept[k] {
            kept_by_chr[v.chrom as usize].push(k);
        } else {
            drop_by_chr[v.chrom as usize].push(k);
        }
    }

    let reach = window - 1;
    let per_chr: Vec<Vec<usize>> = (1..n_chrom)
        .into_par_iter()
        .map(|c| {
            let kchr = &kept_by_chr[c];
            let dchr = &drop_by_chr[c];
            if dchr.is_empty() {
                return Vec::new();
            }
            if kchr.is_empty() {
                return dchr.clone();
            }
            let mut eligible = Vec::new();
            let mut pos = 0usize; // first index in kchr with kchr[pos] > d
            for &d in dchr {
                while pos < kchr.len() && kchr[pos] < d {
                    pos += 1;
                }
                if ld.is_constant[d] {
                    eligible.push(d);
                    continue;
                }
                let lo = pos.saturating_sub(reach);
                let hi = (pos + reach).min(kchr.len());
                let mut conflict = false;
                for &k in &kchr[lo..hi] {
                    if ld.pair_r2_ge(d, k, r2_thresh) {
                        conflict = true;
                        break;
                    }
                }
                if !conflict {
                    eligible.push(d);
                }
            }
            eligible
        })
        .collect();

    per_chr.into_iter().flatten().collect()
}
