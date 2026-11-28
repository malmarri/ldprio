use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;

use rayon::prelude::*;

use crate::ld::AdjList;
use crate::plink::{PriorityCalls, Variant};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Weighting {
    Adaptive,
    Inverse,
    Fair,
}

impl Weighting {
    pub fn as_str(self) -> &'static str {
        match self {
            Weighting::Adaptive => "adaptive",
            Weighting::Inverse => "inverse",
            Weighting::Fair => "fair",
        }
    }
}

/// Compact CSR mapping each autosomal SNP to the priority sample indices covering it.
pub struct CoverCsr {
    offsets: Vec<usize>,
    samples: Vec<u32>,
}

impl CoverCsr {
    #[inline]
    pub fn samples(&self, auto_idx: usize) -> &[u32] {
        &self.samples[self.offsets[auto_idx]..self.offsets[auto_idx + 1]]
    }

    #[inline]
    pub fn is_empty(&self, auto_idx: usize) -> bool {
        self.offsets[auto_idx] == self.offsets[auto_idx + 1]
    }

    #[inline]
    pub fn n_covered_snps(&self) -> usize {
        self.offsets.windows(2).filter(|w| w[0] < w[1]).count()
    }
}

pub enum PriorityPool {
    /// Coverage-normalized dynamic proportional fairness + GWMIN2 graph awareness.
    Adaptive {
        cover: CoverCsr,
        inv_cov: Vec<f64>,
    },
    /// Static weight per autosomal SNP (0.0 if not in priority pool).
    Inverse(Vec<f64>),
    /// Covering priority sample indices per autosomal SNP (empty if not in pool).
    Fair(CoverCsr),
}

fn build_cover(calls: &PriorityCalls, n_snps: usize) -> CoverCsr {
    let total: usize = calls.coverage.iter().sum();
    let mut offsets = Vec::with_capacity(n_snps + 1);
    let mut samples = Vec::with_capacity(total);
    offsets.push(0);
    for k in 0..n_snps {
        let base = k * calls.n_words;
        for w in 0..calls.n_words {
            let mut word = calls.bits[base + w];
            while word != 0 {
                let tz = word.trailing_zeros() as usize;
                samples.push((w * 64 + tz) as u32);
                word &= word - 1;
            }
        }
        offsets.push(samples.len());
    }
    CoverCsr { offsets, samples }
}

impl PriorityPool {
    pub fn build(calls: &PriorityCalls, n_snps: usize, weighting: Weighting) -> Self {
        match weighting {
            Weighting::Adaptive => {
                let inv_cov: Vec<f64> = calls
                    .coverage
                    .iter()
                    .map(|&c| if c > 0 { 1.0 / (c as f64) } else { 0.0 })
                    .collect();
                PriorityPool::Adaptive {
                    cover: build_cover(calls, n_snps),
                    inv_cov,
                }
            }
            Weighting::Inverse => {
                let inv: Vec<f64> = calls
                    .coverage
                    .iter()
                    .map(|&c| if c > 0 { 1.0 / (c as f64) } else { 0.0 })
                    .collect();
                let mut weights = vec![0.0f64; n_snps];
                for (k, wk) in weights.iter_mut().enumerate() {
                    let base = k * calls.n_words;
                    let mut sum = 0.0f64;
                    for w in 0..calls.n_words {
                        let mut word = calls.bits[base + w];
                        while word != 0 {
                            let tz = word.trailing_zeros() as usize;
                            sum += inv[w * 64 + tz];
                            word &= word - 1;
                        }
                    }
                    *wk = sum;
                }
                PriorityPool::Inverse(weights)
            }
            Weighting::Fair => PriorityPool::Fair(build_cover(calls, n_snps)),
        }
    }

    #[inline]
    pub fn in_pool(&self, auto_idx: usize) -> bool {
        match self {
            PriorityPool::Adaptive { cover, .. } => !cover.is_empty(auto_idx),
            PriorityPool::Inverse(w) => w[auto_idx] > 0.0,
            PriorityPool::Fair(c) => !c.is_empty(auto_idx),
        }
    }

    pub fn pool_size(&self) -> usize {
        match self {
            PriorityPool::Adaptive { cover, .. } => cover.n_covered_snps(),
            PriorityPool::Inverse(w) => w.iter().filter(|&&x| x > 0.0).count(),
            PriorityPool::Fair(c) => c.n_covered_snps(),
        }
    }
}

/// Quantize float score to 12 decimal places so exact mathematical ties
/// are not broken by 1-ULP floating-point rounding before `--transv`.
#[inline]
fn quantize_weight(w: f64) -> i64 {
    (w * 1e12).round() as i64
}

#[derive(Clone, Copy)]
struct AdaptiveItem {
    q_ratio: i64,
    is_tv: bool,
    prio_deg: usize,
    idx: usize,
    ver: u32,
}

impl PartialEq for AdaptiveItem {
    fn eq(&self, other: &Self) -> bool {
        self.q_ratio == other.q_ratio
            && self.is_tv == other.is_tv
            && self.prio_deg == other.prio_deg
            && self.idx == other.idx
    }
}
impl Eq for AdaptiveItem {}
impl PartialOrd for AdaptiveItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for AdaptiveItem {
    fn cmp(&self, other: &Self) -> Ordering {
        self.q_ratio
            .cmp(&other.q_ratio)
            .then_with(|| self.is_tv.cmp(&other.is_tv))
            .then_with(|| other.prio_deg.cmp(&self.prio_deg)) // lower priority-degree preferred
            .then_with(|| other.idx.cmp(&self.idx)) // earlier genomic order preferred
    }
}

/// Maximal independent set over `adj` (indexed `0..surviving.len()`):
/// priority-pool SNPs go first (`adaptive`, `inverse`, or `fair`), then the rest
/// in genomic order (transversions first when `prefer_tv` is enabled). Returns kept
/// autosomal SNP indices in genomic order.
pub fn greedy_select(
    surviving: &[usize],
    adj: &AdjList,
    priority: &PriorityPool,
    variants: &[Variant],
    prefer_tv: bool,
) -> Vec<usize> {
    let m = surviving.len();
    let mut blocked = vec![false; m];
    let mut kept = vec![false; m];

    let keep = |u: usize, kept: &mut [bool], blocked: &mut [bool]| {
        kept[u] = true;
        for &nb in adj.neighbors(u) {
            blocked[nb as usize] = true;
        }
    };

    match priority {
        PriorityPool::Adaptive { cover, inv_cov } => {
            let n_prio = inv_cov.len();
            let mut k_kept = vec![0usize; n_prio];
            let mut sample_w: Vec<f64> = inv_cov.to_vec();
            let mut version = vec![0u32; m];
            let mut w_cache = vec![0.0f64; m];

            let snp_weight = |u: usize, sample_w: &[f64]| -> f64 {
                cover
                    .samples(surviving[u])
                    .iter()
                    .map(|&s| sample_w[s as usize])
                    .sum()
            };

            let eval = |u: usize, sample_w: &[f64], blocked: &[bool]| -> (f64, usize) {
                let w_u = snp_weight(u, sample_w);
                let mut nb_w = 0.0f64;
                let mut deg = 0usize;
                for &v_u32 in adj.neighbors(u) {
                    let v = v_u32 as usize;
                    if !blocked[v] && !cover.is_empty(surviving[v]) {
                        nb_w += snp_weight(v, sample_w);
                        deg += 1;
                    }
                }
                (w_u / (w_u + nb_w), deg)
            };

            let mut alive_prio: Vec<usize> = (0..m)
                .filter(|&u| !cover.is_empty(surviving[u]))
                .collect();

            let build_heap = |alive: &[usize],
                              sample_w: &[f64],
                              blocked: &[bool],
                              version: &[u32],
                              w_cache: &mut [f64]|
             -> BinaryHeap<AdaptiveItem> {
                for &v in alive {
                    w_cache[v] = snp_weight(v, sample_w);
                }
                let items: Vec<AdaptiveItem> = alive
                    .par_iter()
                    .map(|&u| {
                        let w_u = w_cache[u];
                        let mut nb_w = 0.0f64;
                        let mut deg = 0usize;
                        for &v_u32 in adj.neighbors(u) {
                            let v = v_u32 as usize;
                            if !blocked[v] && !cover.is_empty(surviving[v]) {
                                nb_w += w_cache[v];
                                deg += 1;
                            }
                        }
                        let ratio = w_u / (w_u + nb_w);
                        AdaptiveItem {
                            q_ratio: quantize_weight(ratio),
                            is_tv: prefer_tv && variants[surviving[u]].is_tv,
                            prio_deg: deg,
                            idx: u,
                            ver: version[u],
                        }
                    })
                    .collect();
                BinaryHeap::from(items)
            };

            let mut heap = build_heap(&alive_prio, &sample_w, &blocked, &version, &mut w_cache);

            // Periodically rebuild the heap on a geometric schedule of priority picks
            // so SNPs whose GWMIN2 ratio increased after competing samples lost weight
            // don't stay buried in the heap, while keeping total rebuilds O(log M).
            let mut prio_picked = 0usize;
            let mut next_rebuild = (n_prio / 4).max(1);

            while let Some(top) = heap.pop() {
                let u = top.idx;
                if blocked[u] || kept[u] || top.ver != version[u] {
                    continue;
                }
                let (true_ratio, true_deg) = eval(u, &sample_w, &blocked);
                let true_q = quantize_weight(true_ratio);
                if true_q != top.q_ratio || true_deg != top.prio_deg {
                    version[u] += 1;
                    heap.push(AdaptiveItem {
                        q_ratio: true_q,
                        is_tv: top.is_tv,
                        prio_deg: true_deg,
                        idx: u,
                        ver: version[u],
                    });
                    continue;
                }

                kept[u] = true;
                prio_picked += 1;
                let mut newly_blocked = Vec::new();
                for &nb_u32 in adj.neighbors(u) {
                    let nb = nb_u32 as usize;
                    if !blocked[nb] {
                        blocked[nb] = true;
                        newly_blocked.push(nb);
                    }
                }
                for &s in cover.samples(surviving[u]) {
                    let si = s as usize;
                    k_kept[si] += 1;
                    sample_w[si] = inv_cov[si] / ((k_kept[si] + 1) as f64);
                }

                if prio_picked >= next_rebuild {
                    // Geometric schedule (~1.25x growth) -> ~25-40 rebuilds even on 1240k panels
                    next_rebuild = prio_picked + (prio_picked / 4).max(1);
                    alive_prio.retain(|&v| !blocked[v] && !kept[v]);
                    for &v in &alive_prio {
                        version[v] += 1;
                    }
                    heap = build_heap(&alive_prio, &sample_w, &blocked, &version, &mut w_cache);
                } else {
                    // Blocking `nb` can increase the GWMIN2 ratio of `nb`'s unblocked priority neighbors
                    for &nb in &newly_blocked {
                        for &w_u32 in adj.neighbors(nb) {
                            let w = w_u32 as usize;
                            if !blocked[w] && !kept[w] && !cover.is_empty(surviving[w]) {
                                version[w] += 1;
                                let (ratio, deg) = eval(w, &sample_w, &blocked);
                                heap.push(AdaptiveItem {
                                    q_ratio: quantize_weight(ratio),
                                    is_tv: prefer_tv && variants[surviving[w]].is_tv,
                                    prio_deg: deg,
                                    idx: w,
                                    ver: version[w],
                                });
                            }
                        }
                    }
                }
            }
        }
        PriorityPool::Fair(cover) => {
            let mut max_sample = 0usize;
            for &auto_idx in surviving {
                for &s in cover.samples(auto_idx) {
                    if (s as usize) + 1 > max_sample {
                        max_sample = (s as usize) + 1;
                    }
                }
            }
            let mut queues: Vec<Vec<usize>> = vec![Vec::new(); max_sample];
            for (local_idx, &auto_idx) in surviving.iter().enumerate() {
                for &s in cover.samples(auto_idx) {
                    queues[s as usize].push(local_idx);
                }
            }
            for q in &mut queues {
                if q.is_empty() {
                    continue;
                }
                q.sort_unstable_by(|&a, &b| {
                    let sa = surviving[a];
                    let sb = surviving[b];
                    cover
                        .samples(sa)
                        .len()
                        .cmp(&cover.samples(sb).len())
                        .then_with(|| {
                            let ta = prefer_tv && variants[sa].is_tv;
                            let tb = prefer_tv && variants[sb].is_tv;
                            ta.cmp(&tb)
                        })
                        .then_with(|| b.cmp(&a))
                });
            }

            let mut n_kept = vec![0usize; max_sample];
            let mut turns: BinaryHeap<Reverse<(usize, usize, usize)>> = BinaryHeap::new();
            for (i, q) in queues.iter().enumerate() {
                if !q.is_empty() {
                    turns.push(Reverse((0, q.len(), i)));
                }
            }

            while let Some(Reverse((n, size, i))) = turns.pop() {
                if n != n_kept[i] {
                    turns.push(Reverse((n_kept[i], size, i)));
                    continue;
                }
                let q = &mut queues[i];
                while let Some(&u) = q.last() {
                    if blocked[u] || kept[u] {
                        q.pop();
                    } else {
                        break;
                    }
                }
                let Some(u) = q.pop() else {
                    continue;
                };
                keep(u, &mut kept, &mut blocked);
                for &j in cover.samples(surviving[u]) {
                    n_kept[j as usize] += 1;
                }
                turns.push(Reverse((n_kept[i], size, i)));
            }
        }
        PriorityPool::Inverse(weights) => {
            let mut pool: Vec<usize> = (0..m)
                .filter(|&u| weights[surviving[u]] > 0.0)
                .collect();
            pool.sort_by(|&a, &b| {
                let sa = surviving[a];
                let sb = surviving[b];
                let wa = quantize_weight(weights[sa]);
                let wb = quantize_weight(weights[sb]);
                wb.cmp(&wa)
                    .then_with(|| {
                        let ta = prefer_tv && variants[sa].is_tv;
                        let tb = prefer_tv && variants[sb].is_tv;
                        tb.cmp(&ta)
                    })
                    .then_with(|| {
                        weights[sb]
                            .partial_cmp(&weights[sa])
                            .unwrap_or(Ordering::Equal)
                            .then_with(|| a.cmp(&b))
                    })
            });
            for u in pool {
                if !blocked[u] {
                    keep(u, &mut kept, &mut blocked);
                }
            }
        }
    }

    // Non-priority SNPs
    let mut rest: Vec<usize> = (0..m)
        .filter(|&u| !priority.in_pool(surviving[u]))
        .collect();
    if prefer_tv {
        rest.sort_by_key(|&u| !variants[surviving[u]].is_tv);
    }
    for u in rest {
        if !blocked[u] {
            keep(u, &mut kept, &mut blocked);
        }
    }

    (0..m)
        .filter(|&u| kept[u])
        .map(|u| surviving[u])
        .collect()
}

/// Recover dropped SNPs that have no LD with `kept` (candidates from
/// `find_backfill_candidates`), inserting priority SNPs first (respecting
/// `--weighting` and `--transv`), then non-priority SNPs.
/// Each accepted SNP is checked against previously accepted backfill SNPs
/// within `±(window - 1)` in the growing kept set, guaranteeing 0 residual LD.
/// Returns `(new_kept_sorted, n_added, n_added_priority)`.
// All eight inputs are independent pieces of run state (kept set, candidates, LD data,
// weighting, variants, window, threshold, transversion preference).
#[allow(clippy::too_many_arguments)]
pub fn backfill_select(
    kept: &[usize],
    candidates: &[usize],
    ld: &crate::ld::LdMatrix,
    priority: &PriorityPool,
    variants: &[Variant],
    window: usize,
    r2_thresh: f64,
    prefer_tv: bool,
) -> (Vec<usize>, usize, usize) {
    if candidates.is_empty() || window < 2 {
        return (kept.to_vec(), 0, 0);
    }

    // Order candidates: priority first (using the active weighting), then non-priority
    let mut ordered: Vec<usize> = Vec::with_capacity(candidates.len());
    let mut prio_cands: Vec<usize> = candidates
        .iter()
        .copied()
        .filter(|&k| priority.in_pool(k))
        .collect();
    let mut nonprio_cands: Vec<usize> = candidates
        .iter()
        .copied()
        .filter(|&k| !priority.in_pool(k))
        .collect();

    match priority {
        PriorityPool::Inverse(weights) => {
            prio_cands.sort_by(|&a, &b| {
                quantize_weight(weights[b])
                    .cmp(&quantize_weight(weights[a]))
                    .then_with(|| (prefer_tv && variants[b].is_tv).cmp(&(prefer_tv && variants[a].is_tv)))
                    .then_with(|| a.cmp(&b))
            });
        }
        PriorityPool::Adaptive { cover, inv_cov } => {
            // Count how many SNPs each priority sample already has in `kept`
            let mut k_kept = vec![0usize; inv_cov.len()];
            for &k in kept {
                for &s in cover.samples(k) {
                    k_kept[s as usize] += 1;
                }
            }
            let score = |k: usize| -> f64 {
                cover
                    .samples(k)
                    .iter()
                    .map(|&s| inv_cov[s as usize] / ((k_kept[s as usize] + 1) as f64))
                    .sum()
            };
            prio_cands.sort_by(|&a, &b| {
                quantize_weight(score(b))
                    .cmp(&quantize_weight(score(a)))
                    .then_with(|| (prefer_tv && variants[b].is_tv).cmp(&(prefer_tv && variants[a].is_tv)))
                    .then_with(|| a.cmp(&b))
            });
        }
        PriorityPool::Fair(cover) => {
            // Order by fewest already-kept SNPs among covering samples, then most-shared, then TV
            let mut max_s = 0usize;
            for &k in kept.iter().chain(prio_cands.iter()) {
                for &s in cover.samples(k) {
                    max_s = max_s.max(s as usize + 1);
                }
            }
            let mut k_kept = vec![0usize; max_s];
            for &k in kept {
                for &s in cover.samples(k) {
                    k_kept[s as usize] += 1;
                }
            }
            prio_cands.sort_by(|&a, &b| {
                let min_a = cover.samples(a).iter().map(|&s| k_kept[s as usize]).min().unwrap_or(usize::MAX);
                let min_b = cover.samples(b).iter().map(|&s| k_kept[s as usize]).min().unwrap_or(usize::MAX);
                min_a
                    .cmp(&min_b)
                    .then_with(|| cover.samples(b).len().cmp(&cover.samples(a).len()))
                    .then_with(|| (prefer_tv && variants[b].is_tv).cmp(&(prefer_tv && variants[a].is_tv)))
                    .then_with(|| a.cmp(&b))
            });
        }
    }
    if prefer_tv {
        nonprio_cands.sort_by_key(|&k| !variants[k].is_tv);
    }
    ordered.extend(prio_cands);
    ordered.extend(nonprio_cands);

    // Maintain per-chromosome sorted kept lists + a flag for whether an entry is newly added
    // (we only need to check against newly added entries within ±(window - 1) because all
    // candidates already passed the check against every original kept SNP within ±(window - 1),
    // and insertions only increase distances to original kept SNPs).
    let n_chrom = 1 + variants.iter().map(|v| v.chrom as usize).max().unwrap_or(0);
    let mut kept_by_chr: Vec<Vec<(usize, bool)>> = vec![Vec::new(); n_chrom];
    for &k in kept {
        kept_by_chr[variants[k].chrom as usize].push((k, false));
    }

    let reach = window - 1;
    let mut n_added = 0usize;
    let mut n_added_prio = 0usize;

    for cand in ordered {
        let chr = variants[cand].chrom as usize;
        let kchr = &mut kept_by_chr[chr];
        let pos = kchr.binary_search_by_key(&cand, |&(k, _)| k).unwrap_err();
        let lo = pos.saturating_sub(reach);
        let hi = (pos + reach).min(kchr.len());
        let mut conflict = false;
        if !ld.is_constant[cand] {
            for &(other, is_new) in &kchr[lo..hi] {
                if is_new && ld.pair_r2_ge(cand, other, r2_thresh) {
                    conflict = true;
                    break;
                }
            }
        }
        if !conflict {
            kchr.insert(pos, (cand, true));
            n_added += 1;
            if priority.in_pool(cand) {
                n_added_prio += 1;
            }
        }
    }

    if n_added == 0 {
        return (kept.to_vec(), 0, 0);
    }

    let mut final_kept: Vec<usize> = kept_by_chr
        .into_iter()
        .flatten()
        .map(|(k, _)| k)
        .collect();
    final_kept.sort_unstable();
    (final_kept, n_added, n_added_prio)
}
