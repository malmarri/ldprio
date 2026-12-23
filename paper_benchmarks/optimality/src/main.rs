// bounds <bfile> <priority list> <ld list>
// For each priority sample: the most LD-independent SNPs that sample alone could keep, bounded on
// the LD graph (window 200 variants, r2 >= 0.4, --maf 0.01 --geno 0.05 on the LD samples) induced
// by the SNPs it has calls at. Lower bound: min-degree greedy independent set. Upper bound: greedy
// clique cover (an independent set has at most one SNP per clique).
use ldprio::ld::build_ld_graph;
use ldprio::plink::{resolve_samples, scan_bed, Bim, Fam, QcFilters};
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::path::Path;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (bfile, prio, ld) = (&a[1], &a[2], &a[3]);
    let fam = Fam::read(Path::new(&format!("{}.fam", bfile))).unwrap();
    let bim = Bim::read(Path::new(&format!("{}.bim", bfile))).unwrap();
    let pi = resolve_samples(Path::new(prio), &fam, "priority").unwrap();
    let li = resolve_samples(Path::new(ld), &fam, "ld").unwrap();
    let qc = QcFilters { max_geno: Some(0.05), min_maf: Some(0.01), min_excess_het_p: None, min_excess_het_fis: None };
    let (vars, calls, ldm, _) = scan_bed(Path::new(&format!("{}.bed", bfile)), fam.samples.len(), bim.n_input, &bim.variants, &pi, &li, qc).unwrap();
    let n = vars.len();
    let all: Vec<usize> = (0..n).collect();
    let (csr, np) = build_ld_graph(&ldm, &all, &vars, 200, 0.4);
    let adj: Vec<Vec<usize>> = (0..n)
        .map(|k| {
            let mut b: Vec<usize> = csr.neighbors(k).iter().map(|&j| j as usize).collect();
            b.sort_unstable();
            b
        })
        .collect();
    eprintln!("SNPs after QC {}, LD pairs {}", n, np);
    println!("sample\tcalls_after_qc\tlower\tupper");
    for (si, &fi) in pi.iter().enumerate() {
        let (w, bit) = (si / 64, 1u64 << (si % 64));
        let inset: Vec<bool> = (0..n).map(|k| calls.bits[k * calls.n_words + w] & bit != 0).collect();
        // lower bound: min-degree greedy MIS on the induced subgraph
        let mut deg: Vec<usize> = (0..n).map(|k| if inset[k] { adj[k].iter().filter(|&&j| inset[j]).count() } else { 0 }).collect();
        let mut alive = inset.clone();
        let mut heap: BinaryHeap<Reverse<(usize, usize)>> = (0..n).filter(|&k| inset[k]).map(|k| Reverse((deg[k], k))).collect();
        let mut lower = 0usize;
        while let Some(Reverse((d, k))) = heap.pop() {
            if !alive[k] || d != deg[k] { continue; }
            lower += 1; alive[k] = false;
            for &j in &adj[k] { if alive[j] { alive[j] = false;
                for &x in &adj[j] { if alive[x] { deg[x] -= 1; heap.push(Reverse((deg[x], x))); } } } }
        }
        // upper bound: greedy clique cover in genomic order
        let mut clique_of = vec![usize::MAX; n];
        let mut members: Vec<Vec<usize>> = Vec::new();
        for v in 0..n {
            if !inset[v] { continue; }
            let mut cands: Vec<usize> = adj[v].iter().filter(|&&j| inset[j] && clique_of[j] != usize::MAX).map(|&j| clique_of[j]).collect();
            cands.sort_unstable(); cands.dedup();
            cands.sort_by_key(|&c| Reverse(members[c].len()));
            let mut placed = false;
            for c in cands {
                if members[c].iter().all(|&m| adj[v].binary_search(&m).is_ok()) {
                    members[c].push(v); clique_of[v] = c; placed = true; break;
                }
            }
            if !placed { clique_of[v] = members.len(); members.push(vec![v]); }
        }
        println!("{}\t{}\t{}\t{}", fam.samples[fi].1, calls.coverage[si], lower, members.len());
    }
}
