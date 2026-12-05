// thin <in_prefix> <out_prefix> <seed> <target1,target2,...> <n_reps>
// For each input sample, target count and replicate: keep EXACTLY `target` of the sample's
// called SNPs, chosen uniformly at random (partial Fisher-Yates), pseudo-haploidize
// (het -> random homozygote), and set all other sites missing.
// Writes a SNP-major PLINK fileset of the copies (same .bim as the input) and
// <out_prefix>.copies.tsv describing each copy.
use std::fs;
use std::io::Write;
struct R(u64);
impl R {
    fn n(&mut self) -> u64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; self.0 }
    fn below(&mut self, k: usize) -> usize { (self.n() % k as u64) as usize }
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (inp, out) = (&a[1], &a[2]);
    let mut rng = R(a[3].parse::<u64>().unwrap().max(1));
    let targets: Vec<usize> = a[4].split(',').map(|s| s.parse().unwrap()).collect();
    let reps: usize = a[5].parse().unwrap();
    let fam: Vec<String> = fs::read_to_string(format!("{}.fam", inp)).unwrap().lines().map(|s| s.to_string()).collect();
    let bim = fs::read_to_string(format!("{}.bim", inp)).unwrap();
    let (n, m) = (fam.len(), bim.lines().count());
    let bed = fs::read(format!("{}.bed", inp)).unwrap();
    let bps = (n + 3) / 4;
    assert_eq!(bed.len(), 3 + m * bps, "bed size mismatch");
    assert_eq!(&bed[0..3], &[0x6c, 0x1b, 0x01]);
    let g = |j: usize, s: usize| (bed[3 + j * bps + s / 4] >> ((s % 4) * 2)) & 3;
    let mut copies = Vec::new();
    for s in 0..n { for &t in &targets { for r in 1..=reps { copies.push((s, t, r)); } } }
    let nc = copies.len();
    let obps = (nc + 3) / 4;
    let mut ob = vec![0u8; 3 + m * obps];
    ob[0] = 0x6c; ob[1] = 0x1b; ob[2] = 0x01;
    // default every output genotype to missing (code 1 = binary 01 in each 2-bit slot)
    for j in 0..m { for c in 0..nc { ob[3 + j * obps + c / 4] |= 1 << ((c % 4) * 2); } }
    let mut log = fs::File::create(format!("{}.copies.tsv", out)).unwrap();
    writeln!(log, "copy_iid\tsource_fid\tsource_iid\ttarget\trep\tsource_called\tkept\thets_converted").unwrap();
    let mut f = fs::File::create(format!("{}.fam", out)).unwrap();
    for (c, &(s, t, r)) in copies.iter().enumerate() {
        let mut called: Vec<usize> = (0..m).filter(|&j| g(j, s) != 1).collect();
        assert!(t <= called.len(), "target exceeds called sites");
        for i in 0..t { let k = i + rng.below(called.len() - i); called.swap(i, k); }
        let mut hets = 0;
        for &j in &called[..t] {
            let code = match g(j, s) { 2 => { hets += 1; if rng.n() & 1 == 0 { 0 } else { 3 } } x => x };
            let byte = &mut ob[3 + j * obps + c / 4];
            *byte &= !(3 << ((c % 4) * 2));
            *byte |= code << ((c % 4) * 2);
        }
        let mut it = fam[s].split_whitespace();
        let (fid, iid) = (it.next().unwrap(), it.next().unwrap());
        let cid = format!("{}_c{}k_r{}", iid, t / 1000, r);
        writeln!(f, "DOWNSAMPLED {} 0 0 0 -9", cid).unwrap();
        writeln!(log, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", cid, fid, iid, t, r, called.len(), t, hets).unwrap();
    }
    fs::write(format!("{}.bed", out), &ob).unwrap();
    fs::write(format!("{}.bim", out), &bim).unwrap();
    eprintln!("{} copies of {} samples over {} SNPs", nc, n, m);
}
