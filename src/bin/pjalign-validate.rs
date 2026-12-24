//! pjalign-validate: the validation of pjalign against its original, minimap2 (-ax sr), on simulated
//! read pairs whose origin is known. The truth does not come from any aligner: every read name
//! carries the reference position it was drawn from.
//!
//!   pjalign-validate simulate REF.fa --regions R.bed --out PREFIX [--depth-target 30]
//!                    [--depth-genome 2] [--seed 1] [--flank 2000]
//!       PREFIX.R1.fq.gz / PREFIX.R2.fq.gz: pairs from the regions (+ flank) at depth-target and
//!       from the whole reference at depth-genome (reads of paralogs and repeats elsewhere)
//!   pjalign-validate simulate HAPLOTYPE.fa --chain REF_to_HAPLOTYPE.chain.gz --regions R.bed --out PREFIX [--ends FILE]
//!       pairs from an assembled genome of a person instead of the reference; the chain (reference =
//!       target) gives each read its reference position. The variants are those of the person, only
//!       sequencing errors are added. A mate from sequence that the reference lacks carries its number
//!       after the strand (f1, r12) and the position of the nearest sequence that the reference has;
//!       eval judges those apart
//!   pjalign-validate count --regions R.bed PREFIX.R1.fq.gz
//!       number of simulated reads that come from the regions (the denominator of eval --all)
//!   pjalign-validate run --label NAME [--out TIMES.tsv] [--stdout FILE] -- COMMAND ARGS...
//!       runs a command once and appends wall time, CPU time (user + system) and peak memory
//!   pjalign-validate eval --regions R.bed --label NAME --all N ALIGNMENTS.sam [--out EVAL.tsv] [--ends FILE]
//!       placement against the truth in the read names, inside the regions
//!   pjalign-validate table EVAL.tsv [--times TIMES.tsv]
//!       markdown table of all evaluated tools (for README, paper and PR)
//!   pjalign-validate resolve --ref REF.fa --regions R.bed --out UNRESOLVABLE.tsv A.sam B.sam ...
//!       reads whose origin has a copy within 2 bases where some tool placed them (eval --exclude)
//!   pjalign-validate view FILE.bam
//!       BAM as SAM text (to compare two BAM files record by record)
//!
//! Correct: the primary alignment of a read starts (soft clips included) within 20 bases of the
//! position the read was drawn from. Confident but wrong: MAPQ >= 20 and not correct.
use std::collections::HashMap;
use std::io::{self, BufRead, BufReader, Write};

const TOL: i64 = 20;
const MAPQ_SURE: u8 = 20;

fn die(m: &str) -> ! {
    eprintln!("pjalign-validate: {m}");
    std::process::exit(1)
}

fn arg(v: &[String], k: &str) -> Option<String> {
    v.iter().position(|x| x == k).and_then(|i| v.get(i + 1).cloned())
}

/// positional arguments: everything that is not an option or an option's value
fn positional<'a>(v: &'a [String], opts: &[&str]) -> Vec<&'a String> {
    let skip: Vec<usize> = opts.iter().filter_map(|k| v.iter().position(|x| x == k)).flat_map(|i| [i, i + 1]).collect();
    v.iter().enumerate().filter(|(i, _)| !skip.contains(i)).map(|(_, x)| x).collect()
}

fn read_bed(path: &str) -> Vec<(String, u64, u64)> {
    std::fs::read_to_string(path)
        .unwrap_or_else(|e| die(&format!("{path}: {e}")))
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Some((f.first()?.to_string(), f.get(1)?.parse().ok()?, f.get(2)?.parse().ok()?))
        })
        .collect()
}

/// small deterministic random generator, the same on every system
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let x = self.0;
        (x ^ (x >> 29)).wrapping_mul(0xBF58476D1CE4E5B9) >> 11
    }
    fn unif(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 42) as f64
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
    fn normal(&mut self) -> f64 {
        let (u, v) = (self.unif().max(1e-12), self.unif());
        (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos()
    }
}

fn load_fasta(path: &str) -> Vec<(String, Vec<u8>)> {
    let mut out: Vec<(String, Vec<u8>)> = vec![];
    let r = pjalign::fastq::try_open_reader(path).unwrap_or_else(|e| die(&format!("{path}: {e}")));
    for l in r.lines() {
        let l = l.unwrap_or_else(|e| die(&format!("{path}: {e}")));
        if let Some(h) = l.strip_prefix('>') {
            out.push((h.split_whitespace().next().unwrap_or("").to_string(), vec![]));
        } else if let Some(s) = out.last_mut() {
            s.1.extend(l.trim_end().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    out
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', x => x }).collect()
}

fn other_base(b: u8, rng: &mut Rng) -> u8 {
    let i = b"ACGT".iter().position(|&x| x == b).unwrap_or(0) as u64;
    b"ACGT"[((i + 1 + rng.below(3)) % 4) as usize]
}

/// one read from a template: sample variation (SNVs 1/1000, small insertions and deletions 1/20000
/// each) and sequencing errors that rise towards the 3' end (0.1 % to 1 %), qualities to match
fn make_read(src: &[u8], len: usize, variation: bool, rng: &mut Rng) -> (Vec<u8>, Vec<u8>) {
    let mut s = Vec::with_capacity(len);
    let mut i = 0;
    while s.len() < len && i < src.len() {
        let u = if variation { rng.unif() } else { 1.0 };
        if u < 0.001 {
            s.push(other_base(src[i], rng));
            i += 1;
        } else if u < 0.00105 {
            for _ in 0..1 + rng.below(4) {
                s.push(b"ACGT"[rng.below(4) as usize]);
            }
        } else if u < 0.0011 {
            i += 1 + rng.below(4) as usize;
        } else {
            s.push(src[i]);
            i += 1;
        }
    }
    s.truncate(len);
    let mut q = Vec::with_capacity(s.len());
    for (k, b) in s.iter_mut().enumerate() {
        let e = 0.001 + 0.009 * (k as f64 / len as f64).powi(2);
        if rng.unif() < e {
            *b = other_base(*b, rng);
            q.push(b'!' + 2);
        } else {
            q.push(b'!' + (-10.0 * e.log10()).round() as u8);
        }
    }
    (s, q)
}

/// gapless block of a chain: haplotype start, length, reference contig and start, reverse strand
/// (`r` is then the reference position of the block's first haplotype base), reference span of the chain
struct Block {
    h: u64,
    n: u64,
    chrom: usize,
    r: u64,
    rev: bool,
    span: u64,
}

/// reference positions of the bases of an assembled haplotype, from a UCSC chain file
struct Lift {
    chroms: Vec<String>,
    /// per haplotype contig, sorted by haplotype position, without overlaps (longer chains first)
    blocks: HashMap<String, Vec<Block>>,
}

impl Lift {
    fn load(path: &str) -> Lift {
        let r = pjalign::fastq::try_open_reader(path).unwrap_or_else(|e| die(&format!("{path}: {e}")));
        let mut l = Lift { chroms: vec![], blocks: HashMap::new() };
        let num = |x: &str| -> u64 { x.parse().unwrap_or_else(|_| die(&format!("{path}: not a chain file ({x})"))) };
        // the chain being read: haplotype contig and size, reverse, positions on both, reference span
        let mut cur: Option<(String, u64, bool, usize, u64, u64, u64)> = None;
        for line in r.lines() {
            let line = line.unwrap_or_else(|e| die(&format!("{path}: {e}")));
            let f: Vec<&str> = line.split_whitespace().collect();
            if f.first() == Some(&"chain") {
                if f.len() < 12 || f[4] != "+" {
                    die(&format!("{path}: chain header not understood: {line}"));
                }
                let chrom = l.chroms.iter().position(|c| c == f[2]).unwrap_or_else(|| {
                    l.chroms.push(f[2].to_string());
                    l.chroms.len() - 1
                });
                cur = Some((f[7].to_string(), num(f[8]), f[9] == "-", chrom, num(f[5]), num(f[10]), num(f[6]) - num(f[5])));
            } else if let (Some((contig, size, rev, chrom, t, q, span)), true) = (cur.as_mut(), f.len() == 1 || f.len() == 3) {
                let n = num(f[0]);
                let b = if *rev {
                    Block { h: *size - *q - n, n, chrom: *chrom, r: *t + n - 1, rev: true, span: *span }
                } else {
                    Block { h: *q, n, chrom: *chrom, r: *t, rev: false, span: *span }
                };
                l.blocks.entry(contig.clone()).or_default().push(b);
                if f.len() == 3 {
                    *t += n + num(f[1]);
                    *q += n + num(f[2]);
                }
            }
        }
        for b in l.blocks.values_mut() {
            b.sort_by_key(|x| (x.h, std::cmp::Reverse(x.span)));
            let mut keep: Vec<Block> = vec![];
            for x in b.drain(..) {
                match keep.last() {
                    Some(k) if x.h < k.h + k.n => {
                        if x.span > k.span {
                            keep.pop();
                            keep.push(x);
                        }
                    }
                    _ => keep.push(x),
                }
            }
            *b = keep;
        }
        l
    }

    /// contig, 1-based leftmost reference position of the read from `[a, b)`, and whether the reference
    /// has the sequence (at least half of the bases); else the position of the nearest base it has
    fn place(&self, contig: &str, a: u64, b: u64) -> Option<(usize, i64, bool)> {
        let v = self.blocks.get(contig)?;
        let i = v.partition_point(|x| x.h + x.n <= a);
        let hit: Vec<&Block> = v[i..].iter().take_while(|x| x.h < b).collect();
        let over = |x: &Block| (x.h + x.n).min(b) - x.h.max(a);
        if let Some(best) = hit.iter().max_by_key(|x| over(x)) {
            let same: Vec<&&Block> = hit.iter().filter(|x| x.chrom == best.chrom && x.rev == best.rev).collect();
            if same.iter().map(|x| over(x)).sum::<u64>() * 2 >= b - a {
                // the outermost base on the left side of the reference; bases before it are clipped
                let p = if best.rev {
                    let x = same[same.len() - 1];
                    let e = (x.h + x.n).min(b) - 1;
                    x.r as i64 - (e - x.h) as i64 - (b - 1 - e) as i64
                } else {
                    let x = same[0];
                    let s = x.h.max(a);
                    (x.r + s - x.h) as i64 - (s - a) as i64
                };
                return Some((best.chrom, p + 1, true));
            }
        }
        let near = [i.checked_sub(1).map(|j| &v[j]), v.get(i)].into_iter().flatten().min_by_key(|x| x.h.saturating_sub(b).max(a.saturating_sub(x.h + x.n)))?;
        Some((near.chrom, near.r as i64 + 1, false))
    }

    /// 1-based rightmost reference position of a read that the reference has, as `place` gives the leftmost
    fn place_end(&self, contig: &str, a: u64, b: u64) -> Option<i64> {
        let (chrom, ..) = self.place(contig, a, b).filter(|x| x.2)?;
        let v = self.blocks.get(contig)?;
        let hit = || v[v.partition_point(|x| x.h + x.n <= a)..].iter().take_while(|x| x.h < b);
        let over = |x: &Block| (x.h + x.n).min(b) - x.h.max(a);
        let rev = hit().max_by_key(|x| over(x))?.rev;
        let mut same = hit().filter(|x| x.chrom == chrom && x.rev == rev);
        Some(if rev {
            let x = same.next()?;
            let s = x.h.max(a);
            x.r as i64 - (s - x.h) as i64 + (s - a) as i64 + 1
        } else {
            let x = same.last()?;
            let e = (x.h + x.n).min(b) - 1;
            (x.r + e - x.h) as i64 + (b - 1 - e) as i64 + 1
        })
    }

    /// the stretch of the haplotype that belongs to a region of the reference (from long chains)
    fn region(&self, chrom: &str, s: u64, e: u64) -> Option<(String, u64, u64)> {
        let c = self.chroms.iter().position(|x| x == chrom)?;
        let mut best: Option<(u64, String, u64, u64)> = None;
        for (name, v) in &self.blocks {
            let (mut n, mut lo, mut hi) = (0, u64::MAX, 0);
            for b in v.iter().filter(|b| b.chrom == c && b.span >= 100_000) {
                let (r0, r1) = if b.rev { (b.r + 1 - b.n, b.r + 1) } else { (b.r, b.r + b.n) };
                if r0 < e && r1 > s {
                    n += b.n;
                    lo = lo.min(b.h);
                    hi = hi.max(b.h + b.n);
                }
            }
            if n > best.as_ref().map_or(0, |x| x.0) {
                best = Some((n, name.clone(), lo, hi));
            }
        }
        best.map(|(_, name, lo, hi)| (name, lo, hi))
    }
}

fn simulate(v: &[String]) {
    let opts = ["--chain", "--name", "--regions", "--out", "--depth-target", "--depth-genome", "--flank", "--seed", "--ends"];
    let pos = positional(v, &opts);
    let [reference] = pos[..] else { die("simulate REF.fa --regions R.bed --out PREFIX") };
    let regions = read_bed(&arg(v, "--regions").unwrap_or_else(|| die("--regions is needed")));
    // --ends alone writes the truth of a set again (same seed) without its reads
    let mut ends = arg(v, "--ends").map(|p| io::BufWriter::new(std::fs::File::create(&p).unwrap_or_else(|e| die(&format!("{p}: {e}")))));
    let out = arg(v, "--out");
    if out.is_none() && ends.is_none() {
        die("--out is needed");
    }
    let dt: f64 = arg(v, "--depth-target").and_then(|x| x.parse().ok()).unwrap_or(30.0);
    let dg: f64 = arg(v, "--depth-genome").and_then(|x| x.parse().ok()).unwrap_or(2.0);
    let flank: u64 = arg(v, "--flank").and_then(|x| x.parse().ok()).unwrap_or(2000);
    let lift = arg(v, "--chain").map(|p| Lift::load(&p));
    let mut rng = Rng(arg(v, "--seed").and_then(|x| x.parse().ok()).unwrap_or(1));
    let (rl, ins_mu, ins_sd) = (150usize, 400.0, 60.0);
    eprintln!("pjalign-validate: loading {reference}");
    let fa = load_fasta(reference);
    let gz = |p: String| flate2::write::GzEncoder::new(io::BufWriter::new(std::fs::File::create(&p).unwrap_or_else(|e| die(&format!("{p}: {e}")))), flate2::Compression::fast());
    let mut w = out.as_ref().map(|out| [gz(format!("{out}.R1.fq.gz")), gz(format!("{out}.R2.fq.gz"))]);
    // sampling plan: (contig, start, end, pairs)
    let mut plan: Vec<(usize, u64, u64, u64)> = vec![];
    for (c, s, e) in &regions {
        if let Some(l) = &lift {
            let (name, lo, hi) = l.region(c, s.saturating_sub(flank), e + flank).unwrap_or_else(|| die(&format!("{c}:{s}-{e} is not in the chain file")));
            let ci = fa.iter().position(|x| x.0 == name).unwrap_or_else(|| die(&format!("{name} of the chain file is not in {reference}")));
            eprintln!("pjalign-validate: {c}:{s}-{e} is {name}:{lo}-{hi}");
            plan.push((ci, lo, hi, ((hi - lo) as f64 * dt / (2 * rl) as f64) as u64));
            continue;
        }
        let ci = fa.iter().position(|x| &x.0 == c).unwrap_or_else(|| die(&format!("region on {c}, not in the reference")));
        let (s, e) = (s.saturating_sub(flank), (e + flank).min(fa[ci].1.len() as u64));
        plan.push((ci, s, e, ((e - s) as f64 * dt / (2 * rl) as f64) as u64));
    }
    for (ci, (_, seq)) in fa.iter().enumerate() {
        plan.push((ci, 0, seq.len() as u64, (seq.len() as f64 * dg / (2 * rl) as f64) as u64));
    }
    let mut n = 0u64;
    // read names of two haplotypes can go into one file
    let hap = arg(v, "--name").unwrap_or_else(|| "sim".into());
    for (ci, s, e, pairs) in plan {
        let (name, seq) = (&fa[ci].0, &fa[ci].1);
        let (mut made, mut tries) = (0u64, 0u64);
        while made < pairs && tries < pairs * 20 + 100 {
            tries += 1;
            let ins = (ins_mu + ins_sd * rng.normal()).round().clamp(2.0 * rl as f64 - 50.0, 1000.0) as u64;
            if e - s <= ins {
                break;
            }
            let p = s + rng.below(e - s - ins);
            let frag = &seq[p as usize..(p + ins) as usize];
            // fragments with N are not sequenced
            if frag.iter().any(|&b| !matches!(b, b'A' | b'C' | b'G' | b'T')) {
                continue;
            }
            let rc = revcomp(frag);
            let (fwd_read, rev_read) = (make_read(frag, rl, lift.is_none(), &mut rng), make_read(&rc, rl, lift.is_none(), &mut rng));
            // leftmost reference position (1-based) of each mate
            let (lf, lr) = (p + 1, p + ins - rl as u64 + 1);
            let flip = rng.below(2) == 1;
            let (r1, r2, p1, p2, o) = if flip { (rev_read, fwd_read, lr, lf, 'r') } else { (fwd_read, rev_read, lf, lr, 'f') };
            n += 1;
            let id = match &lift {
                None => format!("sim{n}:{name}:{p1}:{p2}:{o}"),
                Some(l) => {
                    let at = [p1, p2].map(|p| l.place(name, p - 1, p - 1 + rl as u64));
                    // mates of one pair on two contigs of the reference: the second one has no place
                    let chrom = at.iter().flatten().find(|x| x.2).or(at.iter().flatten().next()).map(|x| x.0);
                    let on = at.map(|x| x.filter(|x| Some(x.0) == chrom));
                    let lost: String = (0..2).filter(|&k| !on[k].is_some_and(|x| x.2)).map(|k| ['1', '2'][k]).collect();
                    let pos = on.map(|x| x.map_or(0, |x| x.1));
                    format!("{hap}{n}:{}:{}:{}:{o}{lost}", chrom.map_or("none", |c| l.chroms[c].as_str()), pos[0], pos[1])
                }
            };
            // pairs with a mate whose two ends are not one read length apart on the reference
            if let (Some(f), Some(l)) = (&mut ends, &lift) {
                let e = [p1, p2].map(|p| l.place_end(name, p - 1, p - 1 + rl as u64).unwrap_or(0));
                let s = truth(&id).map_or([0; 2], |x| x.1);
                if (0..2).any(|k| e[k] > 0 && e[k] != s[k] + rl as i64 - 1) {
                    writeln!(f, "{id}\t{}\t{}", e[0], e[1]).unwrap();
                }
            }
            for (w, r) in w.iter_mut().flatten().zip([&r1, &r2]) {
                w.write_all(format!("@{id}\n").as_bytes()).unwrap();
                w.write_all(&r.0).unwrap();
                w.write_all(b"\n+\n").unwrap();
                w.write_all(&r.1).unwrap();
                w.write_all(b"\n").unwrap();
            }
            made += 1;
        }
    }
    if let Some(mut f) = ends {
        f.flush().unwrap();
    }
    for w in w.into_iter().flatten() {
        w.finish().unwrap().flush().unwrap();
    }
    eprintln!("pjalign-validate: {n} read pairs{}", out.map_or(String::new(), |o| format!(" in {o}.R1.fq.gz / {o}.R2.fq.gz")));
}

#[derive(Default, Clone, Copy)]
struct Tally {
    n: u64,
    correct: u64,
    correct_sure: u64,
    wrong_sure: u64,
    wrong_low: u64,
    missing: u64,
}

/// truth from the read name: sim<i>:<chrom>:<pos R1>:<pos R2>:<f|r> (chrom may contain ':')
fn truth(name: &str) -> Option<(String, [i64; 2])> {
    let f: Vec<&str> = name.rsplitn(4, ':').collect();
    if f.len() != 4 {
        return None;
    }
    let chrom = f[3].split_once(':')?.1.to_string();
    Some((chrom, [f[2].parse().ok()?, f[1].parse().ok()?]))
}

/// a mate from sequence that the reference lacks (simulate --chain)
fn lost(name: &str, mate: u8) -> bool {
    name.rsplit(':').next().is_some_and(|o| o.contains(if mate == 0 { '1' } else { '2' }))
}

fn leading_clip(cigar: &str) -> i64 {
    let mut n = 0i64;
    for c in cigar.chars() {
        if let Some(d) = c.to_digit(10) {
            n = n * 10 + d as i64;
        } else {
            return if c == 'S' || c == 'H' { n } else { 0 };
        }
    }
    0
}

/// bases from the leftmost to the rightmost one of the read on the reference, clipped ends included
fn span(cigar: &str) -> i64 {
    let (mut n, mut t) = (0i64, 0i64);
    for c in cigar.chars() {
        if let Some(d) = c.to_digit(10) {
            n = n * 10 + d as i64;
        } else {
            if matches!(c, 'M' | 'D' | 'N' | '=' | 'X' | 'S' | 'H') {
                t += n;
            }
            n = 0;
        }
    }
    t
}

fn append(out: Option<String>, head: &str, line: &str) {
    match out {
        Some(o) => {
            let new = !std::path::Path::new(&o).exists();
            let mut f = std::fs::OpenOptions::new().create(true).append(true).open(&o).unwrap_or_else(|e| die(&format!("{o}: {e}")));
            if new {
                f.write_all(head.as_bytes()).unwrap();
            }
            f.write_all(line.as_bytes()).unwrap();
        }
        None => print!("{head}{line}"),
    }
}

fn eval(v: &[String]) {
    let opts = ["--regions", "--label", "--out", "--all", "--exclude", "--tol", "--ends"];
    let tol: i64 = arg(v, "--tol").and_then(|x| x.parse().ok()).unwrap_or(TOL);
    let regions = read_bed(&arg(v, "--regions").unwrap_or_else(|| die("--regions is needed")));
    let label = arg(v, "--label").unwrap_or_else(|| "tool".into());
    let pos = positional(v, &opts);
    let [path] = pos[..] else { die("eval: one SAM file") };
    let all: u64 = arg(v, "--all").and_then(|x| x.parse().ok()).unwrap_or(0);
    // reads no aligner can place (from `resolve`): left out of the judgement, counted apart
    let exclude: std::collections::HashSet<(String, u8)> = arg(v, "--exclude")
        .map(|p| std::fs::read_to_string(&p).unwrap_or_else(|e| die(&format!("{p}: {e}"))).lines().filter_map(|l| { let (a, b) = l.split_once('\t')?; Some((a.to_string(), b.parse().ok()?)) }).collect())
        .unwrap_or_default();
    // where the right ends of the reads lie (simulate --ends): a read is then right when one of its two
    // ends is. Behind an insertion that the reference lacks, the start alone says nothing
    let ends: Option<HashMap<String, [i64; 2]>> = arg(v, "--ends").map(|p| {
        let t = std::fs::read_to_string(&p).unwrap_or_else(|e| die(&format!("{p}: {e}")));
        t.lines().filter_map(|l| { let mut f = l.split('\t'); Some((f.next()?.to_string(), [f.next()?.parse().ok()?, f.next()?.parse().ok()?])) }).collect()
    });
    let inside = |c: &str, p: i64| regions.iter().any(|(rc, s, e)| rc == c && p > *s as i64 && p <= *e as i64);
    // primary alignment per (read, mate): chrom, leftmost and rightmost incl. clips, mapq
    let mut prim: HashMap<(String, u8), (String, i64, i64, u8)> = HashMap::new();
    let r: Box<dyn BufRead> = if path == "-" { Box::new(BufReader::new(io::stdin())) } else { Box::new(BufReader::with_capacity(1 << 20, std::fs::File::open(path).unwrap_or_else(|e| die(&format!("{path}: {e}"))))) };
    for l in r.lines() {
        let l = l.unwrap();
        if l.starts_with('@') {
            continue;
        }
        let f: Vec<&str> = l.splitn(7, '\t').collect();
        let flag: u16 = f[1].parse().unwrap_or(4);
        if flag & 0x904 != 0 {
            continue;
        }
        let mate = if flag & 0x80 != 0 { 1 } else { 0 };
        let pos: i64 = f[3].parse().unwrap_or(0) - leading_clip(f[5]);
        prim.insert((f[0].to_string(), mate), (f[2].to_string(), pos, pos + span(f[5]) - 1, f[4].parse().unwrap_or(0)));
    }
    // reads from inside the regions are judged one by one; those the tool did not report at all
    // are the difference to --all (from `count`)
    let mut gap = [0u64; 2];
    let (mut tin, mut tout) = (Tally::default(), Tally::default());
    for (key, (c, p, pe, q)) in &prim {
        let Some((tc, tp)) = truth(&key.0) else { continue };
        let t = tp[key.1 as usize];
        let end = || ends.as_ref().and_then(|m| m.get(&key.0)).map(|e| e[key.1 as usize]).filter(|&e| e > 0);
        let ok = *c == tc && ((p - t).abs() <= tol || end().is_some_and(|e| (pe - e).abs() <= tol));
        if exclude.contains(key) {
            continue;
        }
        if lost(&key.0, key.1) {
            if inside(c, *p) && *q >= MAPQ_SURE {
                gap[if *c == tc && (p - t).abs() <= 100_000 { 0 } else { 1 }] += 1;
            }
            continue;
        }
        if inside(&tc, t) {
            tin.n += 1;
            if ok {
                tin.correct += 1;
                if *q >= MAPQ_SURE {
                    tin.correct_sure += 1;
                }
            } else if *q >= MAPQ_SURE {
                tin.wrong_sure += 1;
            } else {
                tin.wrong_low += 1;
            }
        } else if inside(c, *p) {
            // a read from elsewhere placed into the regions
            if *q >= MAPQ_SURE {
                tout.wrong_sure += 1;
            } else {
                tout.wrong_low += 1;
            }
        }
    }
    let excl_in = exclude.iter().filter(|k| truth(&k.0).is_some_and(|(tc, tp)| inside(&tc, tp[k.1 as usize]))).count();
    let all = all.saturating_sub(excl_in as u64);
    if all > tin.n {
        tin.missing = all - tin.n;
        tin.n = all;
    }
    let line = format!("{label}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n", tin.n, tin.correct, tin.correct_sure, tin.wrong_sure, tin.wrong_low, tin.missing, tout.wrong_sure, tout.wrong_low);
    let head = "tool\treads_in_regions\tcorrect\tcorrect_mapq20\twrong_mapq20\twrong_low_mapq\tnot_aligned\tforeign_in_regions_mapq20\tforeign_in_regions_low_mapq\n";
    append(arg(v, "--out"), head, &line);
    if gap != [0; 2] {
        eprintln!("pjalign-validate: {label}: from sequence that the reference lacks, in the regions with MAPQ >= {MAPQ_SURE}: {} within 100 kb of its place, {} from elsewhere", gap[0], gap[1]);
    }
}

/// count the simulated reads from inside the regions (both mates of each pair)
fn count(v: &[String]) {
    let regions = read_bed(&arg(v, "--regions").unwrap_or_else(|| die("--regions is needed")));
    let pos = positional(v, &["--regions"]);
    let [path] = pos[..] else { die("count --regions R.bed PREFIX.R1.fq.gz") };
    let mut r = pjalign::fastq::try_open_reader(path).unwrap_or_else(|e| die(&format!("{path}: {e}")));
    let mut n = 0u64;
    loop {
        let b = pjalign::fastq::read_fq_res(&mut *r, 100_000).unwrap_or_else(|e| die(&e.to_string()));
        if b.is_empty() {
            break;
        }
        for x in b {
            if let Some((c, p)) = truth(&x.name) {
                n += p.iter().enumerate().filter(|(k, _)| !lost(&x.name, *k as u8)).filter(|&(_, &t)| regions.iter().any(|(rc, s, e)| *rc == c && t > *s as i64 && t <= *e as i64)).count() as u64;
            }
        }
    }
    println!("{n}");
}

#[cfg(unix)]
fn child_usage() -> (f64, u64) {
    // CPU seconds (user + system) and peak resident memory of the finished child
    let mut ru: libc::rusage = unsafe { std::mem::zeroed() };
    unsafe { libc::getrusage(libc::RUSAGE_CHILDREN, &mut ru) };
    let cpu = ru.ru_utime.tv_sec as f64 + ru.ru_utime.tv_usec as f64 / 1e6 + ru.ru_stime.tv_sec as f64 + ru.ru_stime.tv_usec as f64 / 1e6;
    // Linux reports kilobytes, macOS bytes
    let rss = if cfg!(target_os = "macos") { ru.ru_maxrss as u64 } else { ru.ru_maxrss as u64 * 1024 };
    (cpu, rss)
}
#[cfg(not(unix))]
fn child_usage() -> (f64, u64) {
    (f64::NAN, 0)
}

fn run(v: &[String]) {
    let label = arg(v, "--label").unwrap_or_else(|| "tool".into());
    let Some(dash) = v.iter().position(|x| x == "--") else { die("run --label NAME [--out TIMES.tsv] [--stdout FILE] -- COMMAND ...") };
    let (head_args, cmd) = (&v[..dash], &v[dash + 1..]);
    let t0 = std::time::Instant::now();
    let mut c = std::process::Command::new(&cmd[0]);
    c.args(&cmd[1..]);
    if let Some(s) = arg(head_args, "--stdout") {
        c.stdout(std::fs::File::create(&s).unwrap_or_else(|e| die(&format!("{s}: {e}"))));
    }
    let st = c.status().unwrap_or_else(|e| die(&format!("{}: {e}", cmd[0])));
    let wall = t0.elapsed().as_secs_f64();
    let (cpu, rss) = child_usage();
    if !st.success() {
        die(&format!("{} failed: {st}", cmd[0]));
    }
    append(arg(head_args, "--out"), "tool\twall_s\tcpu_s\tpeak_mb\n", &format!("{label}\t{wall:.2}\t{cpu:.2}\t{:.0}\n", rss as f64 / 1e6));
}

fn table(v: &[String]) {
    let mut tm: HashMap<String, Vec<Vec<f64>>> = HashMap::new();
    if let Some(t) = arg(v, "--times") {
        for l in std::fs::read_to_string(&t).unwrap_or_else(|e| die(&format!("{t}: {e}"))).lines().skip(1) {
            let f: Vec<&str> = l.split('\t').collect();
            tm.entry(f[0].to_string()).or_default().push(f[1..].iter().map(|x| x.parse().unwrap_or(f64::NAN)).collect());
        }
    }
    // median over repeated runs, as the rules ask for short runs
    let med = |label: &str, col: usize| -> String {
        let mut x: Vec<f64> = tm.get(label).map(|r| r.iter().map(|z| z[col]).collect()).unwrap_or_default();
        if x.is_empty() {
            return "-".into();
        }
        x.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let m = x[x.len() / 2];
        if x.len() > 1 { format!("{m:.1} (median of {})", x.len()) } else { format!("{m:.1}") }
    };
    println!("| tool | reads from the regions | placed correctly | correct, MAPQ ≥ 20 | wrong, MAPQ ≥ 20 | wrong, MAPQ < 20 | not aligned | reads from elsewhere in the regions, MAPQ ≥ 20 | wall s | CPU s | peak MB |");
    println!("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
    for p in positional(v, &["--times"]) {
        for l in std::fs::read_to_string(p).unwrap_or_else(|e| die(&format!("{p}: {e}"))).lines().skip(1) {
            let f: Vec<&str> = l.split('\t').collect();
            let n: f64 = f[1].parse().unwrap_or(0.0);
            let pc = |k: usize| format!("{} ({:.3} %)", f[k], 100.0 * f[k].parse::<f64>().unwrap_or(0.0) / n.max(1.0));
            println!("| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |", f[0], f[1], pc(2), pc(3), pc(4), pc(5), pc(6), f[7], med(f[0], 0), med(f[0], 1), med(f[0], 2));
        }
    }
}

/// Reads that no aligner can place: the reference window at the read's origin and the window at a
/// place where some tool put it differ in at most 2 bases (either strand, shifts up to 3). Each read
/// carries per-read variation and sequencing errors of about that size, so such copies cannot be
/// told apart. Candidates come from the primary alignments in all given SAM files. Writes one
/// read name and mate per line.
fn resolve(v: &[String]) {
    let opts = ["--ref", "--regions", "--out"];
    let reference = arg(v, "--ref").unwrap_or_else(|| die("--ref is needed"));
    let regions = read_bed(&arg(v, "--regions").unwrap_or_else(|| die("--regions is needed")));
    let out = arg(v, "--out").unwrap_or_else(|| die("--out is needed"));
    let inside = |c: &str, p: i64| regions.iter().any(|(rc, s, e)| rc == c && p > *s as i64 && p <= *e as i64);
    let mut cand: HashMap<(String, u8), Vec<(String, i64)>> = HashMap::new();
    for path in positional(v, &opts) {
        for l in BufReader::with_capacity(1 << 20, std::fs::File::open(path).unwrap_or_else(|e| die(&format!("{path}: {e}")))).lines() {
            let l = l.unwrap();
            if l.starts_with('@') {
                continue;
            }
            let f: Vec<&str> = l.splitn(7, '\t').collect();
            let flag: u16 = f[1].parse().unwrap_or(4);
            if flag & 0x904 != 0 {
                continue;
            }
            let Some((tc, tp)) = truth(f[0]) else { continue };
            let mate = if flag & 0x80 != 0 { 1 } else { 0 };
            let t = tp[mate as usize];
            let pos: i64 = f[3].parse().unwrap_or(0) - leading_clip(f[5]);
            // a read from inside placed elsewhere, or (FOREIGN) a read from elsewhere placed inside:
            // both are unresolvable when the two places carry the same 150 bases within 2 differences
            if (inside(&tc, t) || inside(f[2], pos)) && !(f[2] == tc && (pos - t).abs() <= TOL) {
                cand.entry((f[0].to_string(), mate)).or_default().push((f[2].to_string(), pos));
            }
        }
    }
    eprintln!("pjalign-validate: {} reads placed elsewhere by some tool; loading {reference}", cand.len());
    let fa: HashMap<String, Vec<u8>> = load_fasta(&reference).into_iter().collect();
    let win = |c: &str, p: i64| -> Option<&[u8]> {
        let s = fa.get(c)?;
        let a = (p - 1).max(0) as usize;
        s.get(a..a + 150)
    };
    let ham = |a: &[u8], b: &[u8]| a.iter().zip(b).filter(|(x, y)| x != y).count();
    let mut keys: Vec<&(String, u8)> = cand.keys().collect();
    keys.sort();
    let mut w = io::BufWriter::new(std::fs::File::create(&out).unwrap_or_else(|e| die(&format!("{out}: {e}"))));
    let mut n = 0;
    for k in keys {
        let (tc, tp) = truth(&k.0).unwrap();
        let Some(o) = win(&tc, tp[k.1 as usize]) else { continue };
        let oc = revcomp(o);
        let same = cand[k].iter().any(|(c, p)| (-3..=3).any(|d| win(c, p + d).is_some_and(|x| ham(o, x).min(ham(&oc, x)) <= 2)));
        if same {
            n += 1;
            writeln!(w, "{}\t{}", k.0, k.1).unwrap();
        }
    }
    eprintln!("pjalign-validate: {n} reads cannot be placed by any aligner (copy within 2 bases)");
}

/// BAM to SAM text on standard output (to compare BAM files record by record)
fn view(v: &[String]) {
    use noodles::sam::alignment::io::Write as _;
    let [path] = &v[..] else { die("view FILE.bam") };
    let mut r = noodles::bam::io::reader::Builder::default().build_from_path(path).unwrap_or_else(|e| die(&format!("{path}: {e}")));
    let header = r.read_header().unwrap_or_else(|e| die(&format!("{path}: {e}")));
    let mut w = noodles::sam::io::Writer::new(io::BufWriter::new(io::stdout().lock()));
    w.write_header(&header).unwrap();
    for rec in r.records() {
        let rec = rec.unwrap_or_else(|e| die(&format!("{path}: {e}")));
        w.write_alignment_record(&header, &rec).unwrap();
    }
}

fn main() {
    let v: Vec<String> = std::env::args().skip(1).collect();
    match v.first().map(|s| s.as_str()) {
        Some("simulate") => simulate(&v[1..]),
        Some("count") => count(&v[1..]),
        Some("run") => run(&v[1..]),
        Some("eval") => eval(&v[1..]),
        Some("table") => table(&v[1..]),
        Some("view") => view(&v[1..]),
        Some("resolve") => resolve(&v[1..]),
        Some("--version") => println!("pjalign-validate {}", pjalign::VERSION),
        _ => {
            eprintln!("usage: pjalign-validate simulate|count|run|eval|table ... (see docs/validierung.md)");
            std::process::exit(2)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lift_follows_gaps_and_strand() {
        let p = std::env::temp_dir().join(format!("pjalign-lift-{}.chain", std::process::id()));
        // chr1:100-300 = h:0-210 with 10 extra bases of the haplotype after 100; chr2:50-150 = h:300-400 reversed
        std::fs::write(&p, "chain 1 chr1 1000 + 100 300 h 1000 + 0 210 1\n100 0 10\n100\n\nchain 1 chr2 1000 + 50 150 h 1000 - 600 700 2\n100\n").unwrap();
        let l = Lift::load(p.to_str().unwrap());
        std::fs::remove_file(&p).unwrap();
        let at = |a, b| l.place("h", a, b).map(|(c, p, ok)| (l.chroms[c].as_str(), p, ok));
        assert_eq!(at(0, 20), Some(("chr1", 101, true)));
        assert_eq!(at(110, 130), Some(("chr1", 201, true)));
        // starts in the extra bases: they count as clipped
        assert_eq!(at(105, 125), Some(("chr1", 196, true)));
        // mostly extra bases
        assert_eq!(at(98, 110).map(|x| x.2), Some(false));
        // reverse: the last base of the haplotype is the leftmost of the reference
        assert_eq!(at(380, 400), Some(("chr2", 51, true)));
        assert_eq!(at(300, 320), Some(("chr2", 131, true)));
        assert!(at(500, 520).is_some_and(|x| !x.2));
        assert!(l.place("other", 0, 10).is_none());
        // the right end: over the 10 extra bases it lies 10 bases closer than the read is long
        let end = |a, b| l.place_end("h", a, b);
        assert_eq!((at(90, 115), end(90, 115)), (Some(("chr1", 191, true)), Some(205)));
        assert_eq!((end(0, 20), end(380, 400), end(300, 320)), (Some(120), Some(70), Some(150)));
        assert_eq!((end(98, 110), end(500, 520)), (None, None));
    }

    #[test]
    fn span_counts_reference_and_clips() {
        assert_eq!((span("38S112M"), span("10M5I20M7D30M5S"), span("*")), (150, 72, 0));
    }
}
