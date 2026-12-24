//! pjalign command line: `pjalign map`, `pjalign index`, `pjalign faidx`.
use pjalign::{sam, targeted};
use std::io::{self, Write};

/// large tables (k-mer index, filters) on 2 MB pages where Linux allows it: they are read at random,
/// and with 4 kB pages nearly every lookup also misses the TLB. `PJALIGN_HUGE=0`: not asked for.
#[cfg(target_os = "linux")]
struct HugeAlloc;

#[cfg(target_os = "linux")]
static HUGE_ON: std::sync::atomic::AtomicU8 = std::sync::atomic::AtomicU8::new(2);

#[cfg(target_os = "linux")]
fn advise(p: *mut u8, size: usize) {
    const MIN: usize = 16 << 20;
    if size < MIN || p.is_null() {
        return;
    }
    let on = match HUGE_ON.load(std::sync::atomic::Ordering::Relaxed) {
        2 => {
            // no allocation here: read the environment without building a String
            let v = std::env::var_os("PJALIGN_HUGE").is_none_or(|v| v != "0");
            HUGE_ON.store(v as u8, std::sync::atomic::Ordering::Relaxed);
            v
        }
        x => x == 1,
    };
    if on {
        let a = (p as usize + (1 << 21) - 1) & !((1 << 21) - 1);
        let e = (p as usize + size) & !((1 << 21) - 1);
        if e > a {
            unsafe { libc::madvise(a as *mut libc::c_void, e - a, libc::MADV_HUGEPAGE) };
        }
    }
}

#[cfg(target_os = "linux")]
unsafe impl std::alloc::GlobalAlloc for HugeAlloc {
    unsafe fn alloc(&self, l: std::alloc::Layout) -> *mut u8 {
        let p = unsafe { std::alloc::System.alloc(l) };
        advise(p, l.size());
        p
    }
    unsafe fn alloc_zeroed(&self, l: std::alloc::Layout) -> *mut u8 {
        let p = unsafe { std::alloc::System.alloc_zeroed(l) };
        advise(p, l.size());
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: std::alloc::Layout) {
        unsafe { std::alloc::System.dealloc(p, l) }
    }
    unsafe fn realloc(&self, p: *mut u8, l: std::alloc::Layout, n: usize) -> *mut u8 {
        let q = unsafe { std::alloc::System.realloc(p, l, n) };
        advise(q, n);
        q
    }
}

#[cfg(target_os = "linux")]
#[global_allocator]
static GLOBAL: HugeAlloc = HugeAlloc;

const USAGE: &str = "pjalign {VERSION}: own short-read aligner (PJ Labs), research use only

usage:
  pjalign map [options] REF.fa R1.fastq.gz R2.fastq.gz
      --regions FILE.bed   align to these regions of REF (targeted mode, needs REF.fai);
                           reads from the rest of the genome are filtered out or get MAPQ 0
      --flank N            bases added on both sides of each region (default 2000)
      --variants FILE.fa   other haplotypes of the regions (for example the alternate contigs of
                           GRCh38 for the MHC and the KIR genes): their reads pass the read filter
                           too, positions stay on REF
      --panel              REF is a small panel FASTA (alleles of a gene family); every pair is aligned
      -o OUT.bam|OUT.sam   output (default: SAM to standard output); BAM gets a .bai index
      -t N                 threads (default: all cores); the output does not depend on it
      --no-markdup         do not mark duplicates
  pjalign index REF.fa --regions FILE.bed [--flank N] [--variants FILE.fa]
                           scan REF once for the genome-unique 31-mers and decoys of the regions
                           (cached next to REF, map reuses it)
  pjalign faidx REF.fa     write REF.fa.fai
  pjalign --version
";

fn usage() -> ! {
    eprint!("{}", USAGE.replace("{VERSION}", pjalign::VERSION));
    std::process::exit(2)
}

fn fail(e: io::Error) -> ! {
    let m = e.to_string();
    if m.starts_with("PA-E") {
        eprintln!("pjalign: error {m}");
    } else {
        eprintln!("pjalign: error PA-E099 {m}");
    }
    std::process::exit(1)
}

/// BED intervals (0-based, end exclusive) with the flank added on both sides
fn read_bed(path: &str, flank: u64) -> io::Result<Vec<(String, u64, u64)>> {
    let text = std::fs::read_to_string(path).map_err(|e| io::Error::new(e.kind(), format!("PA-E006 {path}: {e}")))?;
    let mut out = vec![];
    for (n, l) in text.lines().enumerate() {
        if l.is_empty() || l.starts_with('#') || l.starts_with("track") || l.starts_with("browser") {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        let bad = || io::Error::new(io::ErrorKind::InvalidData, format!("PA-E006 {path} line {}: expected chrom, start, end", n + 1));
        if f.len() < 3 {
            return Err(bad());
        }
        let (s, e): (u64, u64) = (f[1].trim().parse().map_err(|_| bad())?, f[2].trim().parse().map_err(|_| bad())?);
        if e <= s {
            return Err(bad());
        }
        out.push((f[0].to_string(), s.saturating_sub(flank), e + flank));
    }
    if out.is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidData, format!("PA-E006 {path}: no region")));
    }
    Ok(out)
}

struct Args {
    pos: Vec<String>,
    regions: Option<String>,
    variants: Option<String>,
    flank: u64,
    panel: bool,
    out: Option<String>,
    threads: Option<usize>,
    markdup: bool,
}

fn parse(v: &[String]) -> Args {
    let mut a = Args { pos: vec![], regions: None, variants: None, flank: 2000, panel: false, out: None, threads: None, markdup: true };
    let mut i = 0;
    let val = |i: usize| v.get(i + 1).cloned().unwrap_or_else(|| usage());
    while i < v.len() {
        match v[i].as_str() {
            "--regions" => {
                a.regions = Some(val(i));
                i += 1;
            }
            "--variants" => {
                a.variants = Some(val(i));
                i += 1;
            }
            "--flank" => {
                a.flank = val(i).parse().unwrap_or_else(|_| usage());
                i += 1;
            }
            "-o" => {
                a.out = Some(val(i));
                i += 1;
            }
            "-t" => {
                a.threads = Some(val(i).parse().unwrap_or_else(|_| usage()));
                i += 1;
            }
            "--panel" => a.panel = true,
            "--no-markdup" => a.markdup = false,
            s if s.starts_with('-') && s.len() > 1 => usage(),
            s => a.pos.push(s.to_string()),
        }
        i += 1;
    }
    a
}

fn faidx(reference: &str) -> io::Result<()> {
    let index = noodles::fasta::fs::index(reference).map_err(|e| io::Error::new(e.kind(), format!("PA-E001 {reference}: {e}")))?;
    let mut w = noodles::fasta::fai::io::Writer::new(std::fs::File::create(format!("{reference}.fai"))?);
    w.write_index(&index)?;
    Ok(())
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let Some(cmd) = argv.first() else { usage() };
    match cmd.as_str() {
        "--version" | "-V" => println!("pjalign {}", pjalign::VERSION),
        "faidx" => {
            let a = parse(&argv[1..]);
            if a.pos.len() != 1 {
                usage();
            }
            faidx(&a.pos[0]).unwrap_or_else(|e| fail(e));
        }
        "index" => {
            let a = parse(&argv[1..]);
            let (Some(bed), [reference]) = (&a.regions, &a.pos[..]) else { usage() };
            let iv = read_bed(bed, a.flank).unwrap_or_else(|e| fail(e));
            let p = targeted::Panel::build_with(reference, &iv, "pjalign-kmers", a.variants.as_deref()).unwrap_or_else(|e| fail(e));
            println!("targets\t{}\nunique_31mers\t{}\ndecoys\t{}", p.n_targets, p.unique.as_ref().map_or(0, |u| u.len()), p.decoys.len());
        }
        "map" => {
            let a = parse(&argv[1..]);
            let [reference, r1, r2] = &a.pos[..] else { usage() };
            if let Some(t) = a.threads {
                rayon::ThreadPoolBuilder::new().num_threads(t.max(1)).build_global().ok();
            }
            let t0 = std::time::Instant::now();
            let panel = match (&a.regions, a.panel) {
                (Some(bed), false) => {
                    let iv = read_bed(bed, a.flank).unwrap_or_else(|e| fail(e));
                    targeted::Panel::build_with(reference, &iv, "pjalign-kmers", a.variants.as_deref())
                }
                (None, true) => targeted::Panel::from_panel(reference),
                _ => {
                    eprintln!("pjalign map: give either --regions FILE.bed (whole-genome reads, targeted) or --panel");
                    std::process::exit(2)
                }
            }
            .unwrap_or_else(|e| fail(e));
            let (mut recs, c) = targeted::align_fastq(&panel, r1, r2, |n| {
                if n % 2_000_000 < 200_000 {
                    eprintln!("pjalign: {n} read pairs ({:.0} s)", t0.elapsed().as_secs_f64());
                }
            })
            .unwrap_or_else(|e| fail(e));
            eprintln!("pjalign: {} read pairs, {} screened, {} aligned ({:.1} s)", c.pairs, c.screened, c.aligned, t0.elapsed().as_secs_f64());
            if std::env::var("PJALIGN_ALNSTAT").is_ok() {
                eprintln!("pjalign: {}; pairs aligned again without the anchor limit {}; 61-mer tests {}; genome checks {}, left out {}; empty retries {}; unique retries {}; blind checks {}; {}", pjalign::aln::stat(), pjalign::targeted::OCC_RETRIES.load(std::sync::atomic::Ordering::Relaxed), pjalign::targeted::U61_CALLS.load(std::sync::atomic::Ordering::Relaxed), pjalign::targeted::G_CHECKED.load(std::sync::atomic::Ordering::Relaxed), pjalign::targeted::G_DROPPED.load(std::sync::atomic::Ordering::Relaxed), pjalign::targeted::EMPTY_RETRIES.load(std::sync::atomic::Ordering::Relaxed), pjalign::targeted::UNIQ_RETRIES.load(std::sync::atomic::Ordering::Relaxed), pjalign::targeted::G_BLIND_N.load(std::sync::atomic::Ordering::Relaxed), pjalign::genome::prof());
            }
            if a.markdup {
                sam::mark_duplicates(&mut recs);
            }
            let stat = std::env::var("PJALIGN_ALNSTAT").is_ok();
            let ts = std::time::Instant::now();
            if stat {
                eprintln!("pjalign: before sort {:.2} s", t0.elapsed().as_secs_f64());
            }
            sam::sort(&mut recs);
            if stat {
                eprintln!("pjalign: sorted in {:.2} s", ts.elapsed().as_secs_f64());
            }
            let pg = ("pjalign", pjalign::VERSION);
            let res = match &a.out {
                Some(p) if p.ends_with(".bam") => sam::write_bam(p, &panel.contigs, &recs, pg),
                Some(p) => std::fs::File::create(p).and_then(|f| {
                    let mut w = io::BufWriter::new(f);
                    sam::write_sam(&mut w, &panel.contigs, &recs, pg, true)?;
                    w.flush()
                }),
                None => {
                    let mut w = io::BufWriter::new(io::stdout().lock());
                    sam::write_sam(&mut w, &panel.contigs, &recs, pg, true).and_then(|_| w.flush())
                }
            };
            res.unwrap_or_else(|e| fail(e));
            if stat {
                eprintln!("pjalign: written in {:.2} s", ts.elapsed().as_secs_f64());
            }
            // the process ends here: freeing the records and the indexes would only cost time
            std::mem::forget(recs);
            std::mem::forget(panel);
        }
        _ => usage(),
    }
}
