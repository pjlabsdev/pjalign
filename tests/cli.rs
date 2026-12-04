//! End-to-end checks of the command line on a small synthetic genome: a target gene, a diverged copy of
//! it elsewhere (paralog) and random sequence. Reads are drawn with known origin.
use std::io::Write;
use std::process::Command;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn base(&mut self) -> u8 {
        b"ACGT"[(self.next() % 4) as usize]
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }).collect()
}

/// chr1: random 60 kb with the gene at 20-30 kb; chr2: random 40 kb with a 3 % diverged copy of the gene at 10-20 kb
fn genome(dir: &std::path::Path) -> (Vec<u8>, Vec<u8>) {
    let mut r = Rng(7);
    let mut c1: Vec<u8> = (0..60_000).map(|_| r.base()).collect();
    let gene: Vec<u8> = c1[20_000..30_000].to_vec();
    let mut c2: Vec<u8> = (0..40_000).map(|_| r.base()).collect();
    for (i, &b) in gene.iter().enumerate() {
        c2[10_000 + i] = if r.next() % 100 < 3 { if b == b'A' { b'C' } else { b'A' } } else { b };
    }
    c1[59_990..].copy_from_slice(b"NNNNNNNNNN");
    let mut f = std::fs::File::create(dir.join("ref.fa")).unwrap();
    for (n, s) in [("chr1", &c1), ("chr2", &c2)] {
        writeln!(f, ">{n} test").unwrap();
        for l in s.chunks(60) {
            f.write_all(l).unwrap();
            f.write_all(b"\n").unwrap();
        }
    }
    (c1, c2)
}

/// pairs: 300 from the gene on chr1, 300 from the copy on chr2; name carries the origin
fn reads(dir: &std::path::Path, c1: &[u8], c2: &[u8]) {
    let mut r = Rng(11);
    let (mut f1, mut f2) = (std::fs::File::create(dir.join("r1.fq")).unwrap(), std::fs::File::create(dir.join("r2.fq")).unwrap());
    for i in 0..600 {
        let (name, c, off) = if i % 2 == 0 { ("chr1", c1, 20_000) } else { ("chr2", c2, 10_000) };
        let p = off + (r.next() % 9_500) as usize;
        let frag = &c[p..p + 400];
        let (a, b) = (frag[..100].to_vec(), revcomp(&frag[300..]));
        writeln!(f1, "@p{i}:{name}:{}\n{}\n+\n{}", p + 1, String::from_utf8_lossy(&a), "I".repeat(100)).unwrap();
        writeln!(f2, "@p{i}:{name}:{}\n{}\n+\n{}", p + 1, String::from_utf8_lossy(&b), "I".repeat(100)).unwrap();
    }
}

fn setup(tag: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("pjalign-test-{tag}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (c1, c2) = genome(&dir);
    reads(&dir, &c1, &c2);
    std::fs::write(dir.join("gene.bed"), "chr1\t20000\t30000\tGENE\n").unwrap();
    let st = Command::new(env!("CARGO_BIN_EXE_pjalign")).args(["faidx", dir.join("ref.fa").to_str().unwrap()]).status().unwrap();
    assert!(st.success());
    dir
}

fn map(dir: &std::path::Path, extra: &[&str]) -> String {
    let d = |f: &str| dir.join(f).to_str().unwrap().to_string();
    let mut args = vec!["map".to_string()];
    args.extend(extra.iter().map(|s| s.to_string()));
    args.extend([d("ref.fa"), d("r1.fq"), d("r2.fq")]);
    let out = Command::new(env!("CARGO_BIN_EXE_pjalign")).args(&args).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn targeted_places_gene_reads_and_keeps_paralog_reads_out() {
    let dir = setup("t");
    let bed = dir.join("gene.bed");
    let sam = map(&dir, &["--regions", bed.to_str().unwrap(), "--flank", "500", "-t", "2"]);
    let (mut right, mut wrong_sure) = (0, 0);
    for l in sam.lines().filter(|l| !l.starts_with('@')) {
        let f: Vec<&str> = l.split('\t').collect();
        let flag: u16 = f[1].parse().unwrap();
        if flag & 0x904 != 0 {
            continue;
        }
        let o: Vec<&str> = f[0].split(':').collect();
        let mapq: u8 = f[4].parse().unwrap();
        if o[1] == "chr1" && f[2] == "chr1" {
            right += 1;
        } else if mapq >= 20 {
            wrong_sure += 1;
        }
    }
    // every read of the gene, no read of the paralog placed on the gene with confidence
    assert!(right >= 590, "gene reads placed: {right}");
    assert_eq!(wrong_sure, 0);
    // the result does not depend on the number of threads
    assert_eq!(sam, map(&dir, &["--regions", bed.to_str().unwrap(), "--flank", "500", "-t", "1"]));
    // the scan is cached next to the reference, and the second run gives the same output
    assert!(dir.join("ref.fa.pjalign-kmers").exists());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn panel_mode_aligns_every_pair() {
    let dir = setup("p");
    let sam = map(&dir, &["--panel", "-t", "3"]);
    let prim: Vec<Vec<&str>> = sam.lines().filter(|l| !l.starts_with('@')).map(|l| l.split('\t').collect::<Vec<_>>()).filter(|f| f[1].parse::<u16>().unwrap() & 0x904 == 0).collect();
    assert_eq!(prim.len(), 1200);
    let ok = prim.iter().filter(|f| f[0].split(':').nth(1) == Some(f[2])).count();
    assert!(ok >= 1190, "{ok}");
    assert_eq!(sam, map(&dir, &["--panel", "-t", "1"]));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn bam_output_has_index() {
    let dir = setup("b");
    let bam = dir.join("o.bam");
    map(&dir, &["--panel", "-o", bam.to_str().unwrap()]);
    assert!(std::fs::metadata(&bam).unwrap().len() > 100);
    assert!(dir.join("o.bam.bai").exists());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn errors_have_codes() {
    let out = Command::new(env!("CARGO_BIN_EXE_pjalign")).args(["map", "--panel", "/nonexistent.fa", "a.fq", "b.fq"]).output().unwrap();
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&out.stderr).contains("PA-E001"));
    let out = Command::new(env!("CARGO_BIN_EXE_pjalign")).output().unwrap();
    assert_eq!(out.status.code(), Some(2));
}
