//! Targeted alignment of whole-genome read pairs (from brca12-wgs src/fastq.rs, main 81a3375).
//!
//! 1. Targets: the regions to align to (caller's intervals, merged per chromosome).
//! 2. One pass over the reference gives the genome-unique 31-mers and the decoys. Genome-unique
//!    31-mers: every 31-mer of the targets that occurs exactly once in the whole reference (both
//!    strands). Reads of repeats from elsewhere (Alu, L1) do not share such a k-mer and are not pulled
//!    in, which replaces the mapping quality a whole-genome alignment would give. Decoys: loci
//!    elsewhere that share many low-copy (2-20 copies) 31-mers with the targets (pseudogenes, segmental
//!    duplications); they join the alignment panel, and reads that fit a decoy best are dropped, as a
//!    whole-genome aligner would place them there. Both are cached next to the reference.
//! 3. A pair is kept when one of its reads has at least two of these k-mers; kept pairs are aligned
//!    with the own aligner (`crate::aln`: k-mer anchors, chaining, affine alignment; paired with mate
//!    rescue) to the targets and placed on the reference. A read without two genome-unique 31-mers of
//!    its own, or whose mate does not align to the targets, gets mapping quality 0.
//!
//! Panel mode (`Panel::from_panel`): a small FASTA (alleles of a gene family) is the whole reference;
//! there is no read filter and no decoy, each read pair is aligned as it comes.
use crate::aln;
use crate::fastq::Fq;
use crate::sam::{Rec, pair_records};
use ahash::{AHashMap, AHashSet};
use rayon::prelude::*;
use std::io::{self, BufRead, BufReader};

pub(crate) const K: usize = 31;

pub struct Target {
    pub name: String,
    pub chrom: String,
    pub start: u64, // 0-based
    pub seq: Vec<u8>,
}

#[inline]
fn enc(c: u8) -> Option<u64> {
    let x = ENC_LUT[c as usize];
    if x > 3 { None } else { Some(x as u64) }
}

/// base codes by table: 0-3 for ACGT (either case), 4 for anything else
const ENC_LUT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

/// the same 31-mers as `kmers`, with a table lookup per base (the read filter's hot loop)
#[inline]
fn kmers_lut(s: &[u8], mut f: impl FnMut(u64)) {
    let mask = (1u64 << (2 * K)) - 1;
    let shift = 2 * (K - 1);
    let (mut fw, mut rv, mut valid) = (0u64, 0u64, 0usize);
    for &c in s {
        let x = ENC_LUT[c as usize] as u64;
        if x > 3 {
            valid = 0;
            continue;
        }
        fw = ((fw << 2) | x) & mask;
        rv = (rv >> 2) | ((3 - x) << shift);
        valid += 1;
        if valid >= K {
            f(fw.min(rv));
        }
    }
}

/// canonical 31-mers of a sequence (k-mers with N skipped)
fn kmers(s: &[u8], mut f: impl FnMut(u64)) {
    let mask = (1u64 << (2 * K)) - 1;
    let shift = 2 * (K - 1);
    let (mut fw, mut rv, mut valid) = (0u64, 0u64, 0usize);
    for &c in s {
        match enc(c) {
            Some(x) => {
                fw = ((fw << 2) | x) & mask;
                rv = (rv >> 2) | ((3 - x) << shift);
                valid += 1;
                if valid >= K {
                    f(fw.min(rv));
                }
            }
            None => valid = 0,
        }
    }
}

/// canonical 31-mers until `f` returns false
fn kmers_while(s: &[u8], mut f: impl FnMut(u64) -> bool) {
    let mask = (1u64 << (2 * K)) - 1;
    let shift = 2 * (K - 1);
    let (mut fw, mut rv, mut valid) = (0u64, 0u64, 0usize);
    for &c in s {
        match enc(c) {
            Some(x) => {
                fw = ((fw << 2) | x) & mask;
                rv = (rv >> 2) | ((3 - x) << shift);
                valid += 1;
                if valid >= K && !f(fw.min(rv)) {
                    return;
                }
            }
            None => valid = 0,
        }
    }
}

fn read_fasta_region(fa: &mut noodles::fasta::io::IndexedReader<noodles::fasta::io::BufReader<std::fs::File>>, chrom: &str, s: u64, e: u64) -> io::Result<Vec<u8>> {
    let region: noodles::core::Region = format!("{chrom}:{}-{e}", s + 1).parse().map_err(io::Error::other)?;
    Ok(fa.query(&region)?.sequence().as_ref().iter().map(|b| b.to_ascii_uppercase()).collect())
}

/// 31-mers with their start and whether the canonical form is the reverse complement
pub(crate) fn kmers_strand(s: &[u8], mut f: impl FnMut(usize, u64, bool)) {
    let mask = (1u64 << (2 * K)) - 1;
    let (mut fw, mut rv, mut valid) = (0u64, 0u64, 0usize);
    for (i, &c) in s.iter().enumerate() {
        match enc(c) {
            Some(x) => {
                fw = ((fw << 2) | x) & mask;
                rv = (rv >> 2) | ((3 - x) << (2 * (K - 1)));
                valid += 1;
                if valid >= K {
                    f(i + 1 - K, fw.min(rv), rv < fw);
                }
            }
            None => valid = 0,
        }
    }
}

/// canonical k-mers up to 63 bases, hashed to 64 bits, with their start offset (k-mers with N skipped)
fn long_kmers(s: &[u8], k: usize, mut f: impl FnMut(usize, u64)) {
    let mask = if k == 64 { u128::MAX } else { (1u128 << (2 * k)) - 1 };
    let shift = 2 * (k - 1);
    let (mut fw, mut rv, mut valid) = (0u128, 0u128, 0usize);
    for (i, &c) in s.iter().enumerate() {
        match enc(c) {
            Some(x) => {
                fw = ((fw << 2) | x as u128) & mask;
                rv = (rv >> 2) | (((3 - x) as u128) << shift);
                valid += 1;
                if valid >= k {
                    let m = fw.min(rv);
                    f(i + 1 - k, (m as u64) ^ ((m >> 64) as u64).wrapping_mul(0xD6E8_FEB8_6659_FD93).rotate_left(29));
                }
            }
            None => valid = 0,
        }
    }
}

/// canonical 31-mers with their start offset
fn kmers_at(s: &[u8], mut f: impl FnMut(usize, u64)) {
    let mask = (1u64 << (2 * K)) - 1;
    let shift = 2 * (K - 1);
    let (mut fw, mut rv, mut valid) = (0u64, 0u64, 0usize);
    for (i, &c) in s.iter().enumerate() {
        match enc(c) {
            Some(x) => {
                fw = ((fw << 2) | x) & mask;
                rv = (rv >> 2) | ((3 - x) << shift);
                valid += 1;
                if valid >= K {
                    f(i + 1 - K, fw.min(rv));
                }
            }
            None => valid = 0,
        }
    }
}

/// k-mers seen in at most this many places count as paralog (not repeat) k-mers for the decoys
static DECOY_MAX_COPIES_V: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_DECOY_COPIES", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));
/// a 1 kb window outside the targets with at least this many paralog k-mers becomes a decoy
/// (0.1.0: 30). Whole GRCh38, MHC + KIR + LPA + BRCA1/2, 10.9 million simulated pairs, with the
/// anchor limit PJALIGN_MAX_OCC 50: 20 gives 27 Mb of decoys instead of 8, 1,005 fewer missing
/// reads and 1,205 more correct with MAPQ >= 20, confidently wrong 5 -> 5, from elsewhere 24 -> 22.
static DECOY_MIN_KMERS_V: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_DECOY_KMERS", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));

pub struct Scan {
    pub unique: AHashSet<u64>,
    /// target 31-mers with 2 to 20 copies in the genome, all of them inside the targets or the
    /// decoys: a read made of them can be judged by the alignment, since every place it could come
    /// from is in the panel
    pub complete: AHashSet<u64>,
    /// loci elsewhere in the genome that share many low-copy 31-mers with the targets
    /// (pseudogenes, segmental duplications): chrom, start, end (0-based)
    pub decoys: Vec<(String, u64, u64)>,
}

/// One pass over the whole reference: the target 31-mers that occur once (the read filter), and
/// the paralogous loci of the targets (decoys). Cached next to the reference (REF.<cache_suffix>).
pub fn scan_reference(reference: &str, targets: &[Target], cache_suffix: &str) -> io::Result<Scan> {
    let mut target: AHashMap<u64, u32> = AHashMap::new();
    for t in targets {
        kmers(&t.seq, |k| {
            target.entry(k).or_insert(0);
        });
    }
    // cache: a checksum of the target k-mers identifies the target set
    let sig: u64 = target.keys().fold(0u64, |a, k| a.wrapping_add(k.wrapping_mul(0x9E37_79B9_7F4A_7C15))) ^ 0x2 ^ (((*DECOY_MAX_COPIES_V as u64) ^ 20) << 40) ^ (((*DECOY_MIN_KMERS_V as u64) ^ 30) << 52);
    let cache = format!("{reference}.{cache_suffix}");
    if let Ok(bytes) = std::fs::read(&cache) {
        let u = |i: usize| u64::from_le_bytes(bytes[i..i + 8].try_into().unwrap());
        if bytes.len() >= 24 && u(0) == sig {
            let n = u(8) as usize;
            let mut unique = AHashSet::with_capacity(n);
            for i in 0..n {
                unique.insert(u(16 + 8 * i));
            }
            let mut at = 16 + 8 * n;
            let nd = u(at) as usize;
            at += 8;
            let mut decoys = vec![];
            for _ in 0..nd {
                let len = u(at) as usize;
                let name = String::from_utf8_lossy(&bytes[at + 8..at + 8 + len]).into_owned();
                at += 8 + len;
                decoys.push((name, u(at), u(at + 8)));
                at += 16;
            }
            if let Some(complete) = read_set(&format!("{cache}.complete"), sig) {
                eprintln!("pjalign: unique k-mers and decoys from {cache}");
                return Ok(Scan { unique, complete, decoys });
            }
        }
    }
    eprintln!("pjalign: scanning the whole reference for the target 31-mers (once; cached in {cache})");
    let mut inside: AHashMap<String, Vec<(u64, u64)>> = AHashMap::new();
    for t in targets {
        inside.entry(t.chrom.clone()).or_default().push((t.start, t.start + t.seq.len() as u64));
    }
    // per k-mer: occurrences, and up to DECOY_MAX_COPIES + 1 positions outside the targets
    let mut pos: AHashMap<u64, Vec<(u32, u64)>> = AHashMap::new();
    let mut names: Vec<String> = vec![];
    let file = BufReader::with_capacity(1 << 22, std::fs::File::open(reference)?);
    let mut contig: Vec<u8> = vec![];
    let flush = |name: &str, contig: &mut Vec<u8>, names: &mut Vec<String>, target: &mut AHashMap<u64, u32>, pos: &mut AHashMap<u64, Vec<(u32, u64)>>| {
        if contig.is_empty() {
            return;
        }
        let cid = names.len() as u32;
        names.push(name.to_string());
        let ins = inside.get(name).cloned().unwrap_or_default();
        let chunk = 4_000_000usize;
        let parts: Vec<(AHashMap<u64, u32>, AHashMap<u64, Vec<(u32, u64)>>)> = (0..contig.len().div_ceil(chunk))
            .into_par_iter()
            .map(|i| {
                let s = i * chunk;
                let e = ((i + 1) * chunk + K - 1).min(contig.len());
                let (mut cnt, mut ps): (AHashMap<u64, u32>, AHashMap<u64, Vec<(u32, u64)>>) = (AHashMap::new(), AHashMap::new());
                kmers_at(&contig[s..e], |o, k| {
                    if target.contains_key(&k) {
                        *cnt.entry(k).or_insert(0) += 1;
                        let p = (s + o) as u64;
                        if !ins.iter().any(|&(a, b)| p >= a && p < b) {
                            let v = ps.entry(k).or_default();
                            if v.len() <= *DECOY_MAX_COPIES_V as usize {
                                v.push((cid, p));
                            }
                        }
                    }
                });
                (cnt, ps)
            })
            .collect();
        for (cnt, ps) in parts {
            for (k, n) in cnt {
                *target.get_mut(&k).unwrap() += n;
            }
            for (k, v) in ps {
                let e = pos.entry(k).or_default();
                for x in v {
                    if e.len() <= *DECOY_MAX_COPIES_V as usize {
                        e.push(x);
                    }
                }
            }
        }
        contig.clear();
    };
    let mut name = String::new();
    for line in file.lines() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            flush(&name, &mut contig, &mut names, &mut target, &mut pos);
            name = h.split_whitespace().next().unwrap_or("").to_string();
        } else {
            contig.extend(line.trim_end().as_bytes());
        }
    }
    flush(&name, &mut contig, &mut names, &mut target, &mut pos);
    // decoys: 1 kb windows with many low-copy (2..=20) target k-mers, merged and padded by 1 kb
    let mut win: AHashMap<(u32, u64), u32> = AHashMap::new();
    for (k, v) in &pos {
        let n = target[k];
        if (2..=*DECOY_MAX_COPIES_V).contains(&n) {
            for &(c, p) in v {
                *win.entry((c, p / 1000)).or_insert(0) += 1;
            }
        }
    }
    let mut hot: Vec<(u32, u64)> = win.into_iter().filter(|&(_, n)| n >= *DECOY_MIN_KMERS_V).map(|(w, _)| w).collect();
    hot.sort();
    let mut decoys: Vec<(String, u64, u64)> = vec![];
    for (c, w) in hot {
        let (s, e) = ((w * 1000).saturating_sub(1000), (w + 1) * 1000 + 1000);
        let name = &names[c as usize];
        match decoys.last_mut() {
            Some(d) if &d.0 == name && s <= d.2 => d.2 = d.2.max(e),
            _ => decoys.push((name.clone(), s, e)),
        }
    }
    let in_decoy = |c: u32, p: u64| {
        let name = &names[c as usize];
        decoys.iter().any(|d| &d.0 == name && p >= d.1 && p + K as u64 <= d.2)
    };
    let complete: AHashSet<u64> = target
        .iter()
        .filter(|&(k, &n)| (2..=*DECOY_MAX_COPIES_V).contains(&n) && pos.get(k).is_none_or(|v| v.iter().all(|&(c, p)| in_decoy(c, p))))
        .map(|(&k, _)| k)
        .collect();
    write_set(&format!("{cache}.complete"), sig, &complete);
    let unique: AHashSet<u64> = target.into_iter().filter(|&(_, n)| n == 1).map(|(k, _)| k).collect();
    let mut out = Vec::with_capacity(32 + 8 * unique.len());
    out.extend(sig.to_le_bytes());
    out.extend((unique.len() as u64).to_le_bytes());
    for k in &unique {
        out.extend(k.to_le_bytes());
    }
    out.extend((decoys.len() as u64).to_le_bytes());
    for (n, s, e) in &decoys {
        out.extend((n.len() as u64).to_le_bytes());
        out.extend(n.as_bytes());
        out.extend(s.to_le_bytes());
        out.extend(e.to_le_bytes());
    }
    if std::fs::write(&cache, out).is_err() {
        eprintln!("pjalign: could not write the k-mer cache {cache} (continuing)");
    }
    Ok(Scan { unique, complete, decoys })
}

/// the variants of the targets prepared for the alignment, from REF.<cache_suffix>.haplotypes when that
/// file was made from the same variants, targets and reference
fn haplotypes(reference: &str, fasta: &str, targets: &[Target], unique: &AHashSet<u64>, cache_suffix: &str) -> io::Result<crate::haps::Parts> {
    use crate::haps::{checksum, Parts};
    let mut key = checksum(&std::fs::read(fasta).map_err(|e| io::Error::new(e.kind(), format!("PA-E001 {fasta}: {e}")))?, 0);
    for t in targets {
        key = checksum(&t.seq, checksum(format!("{}:{}", t.chrom, t.start).as_bytes(), key));
    }
    key = checksum(&unique.iter().fold(0u64, |a, k| a.wrapping_add(k.wrapping_mul(0x9E37_79B9_7F4A_7C15))).to_le_bytes(), key);
    key = checksum(&std::fs::read(format!("{reference}.fai")).unwrap_or_default(), key);
    let cache = format!("{reference}.{cache_suffix}.haplotypes");
    if let Some(p) = Parts::load(&cache, key) {
        return Ok(p);
    }
    let (pieces, kmers) = variant_kmers(reference, fasta, targets, unique, cache_suffix)?;
    let seqs: Vec<Vec<u8>> = targets.iter().map(|t| t.seq.clone()).collect();
    let mut p = Parts::build(&pieces, &seqs);
    p.kmers = kmers.into_iter().collect();
    p.kmers.sort_unstable();
    if p.save(&cache, key).is_err() {
        eprintln!("pjalign: could not write {cache} (continuing)");
    }
    Ok(p)
}

/// Known variants of the targets (other haplotypes of the MHC or the KIR genes, for example the
/// alternate contigs of GRCh38) for the read filter: a read of an allele that differs much from the
/// reference has none of the 31-mers of the targets. Returns the stretches that belong to the targets
/// and their 31-mers that the reference has nowhere.
pub fn variant_kmers(reference: &str, fasta: &str, targets: &[Target], unique: &AHashSet<u64>, cache_suffix: &str) -> io::Result<(Vec<Vec<u8>>, AHashSet<u64>)> {
    let mut seqs: Vec<Vec<u8>> = vec![];
    let mut file = BufReader::with_capacity(1 << 22, std::fs::File::open(fasta).map_err(|e| io::Error::new(e.kind(), format!("PA-E001 {fasta}: {e}")))?);
    let gz = file.fill_buf()?.starts_with(&[0x1f, 0x8b]);
    let text: Box<dyn BufRead> = if gz { Box::new(BufReader::with_capacity(1 << 20, flate2::bufread::MultiGzDecoder::new(file))) } else { Box::new(file) };
    for line in text.lines() {
        let line = line?;
        if line.starts_with('>') {
            seqs.push(vec![]);
        } else if let Some(s) = seqs.last_mut() {
            s.extend(line.trim_end().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    // an alternate contig can reach beyond the targets: kept from one window with many 31-mers of the
    // targets alone to the next, when they lie at most VAR_GAP apart
    const W: usize = 1000;
    const VAR_GAP: usize = 100;
    let pieces: Vec<Vec<u8>> = seqs
        .par_iter()
        .flat_map_iter(|s| {
            let hit: Vec<usize> = s.chunks(W).enumerate().filter(|(_, c)| {
                let mut n = 0;
                kmers(c, |k| n += unique.contains(&k) as u32);
                n >= 100
            }).map(|(i, _)| i).collect();
            let mut runs: Vec<(usize, usize)> = vec![];
            for i in hit {
                match runs.last_mut() {
                    Some(r) if i - r.1 <= VAR_GAP => r.1 = i,
                    _ => runs.push((i, i)),
                }
            }
            runs.into_iter().map(|(a, b)| s[a * W..((b + 1) * W).min(s.len())].to_vec()).collect::<Vec<_>>()
        })
        .collect();
    let mut new: AHashSet<u64> = AHashSet::new();
    for p in &pieces {
        kmers(p, |k| {
            new.insert(k);
        });
    }
    for t in targets {
        kmers(&t.seq, |k| {
            new.remove(&k);
        });
    }
    // order-free checksum of the 31-mers to look for
    let sig: u64 = new.iter().fold(0x7A81u64, |a, k| a.wrapping_add(k.wrapping_mul(0x9E37_79B9_7F4A_7C15)));
    let cache = format!("{reference}.{cache_suffix}.variants");
    if let Some(v) = read_set(&cache, sig) {
        return Ok((pieces, v));
    }
    eprintln!("pjalign: scanning the whole reference for the 31-mers of the variants (once; cached in {cache})");
    let mut contig: Vec<u8> = vec![];
    let mut flush = |contig: &mut Vec<u8>| {
        let gone: Vec<Vec<u64>> = seq_pieces(std::slice::from_ref(contig))
            .par_iter()
            .map(|p| {
                let mut v = vec![];
                kmers(p, |k| {
                    if new.contains(&k) {
                        v.push(k);
                    }
                });
                v
            })
            .collect();
        for k in gone.iter().flatten() {
            new.remove(k);
        }
        contig.clear();
    };
    for line in BufReader::with_capacity(1 << 22, std::fs::File::open(reference)?).lines() {
        let line = line?;
        if line.starts_with('>') {
            flush(&mut contig);
        } else {
            contig.extend(line.trim_end().as_bytes());
        }
    }
    flush(&mut contig);
    write_set(&cache, sig, &new);
    Ok((pieces, new))
}

/// a set of k-mers next to the scan cache, valid for the target set `sig`
fn read_set(path: &str, sig: u64) -> Option<AHashSet<u64>> {
    let bytes = std::fs::read(path).ok()?;
    let u = |i: usize| u64::from_le_bytes(bytes[i..i + 8].try_into().unwrap());
    if bytes.len() < 16 || u(0) != sig || bytes.len() != 16 + 8 * u(8) as usize {
        return None;
    }
    Some((0..u(8) as usize).map(|i| u(16 + 8 * i)).collect())
}

fn write_set(path: &str, sig: u64, set: &AHashSet<u64>) {
    let mut v: Vec<u64> = set.iter().copied().collect();
    v.sort_unstable();
    let mut out = Vec::with_capacity(16 + 8 * v.len());
    out.extend(sig.to_le_bytes());
    out.extend((v.len() as u64).to_le_bytes());
    for k in v {
        out.extend(k.to_le_bytes());
    }
    if std::fs::write(path, out).is_err() {
        eprintln!("pjalign: could not write {path} (continuing)");
    }
}

/// 31-mers of the genome outside the panel (targets and decoys), as a Bloom filter of 2^34 bits with
/// three hashes (2 GB, about 5 % false positives for 2.9 billion k-mers). A read placed in the panel
/// whose differences from its place there are found as exact 31-mers elsewhere in the genome comes
/// from that other copy; a true variant of the sample gives 31-mers that the genome does not have.
pub static ELSEWHERE: std::sync::OnceLock<Words> = std::sync::OnceLock::new();

/// a table of words, in memory or mapped from its cache file (read only)
pub enum Words {
    Owned(Vec<u64>),
    Mapped(&'static [u64]),
}

impl std::ops::Deref for Words {
    type Target = [u64];
    fn deref(&self) -> &[u64] {
        match self {
            Words::Owned(v) => v,
            Words::Mapped(s) => s,
        }
    }
}
const BLOOM_BITS: u32 = 34;
static ELSEWHERE_ON: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ELSEWHERE", "").map_or(true, |v| v != "0"));

fn bloom_hashes(k: u64) -> [usize; 3] {
    if *BLOOM_BLOCK {
        // all three bits in one block of 512 bits (one cache line): one memory access per lookup
        let a = k.wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let b = k.wrapping_mul(0xC2B2_AE3D_27D4_EB4F);
        let base = ((a >> (64 - (BLOOM_BITS - 9))) as usize) << 9;
        return [base | (b >> 55) as usize, base | ((b >> 46) & 511) as usize, base | ((b >> 37) & 511) as usize];
    }
    let h = |c: u64| (k.wrapping_mul(c) >> (64 - BLOOM_BITS)) as usize;
    [h(0x9E37_79B9_7F4A_7C15), h(0xC2B2_AE3D_27D4_EB4F), h(0x1656_67B1_9E37_79F9)]
}
/// the filter of the genome outside the panel in blocks of one cache line (PJALIGN_BLOOM_BLOCK=0:
/// three lines per lookup as before, cache REF.<suffix>.bloom61)
static BLOOM_BLOCK: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_BLOOM_BLOCK", "").map_or(true, |v| v != "0"));

fn pbit_hashes(k: u64) -> [usize; 2] {
    let h = |c: u64| (k.wrapping_mul(c) >> 34) as usize;
    [h(0xA076_1D64_78BD_642F), h(0xE703_7ED1_A0B4_28DB)]
}

static U61: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_U61", "").map_or(true, |v| v != "0"));
/// a read of the targets has nearly all its 31-mers there (120 of a 150-base read, 89 with one error)
static U61_T: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_U61_T", "").ok().and_then(|v| v.parse().ok()).unwrap_or(85));
pub static U61_CALLS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static U61_MIN: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_U61_MIN", "").ok().and_then(|v| v.parse().ok()).unwrap_or(5));

fn bloom_has(b: &[u64], k: u64) -> bool {
    bloom_hashes(k).iter().all(|&i| b[i >> 6] >> (i & 63) & 1 != 0)
}

/// a zeroed table of `n` words whose pages the kernel may back with 2 MB pages (Linux): the filters
/// are looked up at random, and with 4 kB pages nearly every lookup also misses the TLB
fn zeroed_huge(n: usize) -> Vec<u64> {
    #[allow(unused_mut)]
    let mut v = vec![0u64; n];
    #[cfg(target_os = "linux")]
    if *HUGE {
        let (p, len) = (v.as_mut_ptr() as usize, n * 8);
        let a = (p + (1 << 21) - 1) & !((1 << 21) - 1);
        let e = (p + len) & !((1 << 21) - 1);
        if e > a {
            unsafe { libc::madvise(a as *mut libc::c_void, e - a, libc::MADV_HUGEPAGE) };
        }
    }
    v
}
static BLOOM_MAP: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_BLOOM_MAP", "").map_or(true, |v| v != "0"));
static HUGE: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_HUGE", "").map_or(true, |v| v != "0"));

fn zeroed_huge_atomic(n: usize) -> Vec<std::sync::atomic::AtomicU64> {
    let mut v = std::mem::ManuallyDrop::new(zeroed_huge(n));
    // AtomicU64 has the layout of u64
    unsafe { Vec::from_raw_parts(v.as_mut_ptr() as *mut std::sync::atomic::AtomicU64, v.len(), v.capacity()) }
}

/// build (once, cached as REF.<suffix>.bloom) the filter of genome 31-mers outside `panel`
fn elsewhere_bloom(reference: &str, suffix: &str, panel: &[(String, u64, u64)]) -> io::Result<Words> {
    let sig: u64 = panel.iter().fold(0xB100u64, |a, (c, s, e)| {
        let x = c.bytes().fold(*s ^ (*e << 20), |h, b| h.wrapping_mul(31).wrapping_add(b as u64));
        a.wrapping_add(x.wrapping_mul(0x9E37_79B9_7F4A_7C15))
    });
    let path = format!("{reference}.{suffix}.bloom{}{}", *EK, if *BLOOM_BLOCK { "b" } else { "" });
    let words = 1usize << (BLOOM_BITS - 6);
    // blocks of one cache line stay aligned in the mapping behind a header of 64 bytes
    let hdr = if *BLOOM_BLOCK { 64 } else { 8 };
    if let Ok(mut f) = std::fs::File::open(&path) {
        use std::io::Read;
        let mut head = [0u8; 8];
        if f.read_exact(&mut head).is_ok() && u64::from_le_bytes(head) == sig {
            // mapped instead of read (2 GB, 4 s at start): pages come in as lookups touch them
            #[cfg(unix)]
            if *BLOOM_MAP && f.metadata().map(|m| m.len()).unwrap_or(0) == hdr as u64 + words as u64 * 8 {
                use std::os::fd::AsRawFd;
                let len = hdr + words * 8;
                let p = unsafe { libc::mmap(std::ptr::null_mut(), len, libc::PROT_READ, libc::MAP_SHARED, f.as_raw_fd(), 0) };
                if p != libc::MAP_FAILED {
                    unsafe { libc::madvise(p, len, libc::MADV_WILLNEED) };
                    // the mapping lives as long as the process; the file header is 8 bytes, so the words stay aligned
                    let sl = unsafe { std::slice::from_raw_parts((p as *const u8).add(hdr) as *const u64, words) };
                    return Ok(Words::Mapped(sl));
                }
            }
            let mut pad = vec![0u8; hdr - 8];
            if f.read_exact(&mut pad).is_err() {
                return Err(io::Error::other("short filter file"));
            }
            let mut v = zeroed_huge(words);
            let buf = unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u8, words * 8) };
            if f.read_exact(buf).is_ok() {
                return Ok(Words::Owned(v));
            }
        }
    }
    eprintln!("pjalign: 31-mers of the genome outside the panel (once; cached in {path})");
    // built in PJALIGN_BLOOM_PASSES passes, each over one part of the words, written straight to
    // the file: a computer with little free memory (16 GB, 2 GB filter) holds one part at a time
    // instead of compressing and swapping the whole filter under random writes
    use std::io::Write;
    let passes = (*BLOOM_PASSES).clamp(1, 64);
    let tmp = format!("{path}.part");
    let mut out = std::io::BufWriter::with_capacity(1 << 22, std::fs::File::create(&tmp)?);
    let mut head = sig.to_le_bytes().to_vec();
    head.resize(hdr, 0);
    out.write_all(&head)?;
    for pass in 0..passes {
        let (lo, hi) = (words * pass / passes, words * (pass + 1) / passes);
        let bits = zeroed_huge_atomic(hi - lo);
        let mut contig: Vec<u8> = vec![];
        let mut name = String::new();
        let flush = |name: &str, contig: &mut Vec<u8>| {
            let ins: Vec<(u64, u64)> = panel.iter().filter(|x| x.0 == name).map(|x| (x.1, x.2)).collect();
            let chunk = 4_000_000usize;
            (0..contig.len().div_ceil(chunk)).into_par_iter().for_each(|i| {
                let s = i * chunk;
                let e = ((i + 1) * chunk + K - 1).min(contig.len());
                let e = (e + *EK - K).min(contig.len());
                long_kmers(&contig[s..e], *EK, |o, k| {
                    let p = (s + o) as u64;
                    if ins.iter().any(|&(a, b)| p >= a && p + *EK as u64 <= b) {
                        return;
                    }
                    for i in bloom_hashes(k) {
                        let w = i >> 6;
                        if w >= lo && w < hi {
                            bits[w - lo].fetch_or(1 << (i & 63), std::sync::atomic::Ordering::Relaxed);
                        }
                    }
                });
            });
            contig.clear();
        };
        for line in BufReader::with_capacity(1 << 22, std::fs::File::open(reference)?).lines() {
            let line = line?;
            if let Some(h) = line.strip_prefix('>') {
                flush(&name, &mut contig);
                name = h.split_whitespace().next().unwrap_or("").to_string();
            } else {
                contig.extend(line.trim_end().as_bytes());
            }
        }
        flush(&name, &mut contig);
        // AtomicU64 has the layout of u64: the part is written as it lies in memory
        out.write_all(unsafe { std::slice::from_raw_parts(bits.as_ptr() as *const u8, bits.len() * 8) })?;
        if passes > 1 {
            eprintln!("pjalign: filter part {}/{passes}", pass + 1);
        }
    }
    out.flush()?;
    drop(out);
    std::fs::rename(&tmp, &path)?;
    // now cached: mapped (or read) like any later run
    elsewhere_bloom(reference, suffix, panel)
}
static BLOOM_PASSES: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_BLOOM_PASSES", "").ok().and_then(|v| v.parse().ok()).unwrap_or(8));

/// does the read match another copy of the genome, outside the panel, better than its place `p`?
/// Its 31-mers that the place does not have (around its differences) are looked up in the genome
fn from_elsewhere(idx: &aln::Index, p: &aln::Hit, q: &[u8]) -> bool {
    let Some(b) = ELSEWHERE.get() else { return false };
    // a single difference is most often a sequencing error, and inside a repeat (Alu, L1) the 61-mers
    // around it are found in some other copy of the repeat: only reads with ELSEWHERE_NM differences
    if (p.nm as u32) < *ELSEWHERE_NM {
        return false;
    }
    let r = &idx.seqs[p.seq];
    let mut own: AHashSet<u64> = AHashSet::with_capacity(256);
    long_kmers(&r[p.r_st.saturating_sub(70)..(p.r_en + 70).min(r.len())], *EK, |_, k| {
        own.insert(k);
    });
    let (mut n, mut hit) = (0u32, 0u32);
    // exact early stop: with at most `all` novel 61-mers, more than all*(100-PCT)/100 misses can no
    // longer reach PCT, so the remaining Bloom lookups (cache misses) are skipped
    let all = (q.len() + 1).saturating_sub(*EK) as u32;
    let mut miss = 0u32;
    // the 61-mers to look up, their filter words fetched from memory some steps ahead (a lookup is
    // up to three cache misses in a filter of 2 GB)
    let qu = q.to_ascii_uppercase();
    let mut ks: Vec<u64> = Vec::with_capacity(q.len());
    let mut npos = 0u32;
    long_kmers(&qu, *EK, |_, k| {
        npos += 1;
        if !own.contains(&k) {
            ks.push(k);
        }
    });
    const AHEAD: usize = 8;
    for &k in ks.iter().take(AHEAD) {
        bloom_hashes(k).iter().for_each(|&i| prefetch_word(b, i >> 6));
    }
    let mut stop = ks.len();
    for (j, &k) in ks.iter().enumerate() {
        if miss * 100 > all * (100 - *ELSEWHERE_PCT) {
            stop = j;
            break;
        }
        if let Some(&f) = ks.get(j + AHEAD) {
            bloom_hashes(f).iter().for_each(|&i| prefetch_word(b, i >> 6));
        }
        n += 1;
        if bloom_has(b, k) {
            hit += 1;
        } else {
            miss += 1;
        }
    }
    let mut r = n >= *ELSEWHERE_MIN && hit * 100 >= n * *ELSEWHERE_PCT;
    // a read with sequencing errors of its own: the 61-mers over its errors are nowhere, so the share
    // test fails; it still comes from elsewhere when clearly more of its 61-mers occur outside the
    // panel than at its place here
    if !r && *ELSEWHERE_MARGIN > 0 && *MARGIN_REUSE {
        // the 61-mers not at the place are ks in read order, the first `stop` of them looked up
        // above: only the rest is looked up, again fetched ahead
        let here = npos - ks.len() as u32;
        let mut there = hit;
        let rest = &ks[stop..];
        for &k in rest.iter().take(AHEAD) {
            bloom_hashes(k).iter().for_each(|&i| prefetch_word(b, i >> 6));
        }
        for (j, &k) in rest.iter().enumerate() {
            if let Some(&f) = rest.get(j + AHEAD) {
                bloom_hashes(f).iter().for_each(|&i| prefetch_word(b, i >> 6));
            }
            there += bloom_has(b, k) as u32;
        }
        r = there >= *ELSEWHERE_MIN2 && there >= here + *ELSEWHERE_MARGIN;
    } else if !r && *ELSEWHERE_MARGIN > 0 {
        let (mut here, mut there) = (0u32, 0u32);
        long_kmers(&qu, *EK, |_, k| {
            if own.contains(&k) {
                here += 1;
            } else if bloom_has(b, k) {
                there += 1;
            }
        });
        r = there >= *ELSEWHERE_MIN2 && there >= here + *ELSEWHERE_MARGIN;
    }
    if r && std::env::var("PJALIGN_ELSEWHERE_DEBUG").is_ok() {
        eprintln!("elsewhere n={n} hit={hit} seq={} r={}-{} nm={} fwd={} q={}", idx.names[p.seq], p.r_st, p.r_en, p.nm, p.fwd, String::from_utf8_lossy(q));
    }
    r
}
static MARGIN_REUSE: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_MARGIN_REUSE", "").map_or(true, |v| v != "0"));
static ELSEWHERE_PCT: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ELSEWHERE_PCT", "").ok().and_then(|v| v.parse().ok()).unwrap_or(95));
/// length of the k-mers for the test against the rest of the genome: 61 (two 31-mers): a sequencing
/// error inside a repeat (Alu) gives 31-mers that some other copy of the repeat has, rarely 61-mers
static EK: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ELSEWHERE_K", "").ok().and_then(|v| v.parse().ok()).unwrap_or(61).clamp(31, 63));
static ELSEWHERE_NM: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ELSEWHERE_NM", "").ok().and_then(|v| v.parse().ok()).unwrap_or(2));
static ELSEWHERE_MARGIN: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ELSEWHERE_MARGIN", "").ok().and_then(|v| v.parse().ok()).unwrap_or(30));
static ELSEWHERE_MIN2: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ELSEWHERE_MIN2", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));
static ELSEWHERE_MIN: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ELSEWHERE_MIN", "").ok().and_then(|v| v.parse().ok()).unwrap_or(12));

/// one mate's alignment placed on the reference
pub struct Hit {
    pub tid: usize,
    pub pos: u64,
    pub end: u64,
    pub rev: bool,
    pub mapq: u8,
    pub cigar: Vec<(u32, char)>,
    pub supp: bool,
    pub nm: i32,
    /// the MAPQ from the scores alone, before the rules for reads that may come from elsewhere
    pub score_mapq: u8,
    /// what a known haplotype of this place adds to the score of the alignment
    pub raise: i32,
    /// the place was found or raised by a known haplotype
    pub by_hap: bool,
    /// alignment score on the target itself
    pub score: i32,
}

/// One mate's alignment as a record: soft clips, M/I/D CIGAR, position on the chromosome
pub fn to_hit(h: &aln::Hit, qlen: usize, targets: &[Target], tids: &AHashMap<String, usize>, mapq: u8, supp: bool) -> Hit {
    let t = &targets[h.seq];
    let lead = if h.fwd { h.q_st } else { qlen - h.q_en };
    let mut cigar: Vec<(u32, char)> = vec![];
    let mut push = |n: u32, c: char| {
        if n == 0 {
            return;
        }
        match cigar.last_mut() {
            Some(x) if x.1 == c => x.0 += n,
            _ => cigar.push((n, c)),
        }
    };
    push(lead as u32, 'S');
    for &(op, l) in &h.ops {
        push(l, match op { b'=' | b'X' => 'M', b'I' => 'I', _ => 'D' });
    }
    push((qlen - lead - (h.q_en - h.q_st)) as u32, 'S');
    Hit { tid: tids[&t.chrom], pos: t.start + h.r_st as u64, end: t.start + h.r_en as u64, rev: !h.fwd, mapq, cigar, supp, nm: h.nm as i32, score_mapq: mapq, raise: h.raise, by_hap: h.by_hap, score: h.score - h.raise }
}

/// mapping quality in the manner of minimap2 (sr): the best score against the best competing score on
/// the same part of the read, scaled down by the alignment's identity and, as minimap2 does through its
/// anchor count, for reads with few exact 21-mers (copies of a diverged repeat or paralog that is not
/// in the panel; minimap2 samples one minimizer per ~6 k-mers, hence the 1/6)
pub fn mapq_of(s1: i32, s2: i32, h: &aln::Hit) -> u8 {
    if s1 <= 0 {
        return 0;
    }
    if *OLD_MAPQ {
        if s2 <= 0 {
            return 60;
        }
        let x = 40.0 * (1.0 - s2 as f64 / s1 as f64) * (h.mlen as f64 / 10.0).min(1.0) * (s1 as f64).ln();
        return x.clamp(0.0, 60.0).round() as u8;
    }
    let cols: u32 = h.ops.iter().map(|&(_, l)| l).sum();
    let ident = h.mlen as f64 / cols.max(1) as f64;
    let kmers: u32 = h.ops.iter().filter(|&&(o, _)| o == b'=').map(|&(_, l)| l.saturating_sub(20)).sum();
    let cnt = kmers as f64 / 6.0;
    let pen = (0.1 * cnt).min(1.0).min(s1 as f64 / 100.0);
    // minimap2 mm_set_mapq as it is: the second-best alignment score and the competing chain enter
    // as a product, squared, and the log runs over the score in matches (dp_max / a). The linear
    // max() below gave MAPQ 17-19 to pairs that minimap2 places with 60 (BRCA1 intron duplication,
    // 36.9 kb apart: 290 vs 256 with 4 more mismatches). PJALIGN_MAPQ2=0: the earlier formula.
    // Only for alignments that look like a read of this locus (at most 4 % mismatching columns): a
    // read with many differences may come from a copy the panel does not hold (a diverged Alu on
    // another chromosome: nm 10 in BRCA1, minimap2 places it at its origin), and there the cautious
    // earlier formula stays.
    if *MAPQ2 && h.chain > 0.0 && !*NO_SUBC && ident >= 0.96 {
        let subc = (h.sub.max(25.0) / h.chain) as f64;
        let x = if s2 > 0 { (s2 as f64 / s1 as f64) * subc } else { subc };
        let q = if s2 > 0 { ident * pen * 40.0 * (1.0 - x * x) * (s1 as f64 / 2.0).ln() } else { pen * 40.0 * (1.0 - x) * (s1 as f64).ln() };
        let q = q.clamp(0.0, 60.0) as u8;
        return if q == 0 && s1 > s2 { 1 } else { q };
    }
    let s2 = s2.max(40).min(s1);
    // competing copies seen by chaining only (not aligned, or below the alignment threshold) count as
    // in minimap2: best other chain on the same part of the read against this alignment's chain
    let xc = if h.chain > 0.0 && !*NO_SUBC { (h.sub.max(25.0) / h.chain).min(1.0) as f64 } else { 0.0 };
    let x = ident * pen * 40.0 * (1.0 - (s2 as f64 / s1 as f64).max(xc)) * (s1 as f64).ln();
    let q = x.clamp(0.0, 60.0) as u8;
    if q == 0 && s1 > s2 { 1 } else { q }
}

static FB_GONE: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_FB_GONE", "").map_or(true, |v| v != "0"));
static FB_GONE_NM: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_FB_GONE_NM", "").ok().and_then(|v| v.parse().ok()).unwrap_or(4));
static FB_NM: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_FB_NM", "").ok().and_then(|v| v.parse().ok()).unwrap_or(5));
static PAIR_MQ: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_PAIR_MQ", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));
/// the lead of a pair over the next one that places a mate elsewhere limits the mate's MAPQ
/// (PJALIGN_MATE_CAP=0: off, as before); scores per 6.02 of MAPQ for a pair with differences
static MATE_CAP: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_MATE_CAP", "").map_or(true, |v| v != "0"));
/// differences up to which a pair counts as fitting its place exactly (MATE_DIV): one, and none with
/// known haplotypes, where a difference that remains more often means another copy
static MATE_CLEAN: std::sync::LazyLock<Option<usize>> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_MATE_CLEAN", "").ok().and_then(|v| v.parse().ok()));
static MATE_DIV: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_MATE_DIV", "").ok().and_then(|v| v.parse().ok()).unwrap_or(4.0));
/// score that two mates get for forming a proper pair
const BONUS: i32 = 33;
/// what the comparison with the whole genome says about a pair
enum Elsewhere {
    /// it fits a place outside the targets better
    Gone,
    /// the pair does, but one mate clearly belongs to the targets, `lead` ahead of its places outside
    Alone { mate: usize, lead: i32 },
    /// it belongs to the targets, `lead` ahead of the best place outside (i32::MAX: none seen)
    Here { tied: bool, lead: i32 },
}
/// lead of one mate over all its places outside the targets to keep it without the other (0 = off)
static G_ALONE: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_ALONE", "").ok().and_then(|v| v.parse().ok()).unwrap_or(40));
/// such a mate scores at most this much below a perfect fit
static G_ALONE_MIN: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_ALONE_MIN", "").ok().and_then(|v| v.parse().ok()).unwrap_or(100));
/// and has this many 61-mers of the targets alone
static G_ALONE61: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_ALONE61", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));
static G_ALONE_MQ: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_ALONE_MQ", "").map_or(true, |v| v != "0"));
/// scores per 6.02 of MAPQ for the lead over a shifted place in the same repeat (0 = off);
/// without it 8 with known haplotypes, 4 without
static SHIFT_DIV: std::sync::LazyLock<Option<f64>> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_SHIFT_DIV", "").ok().and_then(|v| v.parse().ok()));
/// shared 12-mers of a shifted place
static SHIFT_K: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_SHIFT_K", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));
/// only reads with at least this MAPQ
static SHIFT_MQ: std::sync::LazyLock<u8> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_SHIFT_MQ", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));
const SHIFT_MIN: i64 = 20;
const SHIFT_REACH: i64 = 600;
static G_LEAD: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_LEAD", "").map_or(true, |v| v != "0"));
/// 61-mers of its own (nothing outside the targets has them) with which a read stays sure though its mate
/// is not aligned, or by less than half: the mate can lie in a sequence that the reference lacks (0 = never)
static SOLO61: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_SOLO61", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));
/// share (per cent) of the score that the haplotypes add to the pair's place which does not count in the
/// lead over places outside the targets: haplotypes are known for the targets alone, so a read of a copy
/// outside that carries another allele gets no such help at its own place
static G_LEAD_RAISE: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_LEAD_RAISE", "").ok().and_then(|v| v.parse().ok()).unwrap_or(100));
/// scores per 6.02 of MAPQ (as MATE_DIV) for a pair whose place only the haplotypes prefer
static HAPS_DIV: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_HAPS_DIV", "").ok().and_then(|v| v.parse().ok()).unwrap_or(14.0));
/// a place that only the haplotypes prefer: the targets themselves fit the pair at another place
/// better, as well, or less than this much worse
static HAPS_NEAR: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_HAPS_NEAR", "").ok().and_then(|v| v.parse().ok()).unwrap_or(11));
/// pairs without a difference to the targets are not compared with the haplotypes
static HAPS_SKIP: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_HAPS_SKIP", "").map_or(true, |v| v != "0"));
/// 61-mers of the targets alone that a pair needs to get its MAPQ back when it also has some of
/// places outside and a known haplotype gave it its place
static HAPS_GONE61: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_HAPS_GONE61", "").ok().and_then(|v| v.parse().ok()).unwrap_or(10));
/// copy limit of the genome's minimizers for such a pair
static HAPS_GOCC: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_HAPS_GOCC", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20000));
/// such a pair with fewer 61-mers of the targets alone is compared with the whole genome
static HAPS_CHECK: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_HAPS_CHECK", "").ok().and_then(|v| v.parse().ok()).unwrap_or(62));
/// such a pair with fewer gets MAPQ 0
static HAPS_FEW61: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_HAPS_FEW61", "").ok().and_then(|v| v.parse().ok()).unwrap_or(1));
static MQ_DEBUG: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("PJALIGN_MQ_DEBUG").is_ok());
static OLD_MAPQ: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_MAPQ", "BRCA12_MAPQ").is_ok_and(|v| v == "old"));
static OLD_RESCUE: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_RESCUE", "BRCA12_RESCUE").is_ok_and(|v| v == "old"));
static NO_SUBC: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_SUBC", "BRCA12_SUBC").is_ok_and(|v| v == "0"));
static PARTIAL: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_PARTIAL", "BRCA12_PARTIAL").ok().and_then(|v| v.parse().ok()).unwrap_or(0.5));
// a partly aligned mate loses only its own MAPQ, not its partner's: HG001 chr17:43064827 AT>A (true
// 0/1) lost its deletion read when its 75M76S mate (49.7 % aligned, clipped at a shared breakpoint)
// counted as unaligned. PJALIGN_PARTIAL_MATE=1 makes the partner MAPQ 0 as well (ffc5492).
// Default since then: the partner loses its MAPQ too (ffc5492: removes the paralogue clusters HG004
// chr13:32322545-565 and chr17:43128427-445, HG007 chr17:43159488, HG001 chr17:43103445), except when
// the partly aligned mate covers at least PARTIAL_KEEP of its bases and the two form a proper pair: the
// 75M76S mate of chr17:43064827 (49.7 %, proper) keeps its partner; the partly aligned mates in the
// clusters cover 17-43 % or lie 55 kb away (23S75M53S, 49.7 %, not proper).
// PJALIGN_PARTIAL_MATE=1: partner always MAPQ 0 (ffc5492); =0: never (c47316a).
static PARTIAL_MATE: std::sync::LazyLock<Option<bool>> =
    std::sync::LazyLock::new(|| crate::switch("PJALIGN_PARTIAL_MATE", "BRCA12_PARTIAL_MATE").ok().map(|v| v == "1"));
static PARTIAL_KEEP: std::sync::LazyLock<f64> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_PARTIAL_KEEP", "BRCA12_PARTIAL_KEEP").ok().and_then(|v| v.parse().ok()).unwrap_or(0.45));
static PAIR_UNIQ: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_PAIRUNIQ", "").map_or(true, |v| v != "0"));
static MAPQ2: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_MAPQ2", "").map_or(true, |v| v != "0"));
static COMPLETE: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_COMPLETE", "").map_or(true, |v| v != "0"));
static CHAIN_RATIO: std::sync::LazyLock<f32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_CHAIN_RATIO", "").ok().and_then(|v| v.parse().ok()).unwrap_or(0.5));
static OCC_RETRY_NM: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_OCC_RETRY", "").ok().and_then(|v| v.parse().ok()).unwrap_or(3));
/// pairs aligned again without the anchor limit (statistics)
static GENOME_ON: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_GENOME", "").map_or(true, |v| v != "0"));
static G_OCC: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_OCC", "").ok().and_then(|v| v.parse().ok()).unwrap_or(200));
static G_MARGIN: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_MARGIN", "").ok().and_then(|v| v.parse().ok()).unwrap_or(8));
static G_MQ: std::sync::LazyLock<u8> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_MQ", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));
/// a pair that stays although it fits a place outside the targets as well as its own to within this
/// many points gets MAPQ 0 (-1 = off)
static G_CAP: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_CAP", "").ok().and_then(|v| v.parse().ok()).unwrap_or(0));
/// a proper pair whose place beats every place outside the targets by at least this many score points
/// keeps its MAPQ even without 31-mers of the targets alone (0 = off; 10 let two pairs of an assembled
/// genome, HG002, through that come from a copy elsewhere)
static G_LIFT: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_LIFT", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));
/// the same for a pair with 61-mers of places outside the targets (10 gave two confident errors on a
/// second simulated set, 20 none)
static G_LIFT61: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_LIFT61", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));
/// a pair with a difference and fewer 61-mers of the targets alone is compared with the whole genome: one
/// base that sets the targets apart from a copy outside is in 61 of them
static G_FEW61: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_FEW61", "").ok().and_then(|v| v.parse().ok()).unwrap_or(62));
static G_PLACES: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_PLACES", "").ok().and_then(|v| v.parse().ok()).unwrap_or(usize::MAX));
static G_CANDS: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_CANDS", "").ok().and_then(|v| v.parse().ok()).unwrap_or(128));
static G_IN: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_IN", "").ok().and_then(|v| v.parse().ok()).unwrap_or(8));
static G_OCC_HI: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_OCC_HI", "").ok().and_then(|v| v.parse().ok()).unwrap_or(5000));
static G_DIR: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_DIR", "").map_or(true, |v| v != "0"));
static G_RESCUE_ANCH: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_RESCUE_ANCH", "").map_or(true, |v| v != "0"));
static G_RESCUE_SW: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_RESCUE_SW", "").map_or(true, |v| v != "0"));
static G_SEEN_IN: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_SEEN_IN", "").map_or(true, |v| v != "0"));
static G_EARLY: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_EARLY", "").ok().and_then(|v| v.parse().ok()).unwrap_or(40));
static G_QUAL: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_QUAL", "").ok().and_then(|v| v.parse().ok()).unwrap_or(16));
static G_BLIND: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_BLIND", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20000));
pub static G_BLIND_N: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static G_TIE_K: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_TIE_K", "").ok().and_then(|v| v.parse().ok()).unwrap_or(6));
static G_WIN: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_WIN", "").ok().and_then(|v| v.parse().ok()).unwrap_or(500));
static G_DEBUG: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("PJALIGN_G_DEBUG").is_ok());
pub static G_CHECKED: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static G_DROPPED: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static OCC_RETRIES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static OCC_RETRY_ALL: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_OCC_RETRY_ALL", "").is_ok_and(|v| v == "1"));
static OCC_RETRY_MAX: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_OCC_RETRY_MAX", "").ok().and_then(|v| v.parse().ok()).unwrap_or(150));
static NO_RESCUE: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_RESCUE", "BRCA12_RESCUE").is_ok_and(|v| v == "0"));

/// alignments of a read pair with the own aligner (from hla-wgs): the best proper pair on one target
/// earns a bonus as in paired mapping (hla-wgs panel: 33); a mate without a hit next to its partner is
/// aligned in a window beside it (mate rescue, as in hla-wgs). The primary hit on a decoy means the
/// read belongs elsewhere in the genome: no record for that mate.
pub fn pair_hits(idx: &aln::Index, n_targets: usize, x: &Fq, y: &Fq, targets: &[Target], tids: &AHashMap<String, usize>, haps: Option<&crate::haps::Haps>) -> (Vec<Hit>, Vec<Hit>) {
    const RESCUE_MIN: i32 = 40;
    let mut m = [idx.map(&x.seq), idx.map(&y.seq)];
    let qs = [&x.seq, &y.seq];
    if let Some(hp) = haps {
        // a pair that the targets hold without a difference needs no other haplotype
        let perfect = *HAPS_SKIP && (0..2).all(|k| m[k].first().is_some_and(|h| h.seq < n_targets && h.score >= idx.opts.sc.a * qs[k].len() as i32));
        for k in 0..2 {
            if !perfect {
                hp.raise(idx, qs[k], &mut m[k]);
            }
        }
    }
    // mate rescue next to the partner's best hit
    for mate in 0..2 {
        if *NO_RESCUE {
            break;
        }
        let other = 1 - mate;
        let Some(p) = m[other].first().cloned() else { continue };
        let near = |h: &aln::Hit| h.seq == p.seq && h.fwd != p.fwd && (h.r_st as i64 - p.r_st as i64).abs() <= 1500;
        if m[mate].iter().any(near) {
            continue;
        }
        let seq = &idx.seqs[p.seq];
        let (w0, w1) = (p.r_st.saturating_sub(1000), (p.r_en + 1000).min(seq.len()));
        let qo: Vec<u8> = if p.fwd { aln::revcomp(qs[mate]) } else { qs[mate].to_ascii_uppercase() };
        let sub = aln::Index::small_for(&seq[w0..w1], aln::Opts::sr_single(), &qo);
        // a rescued mate must align as a whole and well: a partial piece of a mate that belongs to
        // another copy elsewhere would make the pair look aligned and keep the partner's MAPQ up
        let ql = qo.len();
        let good = |h: &aln::Hit| if *OLD_RESCUE { h.score >= RESCUE_MIN } else { (h.q_en - h.q_st) * 10 >= ql * 9 && h.score as usize >= ql };
        if let Some(mut h) = sub.map(&qo).into_iter().find(|h| h.fwd && good(h)) {
            // back to the read's own orientation
            h.seq = p.seq;
            h.r_st += w0;
            h.r_en += w0;
            h.fwd = !p.fwd;
            if p.fwd {
                let l = qo.len();
                let (a, b) = (l - h.q_en, l - h.q_st);
                h.q_st = a;
                h.q_en = b;
            }
            m[mate].push(h);
            m[mate].sort_by(|a, b| b.score.cmp(&a.score));
        }
    }
    // primary per mate: best single hits, or the best proper pair if it scores higher with the bonus
    let proper = |a: &aln::Hit, b: &aln::Hit| {
        a.seq == b.seq && a.fwd != b.fwd && {
            let (l, r) = if a.r_st <= b.r_st { (a, b) } else { (b, a) };
            l.fwd && !r.fwd && r.r_en.max(l.r_en) - l.r_st <= 2000
        }
    };
    let top = |k: usize| m[k].first().map_or(0, |h| h.score);
    let mut pairs: Vec<(i32, usize, usize)> = vec![];
    for (i, a) in m[0].iter().enumerate().take(20) {
        for (j, b) in m[1].iter().enumerate().take(20) {
            if proper(a, b) {
                pairs.push((a.score + b.score + BONUS, i, j));
            }
        }
    }
    pairs.sort_by(|a, b| b.0.cmp(&a.0));
    let paired = pairs.first().filter(|p| p.0 >= top(0) + top(1)).copied();
    let pick = match paired {
        Some((_, i, j)) => [Some(i), Some(j)],
        None => [(!m[0].is_empty()).then_some(0), (!m[1].is_empty()).then_some(0)],
    };
    // the pair's MAPQ as minimap2 (pe.c): the better mate's MAPQ, limited by how much the best pair
    // beats the next ones; a mate below it is raised to 0.2 own + 0.8 pair
    let single = |k: usize, pi: usize| {
        let p = &m[k][pi];
        let ov = |a: &aln::Hit, b: &aln::Hit| (a.q_en.min(b.q_en) as i64 - a.q_st.max(b.q_st) as i64).max(0) as usize;
        let s2 = m[k].iter().enumerate().filter(|(i, h)| *i != pi && ov(h, p) * 2 >= (p.q_en - p.q_st)).map(|(_, h)| h.score).max().unwrap_or(0);
        mapq_of(p.score, s2, p)
    };
    let mut qpe: [Option<u8>; 2] = [None, None];
    if let Some((ps, i, j)) = paired {
        if *OLD_MAPQ {
            let p2 = pairs.iter().skip(1).map(|x| x.0).next().unwrap_or(0);
            let v = |h: &aln::Hit| mapq_of(ps, p2, h);
            qpe = [Some(v(&m[0][i])), Some(v(&m[1][j]))];
        } else {
            let (q0, q1) = (single(0, i), single(1, j));
            let mut pe = q0.max(q1) as f64;
            if pairs.len() > 1 {
                let n_sub = pairs.iter().filter(|x| x.0 + 2 * 2 >= ps).count().max(1) as f64;
                let alt = 6.02 * (ps - pairs[1].0) as f64 / 2.0 - 4.343 * n_sub.ln();
                // PJALIGN_PAIR_MQ=m: a pair that beats the next pair by more than m decides by that margin,
                // also when each mate alone fits two copies equally (the mates together span the sites
                // that differ)
                pe = if *PAIR_MQ > 0 && ps - pairs[1].0 > *PAIR_MQ { alt.min(60.0) } else { pe.min(alt) };
            }
            let lift = |q: u8| {
                let q = if (q as f64) < pe { (0.2 * q as f64 + 0.8 * pe + 0.499) as u8 } else { q };
                let floor = if pairs.len() == 1 { 2 } else if ps > pairs[1].0 { 1 } else { 0 };
                q.max(floor).min(60)
            };
            qpe = [Some(lift(q0)), Some(lift(q1))];
        }
    }
    // the haplotypes put the pair at a place although the targets themselves do not clearly prefer it
    let against = haps.is_some() && paired.is_some_and(|(_, i, j)| {
        let plain = |i: usize, j: usize| m[0][i].score - m[0][i].raise + m[1][j].score - m[1][j].raise;
        let own = plain(i, j);
        pairs.iter().any(|x| (x.1, x.2) != (i, j) && plain(x.1, x.2) + *HAPS_NEAR > own)
    });
    let mut out: [Vec<Hit>; 2] = [vec![], vec![]];
    let mut gone = false;
    for k in 0..2 {
        let Some(pi) = pick[k] else { continue };
        let p = &m[k][pi];
        if p.seq >= n_targets {
            continue;
        }
        let qlen = qs[k].len();
        let ov = |a: &aln::Hit, b: &aln::Hit| (a.q_en.min(b.q_en) as i64 - a.q_st.max(b.q_st) as i64).max(0) as usize;
        let s2 = m[k].iter().enumerate().filter(|(i, h)| *i != pi && ov(h, p) * 2 >= (p.q_en - p.q_st)).map(|(_, h)| h.score).max().unwrap_or(0);
        let mut q = mapq_of(p.score, s2, p);
        if paired.is_some() {
            q = qpe[k].unwrap_or(q).max(q);
        }
        // the mate's own margin says nothing when the pair fits as well with this mate at another copy:
        // the best proper pair that places this mate elsewhere limits its MAPQ too
        if let (Some((ps, i, j)), true) = (paired, *MATE_CAP) {
            let own = [i, j][k];
            if let Some(&(p2, ..)) = pairs.iter().find(|x| [x.1, x.2][k] != own) {
                let div = if against { *HAPS_DIV } else if m[0][i].nm + m[1][j].nm <= MATE_CLEAN.unwrap_or(haps.is_none() as usize) { 2.0 } else { *MATE_DIV };
                q = q.min((6.02 * (ps - p2) as f64 / div + 0.499).clamp(0.0, 60.0) as u8);
            }
        }
        if q >= 20 && from_elsewhere(idx, p, qs[k]) {
            gone = true;
        }
        if *MQ_DEBUG {
            let (ps, p2) = (pairs.first().map_or(0, |x| x.0), pairs.get(1).map_or(0, |x| x.0));
            eprintln!("mqd\t{}\t{k}\t{}\t{s2}\t{:.0}\t{:.0}\t{}\t{}\t{}\t{ps}\t{p2}\t{}\t{q}\t{gone}\t{}", x.name, p.score, p.chain, p.sub, p.nm, paired.is_some(), pairs.len(), m[k].len(), aln::ALIGN_CAP.get());
        }
        out[k].push(to_hit(p, qlen, targets, tids, q, false));
        // supplementary: hits on a part of the read the primary does not cover (split reads)
        let mut covered = vec![(p.q_st, p.q_en)];
        for (i, h) in m[k].iter().enumerate() {
            if i == pi || h.seq >= n_targets {
                continue;
            }
            let len = (h.q_en - h.q_st).max(1);
            let o = covered.iter().map(|&(a, b)| (h.q_en.min(b) as i64 - h.q_st.max(a) as i64).max(0) as usize).max().unwrap_or(0);
            if o * 2 >= len || len < 30 {
                continue;
            }
            // a piece that fits as well elsewhere (repeat copy, Alu) is no evidence of a split read
            let s2 = m[k].iter().enumerate().filter(|(j, g)| *j != i && ov(g, h) * 2 >= len).map(|(_, g)| g.score).max().unwrap_or(0);
            let sq = mapq_of(h.score, s2, h);
            if sq < 20 {
                continue;
            }
            covered.push((h.q_st, h.q_en));
            out[k].push(to_hit(h, qlen, targets, tids, q.min(sq), true));
        }
    }
    // a pair of the cheap pass (no unique 31-mers) that the genome test places outside the panel
    // (PJALIGN_FB_GONE), or whose aligned mates all have FB_NM or more differences, is left out: it
    // comes from a copy the panel does not hold, which minimap2 places there
    if aln::ALIGN_CAP.get() > 0 {
        let prim: Vec<&Hit> = out.iter().flatten().filter(|h| !h.supp).collect();
        let all_nm = |n: i32| !prim.is_empty() && prim.iter().all(|h| h.nm >= n);
        if (gone && *FB_GONE && all_nm(*FB_GONE_NM)) || (*FB_NM > 0 && all_nm(*FB_NM)) {
            return (vec![], vec![]);
        }
    }
    if gone {
        // the fragment comes from a copy outside the panel: no confident placement for either mate
        out.iter_mut().flatten().for_each(|h| h.mapq = 0);
    }
    let [a, b] = out;
    (a, b)
}


/// target intervals (0-based, end exclusive; flanks already added by the caller), merged per
/// chromosome, clipped to the contig lengths and loaded from the indexed reference
pub fn targets(reference: &str, intervals: &[(String, u64, u64)], lengths: &[(String, u64)]) -> io::Result<Vec<Target>> {
    let mut iv: Vec<(String, u64, u64)> = intervals.to_vec();
    iv.sort();
    let mut merged: Vec<(String, u64, u64)> = vec![];
    for (c, s, e) in iv {
        let len = lengths.iter().find(|x| x.0 == c).map(|x| x.1).unwrap_or(e);
        let e = e.min(len);
        match merged.last_mut() {
            Some(m) if m.0 == c && s <= m.2 => m.2 = m.2.max(e),
            _ => merged.push((c, s, e)),
        }
    }
    let mut fa = noodles::fasta::io::indexed_reader::Builder::default().build_from_path(reference)?;
    merged
        .into_iter()
        .map(|(c, s, e)| Ok(Target { name: format!("{c}:{}-{e}", s + 1), seq: read_fasta_region(&mut fa, &c, s, e)?, chrom: c, start: s }))
        .collect()
}

/// contig names and lengths from REF.fai
pub fn contigs(reference: &str) -> io::Result<Vec<(String, u64)>> {
    Ok(std::fs::read_to_string(format!("{reference}.fai"))
        .map_err(|e| io::Error::new(e.kind(), format!("PA-E002 {reference}.fai: {e} (index the reference with `pjalign faidx` or samtools faidx)")))?
        .lines()
        .filter_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Some((f.first()?.to_string(), f.get(1)?.parse().ok()?))
        })
        .collect())
}

/// Everything one alignment run needs: the reference's contigs, the targets, the aligner index over
/// targets and decoys, and the read filter.
/// two bits of 2^29 for a decoy 31-mer
fn dbits_of(k: u64) -> [usize; 2] {
    [(k.wrapping_mul(0xC2B2_AE3D_27D4_EB4F) >> 35) as usize, (k.wrapping_mul(0x1656_67B1_9E37_79F9) >> 35) as usize]
}

/// the filter word of a 31-mer and its bits in it: two for a filter 31-mer (`unique`), one for a
/// 31-mer of the targets. One 64-bit word per k-mer (blocked Bloom filter, 2^22 words, 32 MB): a read
/// k-mer touches one cache line, and the two unique bits make a false hit (which costs a hash set
/// lookup) rare (~0.2 % instead of ~4 % with one bit per slot)
#[inline]
fn uword(k: u64) -> (usize, u64, u64) {
    let w = (k.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 42) as usize;
    let x = k.wrapping_mul(0xD6E8_FEB8_6659_FD93) >> 40;
    ((w), (1u64 << (x & 63)) | (1u64 << (x >> 6 & 63)), 1u64 << (x >> 12 & 63))
}

fn ubits_of(set: &AHashSet<u64>, targets: &[Vec<u8>]) -> Vec<u64> {
    use std::sync::atomic::Ordering::Relaxed;
    // bits are OR-ed in, so the order does not matter: filled in parallel
    let v = zeroed_huge_atomic(1 << 22);
    let keys: Vec<u64> = set.iter().copied().collect();
    keys.par_chunks(1 << 16).for_each(|c| {
        for &k in c {
            let (w, u, _) = uword(k);
            v[w].fetch_or(u, Relaxed);
        }
    });
    seq_pieces(targets).par_iter().for_each(|p| {
        kmers(p, |k| {
            let (w, _, t) = uword(k);
            v[w].fetch_or(t, Relaxed);
        });
    });
    v.into_iter().map(|a| a.into_inner()).collect()
}

/// sequences cut into pieces of 1 Mb that overlap by K - 1, so that together they hold every 31-mer once
fn seq_pieces(seqs: &[Vec<u8>]) -> Vec<&[u8]> {
    const P: usize = 1 << 20;
    let mut out = vec![];
    for sq in seqs {
        let mut a = 0;
        while a < sq.len() {
            let b = (a + P + K - 1).min(sq.len());
            out.push(&sq[a..b]);
            if b == sq.len() {
                break;
            }
            a += P;
        }
    }
    out
}

pub struct Panel {
    pub contigs: Vec<(String, u64)>,
    pub names: Vec<String>,
    pub tids: AHashMap<String, usize>,
    /// targets without their sequence (the index holds it): name, chromosome, start
    pub targets: Vec<Target>,
    pub n_targets: usize,
    pub idx: aln::Index,
    /// genome-unique 31-mers of the targets; None in panel mode (no read filter)
    pub unique: Option<AHashSet<u64>>,
    /// bit filter in front of `unique` (2^28 bits, one bit per k-mer): most read k-mers miss it and
    /// never touch the hash set
    ubits: Vec<u64>,
    /// 61-mers of the panel (targets and decoys), 2^30 bits, two hashes: with the filter of the genome
    /// outside the panel (ELSEWHERE) a read shows 61-mers that only the panel has (PJALIGN_U61)
    pbits: Vec<u64>,
    /// 31-mers of the decoys, 2^29 bits, two hashes (only with PJALIGN_ALIGN_T)
    dbits: Vec<u64>,
    /// known haplotypes of the targets (`--variants`; PJALIGN_HAPS=0: only in the read filter)
    haps: Option<crate::haps::Haps>,
    /// decoy loci: chromosome, start, end (0-based)
    pub decoys: Vec<(String, u64, u64)>,
}

impl Panel {
    /// targeted mode: `intervals` on the reference (0-based, end exclusive, flanks included);
    /// the scan result is cached as REF.<cache_suffix>
    pub fn build(reference: &str, intervals: &[(String, u64, u64)], cache_suffix: &str) -> io::Result<Panel> {
        Panel::build_with(reference, intervals, cache_suffix, None)
    }

    /// as `build`, with a FASTA of known variants of the targets for the read filter (`variant_kmers`)
    pub fn build_with(reference: &str, intervals: &[(String, u64, u64)], cache_suffix: &str, variants: Option<&str>) -> io::Result<Panel> {
        let t0 = std::time::Instant::now();
        let contigs = contigs(reference)?;
        let tids: AHashMap<String, usize> = contigs.iter().enumerate().map(|(i, c)| (c.0.clone(), i)).collect();
        let names: Vec<String> = contigs.iter().map(|c| c.0.clone()).collect();
        for (c, _, _) in intervals {
            if !tids.contains_key(c) {
                return Err(io::Error::new(io::ErrorKind::InvalidInput, format!("PA-E005 region on {c}, which the reference does not have")));
            }
        }
        let tg = targets(reference, intervals, &contigs)?;
        let scan = scan_reference(reference, &tg, cache_suffix)?;
        // decoys (paralogs elsewhere) join the alignment panel, so that their reads find their own locus
        let decoy_seqs: Vec<(String, Vec<u8>)> = {
            let mut fa = noodles::fasta::io::indexed_reader::Builder::default().build_from_path(reference)?;
            scan.decoys
                .iter()
                .map(|(c, s, e)| {
                    let len = contigs.iter().find(|x| &x.0 == c).map(|x| x.1).unwrap_or(*e);
                    Ok((format!("decoy|{c}:{}-{}", s + 1, (*e).min(len)), read_fasta_region(&mut fa, c, *s, (*e).min(len))?))
                })
                .collect::<io::Result<_>>()?
        };
        if *ELSEWHERE_ON && ELSEWHERE.get().is_none() {
            let panel: Vec<(String, u64, u64)> = tg.iter().map(|t| (t.chrom.clone(), t.start, t.start + t.seq.len() as u64)).chain(scan.decoys.iter().cloned()).collect();
            let b = elsewhere_bloom(reference, cache_suffix, &panel)?;
            let _ = ELSEWHERE.set(b);
        }
        if *GENOME_ON && crate::genome::G.get().is_none() {
            let g = crate::genome::Genome::load(reference)?;
            let _ = crate::genome::G.set(g);
        }
        let var = match variants {
            Some(f) => {
                let v = haplotypes(reference, f, &tg, &scan.unique, cache_suffix)?;
                eprintln!("pjalign: variants of the targets: {} stretches ({} kb), {} 31-mers that the reference lacks", v.given.0, v.given.1 / 1000, v.kmers.len());
                v
            }
            None => Default::default(),
        };
        let decoy_bp: usize = decoy_seqs.iter().map(|d| d.1.len()).sum();
        eprintln!("pjalign: {} targets, {} unique 31-mers, {} decoy loci ({} kb) ({:.0} s)", tg.len(), scan.unique.len(), decoy_seqs.len(), decoy_bp / 1000, t0.elapsed().as_secs_f64());
        let n_targets = tg.len();
        // chains below half the best chain are not aligned (PJALIGN_CHAIN_RATIO, 0 = all, as 0.1.0).
        // Whole GRCh38, MHC + KIR + LPA + BRCA1/2, 10.9 million simulated pairs: 266 -> 148 s at 4
        // threads; confidently wrong 3 -> 5 and reads from elsewhere with MAPQ >= 20 29 -> 31 of
        // 1,254,426 (within the spread of single reads), placed correctly 1,250,067 -> 1,250,066.
        // equal anchor shapes are rare on long targets and decoys: chaining them once saves less than the
        // shape keys cost (1 million pairs of the whole-genome set 41.0 -> 37.8 s, same output)
        let mut opts = aln::Opts { chain_ratio: *CHAIN_RATIO, memo: false, ..aln::Opts::sr() };
        // k-mers with more than PJALIGN_MAX_OCC hits in the panel give no anchors (0.1.0: 5000).
        // Same set as above: 50 with decoys from 20 k-mers takes 87 s instead of 304 s (145 s with
        // the 0.1.0 decoys); with the 0.1.0 decoys alone 50 lets 9 more reads from elsewhere in.
        // the read is looked up with minimizers (smallest hash of 11 consecutive 21-mers, as minimap2 -x sr)
        // instead of every 21-mer (PJALIGN_WIN, 0 = all as 0.1.0). Whole-genome set, the same run of
        // the cloud machine: 82 -> 54 s, correct with MAPQ >= 20 1,245,471 -> 1,246,615, confidently
        // wrong 2 -> 1, from elsewhere 9 -> 8, not aligned 3,328 -> 3,340. BRCA1/2 set: 45,314 -> 45,320.
        opts.win = crate::switch("PJALIGN_WIN", "").ok().and_then(|v| v.parse().ok()).unwrap_or(11);
        if let Some(b) = crate::switch("PJALIGN_EXT_BW", "").ok().and_then(|v| v.parse().ok()) {
            opts.sc.bw = b;
        }
        opts.full = crate::switch("PJALIGN_FULL", "").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0);
        opts.max_occ = crate::switch("PJALIGN_MAX_OCC", "").ok().and_then(|v| v.parse().ok()).unwrap_or(50);
        let idx = aln::Index::new(
            tg.iter().map(|t| t.name.clone()).chain(decoy_seqs.iter().map(|d| d.0.clone())).collect(),
            tg.iter().map(|t| t.seq.clone()).chain(decoy_seqs.iter().map(|d| d.1.clone())).collect(),
            opts,
        );
        let targets = tg.into_iter().map(|t| Target { name: t.name, seq: vec![], chrom: t.chrom, start: t.start }).collect();
        eprintln!("pjalign: {} panel-complete 31-mers (copies only in targets and decoys)", scan.complete.len());
        // the read filter: genome-unique 31-mers, and with PJALIGN_COMPLETE (default) also the
        // 31-mers whose every copy lies in the panel. BRCA2, simulated: pairs inside a repeat whose
        // other copies are decoys (best decoy 8 mismatches away) were never aligned; minimap2 placed
        // them with MAPQ 56-60. PJALIGN_COMPLETE=0: genome-unique only (0.1.0).
        let mut screen = scan.unique;
        if *COMPLETE {
            screen.extend(scan.complete);
        }
        screen.extend(&var.kmers);
        let pbits = if *U61 && ELSEWHERE.get().is_some() {
            let v = zeroed_huge_atomic(1 << 24);
            // only the targets: a read from a decoy has 61-mers that only the panel has as well
            idx.seqs[..n_targets].par_iter().chain(&var.seqs).chain(&var.rest).for_each(|sq| {
                long_kmers(sq, *EK, |_, k| {
                    for i in pbit_hashes(k) {
                        v[i >> 6].fetch_or(1 << (i & 63), std::sync::atomic::Ordering::Relaxed);
                    }
                })
            });
            v.into_iter().map(|a| a.into_inner()).collect()
        } else {
            vec![]
        };
        let mut ubits = ubits_of(&screen, if pbits.is_empty() { &[] } else { &idx.seqs[..n_targets] });
        // the quick look (SCREEN_SKIP) asks for any 31-mer of the targets: those of the variants count
        for &k in &var.kmers {
            let (w, _, t) = uword(k);
            ubits[w] |= t;
        }
        let dbits = if *ALIGN_T > 0 {
            let v = zeroed_huge_atomic(1 << 23);
            seq_pieces(&idx.seqs[n_targets..]).par_iter().for_each(|sq| {
                kmers(sq, |k| {
                    for b in dbits_of(k) {
                        v[b >> 6].fetch_or(1 << (b & 63), std::sync::atomic::Ordering::Relaxed);
                    }
                });
            });
            v.into_iter().map(|a| a.into_inner()).collect()
        } else {
            vec![]
        };
        let haps = (var.given.0 > 0 && !crate::switch("PJALIGN_HAPS", "").is_ok_and(|v| v == "0")).then(|| crate::haps::Haps::new(var));
        if let Some(h) = &haps {
            let (n, b) = h.size();
            eprintln!("pjalign: haplotypes: {n} stretches ({} kb) ({:.0} s)", b / 1000, t0.elapsed().as_secs_f64());
        }
        Ok(Panel { contigs, names, tids, targets, n_targets, idx, haps, ubits, pbits, dbits, unique: Some(screen), decoys: scan.decoys })
    }

    /// panel mode: every sequence of a small FASTA is a target, coordinates are on these sequences
    pub fn from_panel(fasta: &str) -> io::Result<Panel> {
        let mut seqs: Vec<(String, Vec<u8>)> = vec![];
        for line in BufReader::new(std::fs::File::open(fasta).map_err(|e| io::Error::new(e.kind(), format!("PA-E001 {fasta}: {e}")))?).lines() {
            let line = line?;
            if let Some(h) = line.strip_prefix('>') {
                seqs.push((h.split_whitespace().next().unwrap_or("").to_string(), vec![]));
            } else if let Some(s) = seqs.last_mut() {
                s.1.extend(line.trim_end().bytes().map(|b| b.to_ascii_uppercase()));
            }
        }
        if seqs.is_empty() {
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!("PA-E001 {fasta}: no FASTA sequence")));
        }
        let contigs: Vec<(String, u64)> = seqs.iter().map(|s| (s.0.clone(), s.1.len() as u64)).collect();
        let tids: AHashMap<String, usize> = contigs.iter().enumerate().map(|(i, c)| (c.0.clone(), i)).collect();
        let names: Vec<String> = contigs.iter().map(|c| c.0.clone()).collect();
        let targets = seqs.iter().map(|s| Target { name: s.0.clone(), seq: vec![], chrom: s.0.clone(), start: 0 }).collect();
        let n_targets = seqs.len();
        let idx = aln::Index::new(seqs.iter().map(|s| s.0.clone()).collect(), seqs.into_iter().map(|s| s.1).collect(), aln::Opts::sr());
        Ok(Panel { contigs, names, tids, targets, n_targets, idx, haps: None, unique: None, ubits: vec![], pbits: vec![], dbits: vec![], decoys: vec![] })
    }

    /// does a read carry at least two genome-unique 31-mers of the targets (always true in panel mode)
    /// genome-unique 31-mers (has_unique), or 61-mers that only the panel has (U61)
    pub fn has_unique2(&self, s: &[u8]) -> bool {
        self.has_unique(s) || self.unique61(s)
    }

    /// at least U61_MIN 61-mers of the read occur in the panel and nowhere else in the genome
    pub fn unique61(&self, s: &[u8]) -> bool {
        if self.pbits.is_empty() {
            return false;
        }
        // quick look first: a read of the targets has nearly all its 31-mers there
        if self.target_kmers(s) < *U61_T {
            return false;
        }
        self.unique61_known(s)
    }

    /// 31-mers of the read in the targets (bit filter), with `unique` in one pass: (unique >= 2, in targets)
    fn screen_read(&self, s: &[u8]) -> (bool, u32) {
        let Some(uniq) = &self.unique else { return (true, 0) };
        let (mut n, mut t) = (0, 0u32);
        if *SCREEN_PREFETCH {
            // all filter words of the read are requested from memory side by side before they are read
            // (one cache miss per 31-mer otherwise waits in turn); same answer as the scan below
            let skip = *SCREEN_SKIP;
            let mut gone = false;
            SCREEN_BUF.with(|b| {
                let mut b = b.borrow_mut();
                b.clear();
                kmers_lut(s, |k| b.push(k));
                // a read from elsewhere (most of them) has no target 31-mer at all: every skip-th
                // 31-mer is looked at first, and without a target bit among them the read is left out
                if skip > 1 && b.len() >= 2 * skip {
                    for &k in b.iter().step_by(skip) {
                        prefetch_word(&self.ubits, uword(k).0);
                    }
                    if b.iter().step_by(skip).all(|&k| {
                        let (i, _, tm) = uword(k);
                        self.ubits[i] & tm == 0
                    }) {
                        gone = true;
                        return;
                    }
                }
                for &k in b.iter() {
                    prefetch_word(&self.ubits, uword(k).0);
                }
                for &k in b.iter() {
                    let (i, u, tm) = uword(k);
                    let w = self.ubits[i];
                    if w & u == u && uniq.contains(&k) {
                        n += 1;
                    }
                    t += (w & tm != 0) as u32;
                    if n >= 2 {
                        break;
                    }
                }
            });
            if gone {
                return (false, 0);
            }
            return (n >= 2, t);
        }
        kmers_while(s, |k| {
            let (i, u, tm) = uword(k);
            let w = self.ubits[i];
            if w & u == u && uniq.contains(&k) {
                n += 1;
            }
            t += (w & tm != 0) as u32;
            n < 2
        });
        (n >= 2, t)
    }

    /// distinct 31-mers of the read in the targets and in the decoys
    fn target_decoy_kmers(&self, s: &[u8]) -> (u32, u32) {
        let mut v: Vec<u64> = Vec::with_capacity(s.len());
        kmers(s, |k| v.push(k));
        v.sort_unstable();
        v.dedup();
        let (mut t, mut d) = (0, 0);
        for &k in &v {
            let (i, _, tm) = uword(k);
            t += (self.ubits[i] & tm != 0) as u32;
            d += dbits_of(k).iter().all(|&c| self.dbits[c >> 6] >> (c & 63) & 1 != 0) as u32;
        }
        (t, d)
    }

    fn target_kmers(&self, s: &[u8]) -> u32 {
        let mut t = 0u32;
        kmers(s, |k| {
            let (i, _, tm) = uword(k);
            t += (self.ubits[i] & tm != 0) as u32;
        });
        t
    }

    fn unique61_known(&self, s: &[u8]) -> bool {
        self.count_unique61(s, *U61_MIN) >= *U61_MIN
    }

    /// 61-mers of the read that occur in the panel and nowhere else in the genome, counted up to `stop`
    fn count_unique61(&self, s: &[u8], stop: u32) -> u32 {
        U61_CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let Some(b) = ELSEWHERE.get() else { return 0 };
        let inp = |k: u64| pbit_hashes(k).iter().all(|&i| self.pbits[i >> 6] >> (i & 63) & 1 != 0);
        // the filter words are requested side by side before they are read (cache misses in two
        // filters of 2 GB): first the panel words of all 61-mers, then the genome words of those in
        // the panel; same count as one pass
        U61_BUF.with(|buf| {
            let mut ks = buf.borrow_mut();
            ks.clear();
            long_kmers(s, *EK, |_, k| {
                pbit_hashes(k).iter().for_each(|&i| prefetch_word(&self.pbits, i >> 6));
                ks.push(k);
            });
            ks.retain(|&k| inp(k));
            for &k in ks.iter() {
                bloom_hashes(k).iter().for_each(|&i| prefetch_word(b, i >> 6));
            }
            let mut n = 0u32;
            for &k in ks.iter() {
                if !bloom_has(b, k) {
                    n += 1;
                    if n >= stop {
                        break;
                    }
                }
            }
            n
        })
    }

    pub fn has_unique(&self, s: &[u8]) -> bool {
        let Some(uniq) = &self.unique else { return true };
        let mut n = 0;
        kmers_while(s, |k| {
            let (i, u, _) = uword(k);
            if self.ubits[i] & u == u && uniq.contains(&k) {
                n += 1;
            }
            n < 2
        });
        n >= 2
    }

    /// the records of one read pair (empty when neither mate aligns to a target)
    pub fn align_pair(&self, x: &Fq, y: &Fq) -> Vec<Rec> {
        if x.name != y.name {
            return vec![];
        }
                aln::OCC_DROPPED.set(false);
                let (mut h1, mut h2) = pair_hits(&self.idx, self.n_targets, x, y, &self.targets, &self.tids, self.haps.as_ref());
                // the anchor limit (PJALIGN_MAX_OCC) can hide the true copy of a read from a paralog:
                // a confident mate with OCC_RETRY_NM or more differences is aligned again with all anchors.
                // Whole-genome set: 3 (default) 83 -> 105 s, confidently wrong 5 -> 2, from elsewhere with
                // MAPQ >= 20 22 -> 9, correct with MAPQ >= 20 -30; 4: 94 s, 3, 12; 2: 157 s, 3, 8. 0 = off.
                // Only when the limit dropped a k-mer (else nothing was hidden), and with a limit of
                // PJALIGN_OCC_RETRY_MAX (150) instead of 5000: 105 s -> 70 s, same errors, +10 correct.
                if *OCC_RETRY_NM > 0 && aln::OCC_CAP.get() == 0 && self.idx.opts.max_occ < 5000 && (aln::OCC_DROPPED.get() || *OCC_RETRY_ALL)
                    && h1.iter().chain(h2.iter()).any(|z| !z.supp && z.mapq >= 20 && z.nm >= *OCC_RETRY_NM)
                {
                    OCC_RETRIES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    aln::OCC_OVERRIDE.set(*OCC_RETRY_MAX);
                    (h1, h2) = pair_hits(&self.idx, self.n_targets, x, y, &self.targets, &self.tids, self.haps.as_ref());
                    aln::OCC_OVERRIDE.set(0);
                }
                // a read without genome-unique 31-mers of its own could come from a copy outside the
                // targets (segmental duplication, repeat): mapping quality 0, as BWA gives it on the
                // whole genome
                // likewise a read whose mate does not align to the targets at all: the pair comes from
                // another locus (the targets have 2 kb flanks, so mates of gene reads lie inside them)
                // a mate aligned with less than half of its bases and no second piece elsewhere (the rest
                // fits nowhere in the panel) counts as unaligned as well: minimap2 leaves such mates
                // unmapped, and its partner most likely comes from another locus too
                let partial = |h: &[Hit], q: usize| {
                    h.len() == 1 && {
                        let al: u32 = h[0].cigar.iter().filter(|c| c.1 == 'M' || c.1 == 'I').map(|c| c.0).sum();
                        (al as f64) < *PARTIAL * q as f64
                    }
                };
                let (p1, p2) = (partial(&h1, x.seq.len()), partial(&h2, y.seq.len()));
                // does a partly aligned mate take its partner's MAPQ? (see PARTIAL_MATE)
                let frac = |h: &[Hit], q: usize| h.first().map(|z| z.cigar.iter().filter(|c| c.1 == 'M' || c.1 == 'I').map(|c| c.0).sum::<u32>() as f64 / q as f64).unwrap_or(0.0);
                let proper = match (h1.iter().find(|z| !z.supp), h2.iter().find(|z| !z.supp)) {
                    (Some(a), Some(b)) => a.tid == b.tid && a.rev != b.rev && {
                        let (l, r) = if a.pos <= b.pos { (a, b) } else { (b, a) };
                        !l.rev && r.rev && r.end.max(l.end) - l.pos <= 2000
                    },
                    _ => false,
                };
                let takes = |p: bool, f: f64| p && PARTIAL_MATE.unwrap_or(!(proper && f >= *PARTIAL_KEEP));
                let (t1, t2) = (takes(p1, frac(&h1, x.seq.len())), takes(p2, frac(&h2, y.seq.len())));
                let (u1, u2) = (h1.iter().all(|z| z.supp) || t1, h2.iter().all(|z| z.supp) || t2);
                for (h, p) in [(&mut h1, p1), (&mut h2, p2)] {
                    if p {
                        h.iter_mut().for_each(|z| z.mapq = 0);
                    }
                }
                // a read without genome-unique 31-mers of its own keeps its (pair) MAPQ when it forms a
                // proper pair with a fully aligned mate that has them: the fragment then comes from the
                // target, as minimap2 decides through the pair (PJALIGN_PAIRUNIQ=0: always MAPQ 0, 81a3375).
                // Simulated chr13+chr17, BRCA1/2: 306 correctly placed reads in repeats of the genes had MAPQ 0.
                let (q1, q2) = (self.has_unique2(&x.seq), self.has_unique2(&y.seq));
                // the look at the whole genome below can give the MAPQ back (G_LIFT)
                let gone61 = [&h1, &h2].iter().any(|h| h.iter().any(|z| !z.supp && z.mapq == 0 && z.score_mapq > 0));
                let mut liftable = *G_LIFT > 0 && proper && !u1 && !u2 && !p1 && !p2;
                // a place that a known haplotype lifted counts as sure only with 61-mers that nothing
                // outside the targets has: young repeats have copies that no index of the genome shows.
                // With few of them the pair is compared with the genome in any case.
                let mut raised = h1.iter().chain(h2.iter()).any(|z| !z.supp && z.by_hap);
                if raised && ELSEWHERE.get().is_some() {
                    let stop = (*HAPS_FEW61).max(*HAPS_CHECK);
                    let mut n = self.count_unique61(&x.seq, stop);
                    if n < stop {
                        n += self.count_unique61(&y.seq, stop - n);
                    }
                    liftable &= !gone61 || n >= *HAPS_GONE61;
                    if n < *HAPS_FEW61 {
                        liftable = false;
                        h1.iter_mut().chain(h2.iter_mut()).for_each(|z| z.mapq = 0);
                    }
                    raised = n < *HAPS_CHECK;
                }
                for (h, own, mate, mate_partial, mate_unaligned, f) in [(&mut h1, q1, q2, p2, u2, x), (&mut h2, q2, q1, p1, u1, y)] {
                    let by_pair = *PAIR_UNIQ && proper && mate && !mate_partial;
                    // a mate in a sequence that the reference lacks does not make a read unsure that has
                    // enough 61-mers of its own
                    let solo = || *SOLO61 > 0 && ELSEWHERE.get().is_some() && self.count_unique61(&f.seq, *SOLO61) >= *SOLO61;
                    if (!own && !by_pair) || (mate_unaligned && !solo()) {
                        h.iter_mut().for_each(|z| z.mapq = 0);
                    }
                }
        if let Some(g) = crate::genome::G.get() {
            let (p1, p2) = (h1.iter().find(|z| !z.supp), h2.iter().find(|z| !z.supp));
            if (p1.is_some() || p2.is_some()) && (raised || G_STRICT.get() > 0 || [p1, p2].iter().any(|p| p.map_or(true, |z| z.mapq < *G_MQ)) || self.few_unique61(x, y, p1, p2)) {
                // a second-try pair whose records already fall short of a perfect fit by more than
                // EMPTY_SMIN (a mismatch costs a + b, a clipped base a) needs no look at the genome
                if G_STRICT.get() > 0 && *EMPTY_SMIN >= 0 {
                    if let (Some(a), Some(b)) = (p1, p2) {
                        let sc = &self.idx.opts.sc;
                        let pen = |z: &Hit| z.nm * (sc.a + sc.b) + z.cigar.iter().filter(|c| c.1 == 'S').map(|c| c.0 as i32).sum::<i32>() * sc.a;
                        if pen(a) + pen(b) > *EMPTY_SMIN {
                            return vec![];
                        }
                    }
                }
                G_CHECKED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let tc = std::time::Instant::now();
                let raise = p1.map_or(0, |z| z.raise) + p2.map_or(0, |z| z.raise);
                let p_nm = p1.map_or(0, |z| z.nm as usize) + p2.map_or(0, |z| z.nm as usize);
                let place = self.better_elsewhere(g, x, y, p1, p2);
                if G_STRICT.get() > 0 {
                    crate::genome::prof_add(8, tc);
                }
                if let Elsewhere::Alone { mate, lead } = place {
                    let (own, other) = if mate == 0 { (&mut h1, &mut h2) } else { (&mut h2, &mut h1) };
                    other.clear();
                    let cap = if *G_ALONE_MQ { (6.02 * lead as f64 / *MATE_DIV).min(60.0) as u8 } else { 0 };
                    own.iter_mut().for_each(|z| z.mapq = z.score_mapq.min(cap));
                    return pair_records(x.name.as_bytes(), x, y, &h1, &h2, &self.names);
                }
                let Elsewhere::Here { tied, lead } = place else {
                    G_DROPPED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    return vec![];
                };
                if tied {
                    h1.iter_mut().chain(h2.iter_mut()).for_each(|z| z.mapq = 0);
                } else if liftable && G_STRICT.get() == 0 && lead < i32::MAX && lead >= if gone61 { *G_LIFT61 } else { *G_LIFT } {
                    let cap = (6.02 * lead as f64 / 2.0).min(60.0) as u8;
                    h1.iter_mut().chain(h2.iter_mut()).for_each(|z| z.mapq = z.mapq.max(z.score_mapq.min(cap)));
                }
                // the lead over the best place outside the targets limits the MAPQ as the lead over the
                // next pair inside them does
                if *G_LEAD && lead < i32::MAX && !tied {
                    let nm = p_nm;
                    let div = if nm <= MATE_CLEAN.unwrap_or(self.haps.is_none() as usize) { 2.0 } else { *MATE_DIV };
                    let lead = lead - raise * *G_LEAD_RAISE / 100;
                    let cap = (6.02 * lead.max(0) as f64 / div + 0.499).min(60.0) as u8;
                    h1.iter_mut().chain(h2.iter_mut()).for_each(|z| z.mapq = z.mapq.min(cap));
                }
            }
        }
        let shift_div = SHIFT_DIV.unwrap_or(if self.haps.is_some() { 8.0 } else { 4.0 });
        if shift_div > 0.0 {
            for (h, f) in [(&mut h1, x), (&mut h2, y)] {
                if let Some(z) = h.iter_mut().find(|z| !z.supp && z.mapq >= *SHIFT_MQ) {
                    if let Some(lead) = self.shifted(&f.seq, z) {
                        z.mapq = z.mapq.min((6.02 * lead.max(0) as f64 / shift_div + 0.499).min(60.0) as u8);
                    }
                }
            }
        }
        pair_records(x.name.as_bytes(), x, y, &h1, &h2, &self.names)
    }

    /// `shift_lead` of a placed read
    fn shifted(&self, seq: &[u8], z: &Hit) -> Option<i32> {
        let (t, tg) = self.targets[..self.n_targets].iter().enumerate().find(|(i, t)| self.tids[&t.chrom] == z.tid && z.pos >= t.start && z.end <= t.start + self.idx.seqs[*i].len() as u64)?;
        let r = &self.idx.seqs[t];
        let rc;
        let q = if z.rev {
            rc = aln::revcomp(seq);
            &rc[..]
        } else {
            seq
        };
        let clip = |c: Option<&(u32, char)>| c.filter(|c| c.1 == 'S').map_or(0, |c| c.0 as i64);
        let ds = (z.pos - tg.start) as i64 - clip(z.cigar.first());
        let de = (z.end - tg.start) as i64 + clip(z.cigar.last()) - q.len() as i64;
        let sc = &self.idx.opts.sc;
        shift_lead(q, r, (ds, de), z.score - 2 * sc.end_bonus, sc)
    }

    /// a confident pair with differences to the targets and few 61-mers of the targets alone: one
    /// base that sets the targets apart from a copy elsewhere is in up to 61 of them, and a second
    /// difference of the pair can make the copy fit as well (PJALIGN_G_FEW61, 30, 0 = off;
    /// 62 looks at more pairs with the same result on the whole-genome set)
    fn few_unique61(&self, x: &Fq, y: &Fq, p1: Option<&Hit>, p2: Option<&Hit>) -> bool {
        let few = *G_FEW61;
        if few == 0 || ELSEWHERE.get().is_none() || p1.map_or(0, |z| z.nm) + p2.map_or(0, |z| z.nm) == 0 {
            return false;
        }
        let n = self.count_unique61(&x.seq, few);
        n < few && n + self.count_unique61(&y.seq, few - n) < few
    }

    /// does the pair fit a place of the whole genome outside the targets better than its place in
    /// the targets, and if not, does it fit one as well (see G_CAP)? Both scored the same way (banded local alignment of each mate at its place; a
    /// mate without a place of its own is looked for next to its partner)
    fn better_elsewhere(&self, g: &crate::genome::Genome, x: &Fq, y: &Fq, p1: Option<&Hit>, p2: Option<&Hit>) -> Elsewhere {
        use crate::genome::Place;
        let sc = &self.idx.opts.sc;
        let (r1, r2) = (aln::revcomp(&x.seq), aln::revcomp(&y.seq));
        let q = [(&x.seq[..], &r1[..]), (&y.seq[..], &r2[..])];
        const INS: i64 = 1500;
        // global diagonal of a panel record: position minus the leading soft clip
        let diag = |z: &Hit| -> Option<(bool, i64)> {
            let c = g.contig(&self.names[z.tid])?;
            let lead = z.cigar.first().filter(|c| c.1 == 'S').map_or(0, |c| c.0 as i64);
            Some((z.rev, g.starts[c] as i64 + z.pos as i64 - lead))
        };
        let inside = |d: i64| -> bool {
            let c = g.contig_of(d.max(0) as u64);
            let p = d - g.starts[c] as i64;
            self.targets[..self.n_targets].iter().enumerate().any(|(i, t)| t.chrom == g.names[c] && p >= t.start as i64 - 200 && p < (t.start + self.idx.seqs[i].len() as u64) as i64 + 200)
        };
        let same_contig = |a: i64, b: i64| g.contig_of(a.max(0) as u64) == g.contig_of(b.max(0) as u64);
        // score of a pair of places; a mate without a place is rescued next to the other one
        type Pl = Option<(bool, i64)>;
        let memo: std::cell::RefCell<Vec<((usize, bool, i64), (i32, Pl))>> = std::cell::RefCell::new(vec![]);
        let memo_at: std::cell::RefCell<AHashMap<(usize, bool, i64), i32>> = std::cell::RefCell::new(AHashMap::new());
        let pair_full = |a: Pl, b: Pl| -> (i32, i64, Pl, Pl) {
            let one = |k: usize, me: Pl, other: Pl| -> (i32, Pl) {
                match (me, other) {
                    (Some((rev, d)), _) => {
                        let key = (k, rev, d);
                        if let Some(&v) = memo_at.borrow().get(&key) {
                            return (v, me);
                        }
                        let v = g.score_at(q[k].0, q[k].1, rev, d, sc);
                        memo_at.borrow_mut().insert(key, v);
                        (v, me)
                    }
                    // the mate lies downstream of a forward partner, upstream of a reverse one
                    (None, Some((rev, d))) => {
                        let key = (k, rev, d);
                        if let Some(&(_, v)) = memo.borrow().iter().find(|m| m.0 == key) {
                            return v;
                        }
                        let ql = q[k].0.len() as i64;
                        let (lo, hi) = if *G_DIR { if rev { (d + ql - INS, d + ql) } else { (d, d + INS) } } else { (d - INS, d + INS) };
                        // the mate's minimizers of any copy number inside the window give its
                        // diagonals; the best supported one is aligned (no anchor: full search, or none)
                        let v = if *G_RESCUE_ANCH {
                            let ds = g.window_diags(q[k].0, !rev, lo, hi);
                            let mut best: Option<(usize, i64)> = None;
                            let mut i = 0;
                            while i < ds.len() {
                                let mut j = i + 1;
                                while j < ds.len() && ds[j] - ds[j - 1] <= 24 {
                                    j += 1;
                                }
                                if best.is_none_or(|b| j - i > b.0) {
                                    best = Some((j - i, ds[i + (j - i) / 2]));
                                }
                                i = j;
                            }
                            match best {
                                Some((_, dd)) => (g.score_at(q[k].0, q[k].1, !rev, dd, sc), Some((!rev, dd))),
                                None if *G_RESCUE_SW => (g.rescue(q[k].0, q[k].1, !rev, lo, hi, sc).0, None),
                                None => (0, None),
                            }
                        } else {
                            (g.rescue(q[k].0, q[k].1, !rev, lo, hi, sc).0, None)
                        };
                        memo.borrow_mut().push((key, v));
                        v
                    }
                    _ => (0, None),
                }
            };
            let (u, v) = (one(0, a, b), one(1, b, a));
            (u.0 + v.0, a.or(b).map_or(0, |p| p.1), u.1, v.1)
        };
        let pair_score = |a: Pl, b: Pl| -> (i32, i64) {
            let r = pair_full(a, b);
            (r.0, r.1)
        };
        // quality-aware score of a pair of places (a mismatch at a low base quality costs less);
        // a mate without a place keeps its plain score, scaled
        let qual_score = |a: Pl, b: Pl| -> i32 {
            let (_, _, u, v) = pair_full(a, b);
            let mut t = 0;
            for (k, pl, z) in [(0usize, u, x), (1usize, v, y)] {
                t += match pl {
                    Some((rev, d)) => g.score_at_q(q[k].0, q[k].1, &z.qual, rev, d, sc),
                    None => 0,
                };
            }
            t
        };
        let (pa, pb) = (p1.and_then(diag), p2.and_then(diag));
        let s_panel = pair_score(pa, pb).0 + p1.map_or(0, |z| z.raise) + p2.map_or(0, |z| z.raise);
        // a second-try pair (strict) comes from a copy of a repeat: the reads of the target copy fit
        // it nearly perfectly, those of other copies (diverged by a few per cent) are left out here
        // without a look at the genome
        if G_STRICT.get() > 0 && *EMPTY_SMIN >= 0 && s_panel < sc.a * (x.seq.len() + y.seq.len()) as i32 - *EMPTY_SMIN {
            return Elsewhere::Gone;
        }
        let mut an = vec![];
        let (mut best_in, mut best_out, mut at_out) = (s_panel, 0, 0i64);
        let mut ties_out: Vec<i64> = Vec::new();
        let (mut in_pair, mut out_pair): ((Pl, Pl), (Pl, Pl)) = ((pa, pb), (None, None));
        // tiers of the copy limit: most pairs from elsewhere show their place with few copies; a pair
        // of a high-copy repeat (Alu, L1) needs its minimizers with up to PJALIGN_G_OCC_HI copies
        let mut tiers: Vec<usize> = if *G_OCC_HI > *G_OCC { vec![*G_OCC, *G_OCC_HI] } else { vec![*G_OCC] };
        let strict = G_STRICT.get();
        if strict > 0 && *EMPTY_GOCC > *tiers.last().unwrap() {
            tiers.push(*EMPTY_GOCC);
        }
        // a place that a known haplotype lifted: the true copy of a young repeat can have only
        // minimizers over the copy limit
        if strict == 0 && *HAPS_GOCC > *tiers.last().unwrap() && [p1, p2].iter().flatten().any(|z| z.by_hap) {
            tiers.push(*HAPS_GOCC);
        }
        let mut out_seen: Vec<(Pl, Pl)> = vec![];
        // the pair as a whole fits better outside: one of its mates can still belong here, when the
        // other one lies in a sequence that the reference lacks (an inserted repeat)
        let alone = |seen: &[(Pl, Pl)]| -> Elsewhere {
            if *G_ALONE <= 0 {
                return Elsewhere::Gone;
            }
            let solo = |k: usize, pl: Pl| pl.map_or(0, |(rev, d)| g.score_at(q[k].0, q[k].1, rev, d, sc));
            let mut best = (0, 0);
            for (k, z, h, pl) in [(0usize, x, p1, pa), (1, y, p2, pb)] {
                let Some(h) = h else { continue };
                let own = solo(k, pl);
                if own < sc.a * z.seq.len() as i32 - *G_ALONE_MIN || self.count_unique61(&z.seq, *G_ALONE61) < *G_ALONE61 {
                    continue;
                }
                let out = seen.iter().map(|&(a, b)| { let f = pair_full(a, b); solo(k, if k == 0 { f.2 } else { f.3 }) }).max().unwrap_or(0);
                if own - out > best.0 && h.score_mapq > 0 {
                    best = (own - out, k);
                }
            }
            if best.0 >= *G_ALONE { Elsewhere::Alone { mate: best.1, lead: best.0 } } else { Elsewhere::Gone }
        };
        let mut blind_done = false;
        let mut ti = 0;
        while ti < tiers.len() {
        let occ = tiers[ti];
        let tp = std::time::Instant::now();
        g.anchors(&x.seq, occ, &mut an);
        let l1 = crate::genome::places_by_d(&mut an).0;
        g.anchors(&y.seq, occ, &mut an);
        let (l2, l2d) = crate::genome::places_by_d(&mut an);
        crate::genome::prof_add(4, tp);
        let mut cands: Vec<(u32, Option<Place>, Option<Place>)> = vec![];
        // all pairs of places within an insert (l2 by diagonal, a window per place of l1)
        let s2: Vec<Place> = if *G_PLACES < l2.len() {
            let mut s: Vec<Place> = l2.iter().take(*G_PLACES).copied().collect();
            s.sort_unstable_by_key(|p| p.d);
            s
        } else {
            l2d
        };
        for a in l1.iter().take(*G_PLACES) {
            let lo = s2.partition_point(|p| p.d < a.d - INS);
            for b in s2[lo..].iter().take_while(|p| p.d <= a.d + INS) {
                if a.rev != b.rev && same_contig(a.d, b.d) {
                    cands.push((a.n + b.n, Some(*a), Some(*b)));
                }
            }
        }
        // single places of one mate: the best few outside the targets and inside them (a read of
        // a tandem repeat in a target, such as the LPA kringles, has many places there)
        for (k, l) in [(0, &l1), (1, &l2)] {
            for want_in in [false, true] {
                for p in l.iter().filter(|p| inside(p.d) == want_in).take(if want_in { *G_IN } else { 3 }) {
                    cands.push(if k == 0 { (p.n, Some(*p), None) } else { (p.n, None, Some(*p)) });
                }
            }
        }
        // last tier: places of the mate with many places (a repeat) paired with its partner's
        // minimizers of any copy number inside the insert window (the partner's own places may all
        // be over the copy limit)
        if *G_WIN > 0 && ti + 1 == tiers.len() {
            let ql = [x.seq.len() as i64, y.seq.len() as i64];
            for (k, l) in [(0usize, &l1), (1usize, &l2)] {
                let o = 1 - k;
                let runs = g.runs(q[o].0);
                for p in l.iter().filter(|p| !inside(p.d)).take(*G_WIN) {
                    // the partner lies downstream of a forward place, upstream of a reverse one
                    let (lo, hi) = if p.rev { (p.d + ql[k] - INS, p.d + ql[k]) } else { (p.d, p.d + INS) };
                    if let Some((n, d)) = g.runs_in(&runs, q[o].0.len(), !p.rev, lo, hi) {
                        let other = Place { rev: !p.rev, d, n };
                        cands.push(if k == 0 { (p.n + n, Some(*p), Some(other)) } else { (p.n + n, Some(other), Some(*p)) });
                    }
                }
            }
        }
        let ins_of = |a: Option<Place>, b: Option<Place>| a.is_some_and(|p| inside(p.d)) || b.is_some_and(|p| inside(p.d));
        // only the first `cap` of each kind (inside, outside) in count order are scored: candidates
        // below the cap-th count of their kind are dropped before the (stable) sort, which keeps
        // the order of the rest
        let cap = if strict > 0 { *EMPTY_CANDS } else { *G_CANDS };
        if *CANDS_TRIM && cands.len() > 4 * cap {
            let kinds: Vec<bool> = cands.iter().map(|c| ins_of(c.1, c.2)).collect();
            let thr = |want: bool| -> u32 {
                let mut v: Vec<u32> = cands.iter().zip(&kinds).filter(|(_, k)| **k == want).map(|(c, _)| c.0).collect();
                if v.len() <= cap {
                    return 0;
                }
                let i = v.len() - cap;
                *v.select_nth_unstable(i).1
            };
            let (ti_, to_) = (thr(true), thr(false));
            let mut it = kinds.iter();
            cands.retain(|c| c.0 >= if *it.next().unwrap() { ti_ } else { to_ });
        }
        cands.sort_by(|u, v| v.0.cmp(&u.0));
        // the places of all candidates that the loop below looks at, scored side by side
        for k in 0..2 {
            let (mut n_in, mut n_out) = (0, 0);
            let mut at: Vec<(bool, i64)> = vec![];
            for &(_, a, b) in cands.iter() {
                let n = if ins_of(a, b) { &mut n_in } else { &mut n_out };
                if *n >= cap {
                    continue;
                }
                *n += 1;
                at.extend([a, b][k].map(|p| (p.rev, p.d)).filter(|p| !memo_at.borrow().contains_key(&(k, p.0, p.1))));
            }
            at.sort_unstable();
            at.dedup();
            let s = g.scores_at(q[k].0, q[k].1, &at, sc);
            memo_at.borrow_mut().extend(at.iter().zip(s).map(|(p, s)| ((k, p.0, p.1), s)));
        }
        let (mut n_in, mut n_out) = (0, 0);
        for &(_, a, b) in cands.iter() {
            let ins = ins_of(a, b);
            let n = if ins { &mut n_in } else { &mut n_out };
            if *n >= if strict > 0 { *EMPTY_CANDS } else { *G_CANDS } {
                continue;
            }
            *n += 1;
            let (pa_, pb_) = (a.map(|p| (p.rev, p.d)), b.map(|p| (p.rev, p.d)));
            let (s, d) = pair_score(pa_, pb_);
            if !ins {
                out_seen.push((pa_, pb_));
            }
            if ins {
                if s > best_in {
                    best_in = s;
                    in_pair = (pa_, pb_);
                }
            } else if s > best_out {
                best_out = s;
                at_out = d;
                out_pair = (pa_, pb_);
                ties_out.clear();
                ties_out.push(d);
            } else if s == best_out && ties_out.iter().all(|&t| (t - d).abs() > 500) {
                ties_out.push(d);
            }
        }
        if *G_DEBUG {
            let c = g.contig_of(at_out.max(0) as u64);
            eprintln!("gdb{strict}\t{}\t{s_panel}\t{best_in}\t{best_out}\t{}:{}\t{}\t{}\t{}\t{}", x.name, g.names[c], at_out - g.starts[c] as i64, l1.len(), l2.len(), cands.len(), ties_out.len());
        }
        // a lower tier decides only when it also saw a place in the targets: else the pair's own
        // copy may be one of the high-copy minimizers that the next tier looks at
        // a second-try pair needs its place in the targets ahead of every place outside: once one
        // outside comes close, more tiers cannot save it
        if strict > 0 && best_out > 0 && best_out + strict > best_in {
            break;
        }
        if ti + 1 == tiers.len() {
            // no place at all, outside or inside: every minimizer of both mates is over the copy
            // limit (a young L1); one more tier with all minimizers of the index
            if *G_BLIND > *tiers.last().unwrap() && !blind_done && best_out == 0 && l1.is_empty() && l2.is_empty() {
                blind_done = true;
                G_BLIND_N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                tiers.push(*G_BLIND);
                ti += 1;
                continue;
            }
            break;
        }
        if best_out > best_in + *G_MARGIN && (n_in > 0 || !*G_SEEN_IN || best_out > best_in + *G_EARLY) {
            break;
        }
        ti += 1;
        }
        if strict > 0 {
            return if best_out > 0 && best_in >= best_out + strict { Elsewhere::Here { tied: false, lead: 0 } } else { Elsewhere::Gone };
        }
        if best_out > best_in + *G_MARGIN || (*G_TIE_K > 0 && best_out == best_in && ties_out.len() >= *G_TIE_K) {
            return alone(&out_seen);
        }
        let tied = *G_CAP >= 0 && best_out > 0 && best_out + *G_CAP >= best_in;
        // close call (tie or inside the margin): the base qualities decide; sequencing errors sit
        // on low qualities, differences between copies on any
        if *G_QUAL >= 0 && best_out > 0 && best_out >= best_in && out_pair.0.or(out_pair.1).is_some() {
            let (qi, qo) = (qual_score(in_pair.0, in_pair.1), qual_score(out_pair.0, out_pair.1));
            if *G_DEBUG {
                eprintln!("gq\t{}\t{best_in}\t{best_out}\t{qi}\t{qo}", x.name);
            }
            return if qo > qi + *G_QUAL { alone(&out_seen) } else { Elsewhere::Here { tied, lead: 0 } };
        }
        // lead of the pair's own place over the best place seen outside the targets (0 = none seen)
        // a proper pair there beats two mates that do not form one here by the bonus of pair_hits
        let apart = match (pa, pb) {
            (Some(a), Some(b)) => a.0 == b.0 || (a.1 - b.1).abs() > INS,
            _ => true,
        };
        if apart && out_pair.0.is_some() && out_pair.1.is_some() {
            best_out += BONUS;
        }
        Elsewhere::Here { tied, lead: if best_out > 0 { s_panel - best_out } else { i32::MAX } }
    }
}

/// lead of a read's place (diagonals of its two ends on `r`, score `own`) over the best other one close
/// by, with both ends more than SHIFT_MIN bases off: in a tandem repeat a read often fits as well some
/// copies further. None: no other place
fn shift_lead(q: &[u8], r: &[u8], (ds, de): (i64, i64), own: i32, sc: &aln::Score) -> Option<i32> {
    const W: usize = 12;
    const NONE: u8 = u8::MAX;
    let lo = (ds.min(de) - SHIFT_REACH).max(0) as usize;
    let hi = ((ds.max(de) + q.len() as i64 + SHIFT_REACH) as usize).min(r.len());
    if q.len() > NONE as usize || hi <= lo + W {
        return None;
    }
    // places of the read's 12-mers, by their last 6 bases first
    let code = |b: u8| enc(b).unwrap_or(0) as usize;
    let mask = (1usize << (2 * W)) - 1;
    let mut head = [NONE; 4096];
    let mut next = [NONE; 256];
    let mut kq = [0u32; 256];
    let mut k = 0usize;
    for (i, &b) in q.iter().enumerate() {
        k = (k << 2 | code(b)) & mask;
        if i + 1 >= W {
            let j = i + 1 - W;
            kq[j] = k as u32;
            next[j] = head[k & 4095];
            head[k & 4095] = j as u8;
        }
    }
    // 12-mers in common per diagonal
    let base = lo as i64 - q.len() as i64;
    let mut n = vec![0u16; hi - lo + q.len() + 1];
    k = 0;
    for (i, &b) in r[lo..hi].iter().enumerate() {
        k = (k << 2 | code(b)) & mask;
        if i + 1 >= W {
            let mut j = head[k & 4095];
            while j != NONE {
                if kq[j as usize] == k as u32 {
                    n[((lo + i + 1 - W) as i64 - j as i64 - base) as usize] += 1;
                }
                j = next[j as usize];
            }
        }
    }
    let mut c: Vec<(u16, i64)> = n.iter().enumerate().filter(|x| *x.1 as usize >= *SHIFT_K).map(|(i, &m)| (m, i as i64 + base)).filter(|x| (x.1 - ds).abs() > SHIFT_MIN && (x.1 - de).abs() > SHIFT_MIN).collect();
    c.sort_unstable_by_key(|x| (std::cmp::Reverse(x.0), x.1));
    let score = |d: i64| {
        let a = (d - 16).max(0) as usize;
        let b = ((d + q.len() as i64 + 16).max(0) as usize).min(r.len());
        if a < b { crate::genome::band_score(q, &r[a..b], d - a as i64, 8, sc) } else { 0 }
    };
    let mut seen: Vec<i64> = vec![];
    let mut alt = 0;
    for (_, d) in c {
        if seen.len() == 6 {
            break;
        }
        if seen.iter().all(|s| (s - d).abs() > 4) {
            seen.push(d);
            alt = alt.max(score(d));
        }
    }
    if alt == 0 {
        return None;
    }
    Some(score(ds).max(score(de)).max(own) - alt)
}

/// counts of one alignment run
#[derive(Clone, Copy, Debug, Default)]
pub struct Counts {
    pub pairs: u64,
    /// pairs with a genome-unique 31-mer of the targets in at least one mate
    pub screened: u64,
    /// pairs with at least one record
    pub aligned: u64,
}

/// finished batches go back to the FASTQ reader
static FQ_REUSE: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_FQ_REUSE", "").map_or(true, |v| v != "0"));

/// mates with a place in the records of one pair
fn placed(r: &[Rec]) -> usize {
    let has = |m: u16| r.iter().any(|z| z.flag & 4 == 0 && z.flag & 0x900 == 0 && z.flag & m != 0);
    has(0x40) as usize + has(0x80) as usize
}

static UNIQ_OCC: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_UNIQ_OCC", "").ok().and_then(|v| v.parse().ok()).unwrap_or(5000));
/// pairs with k-mers of the targets alone aligned again without the anchor limit (statistics)
pub static UNIQ_RETRIES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Align all pairs of R1/R2 (batches read in a thread, screened and aligned in parallel); returns
/// the records in input order of the pairs, and the counts. `progress` sees the pairs read so far.
pub fn align_fastq(panel: &Panel, r1: &str, r2: &str, mut progress: impl FnMut(u64)) -> io::Result<(Vec<Rec>, Counts)> {
    if !crate::switch("PJALIGN_DP_SMALL", "").is_ok_and(|v| v == "1") {
        aln::DP_SMALL_ON.store(false, std::sync::atomic::Ordering::Relaxed);
    }
    let (tx, rx) = std::sync::mpsc::sync_channel::<(Vec<Fq>, Vec<Fq>)>(4);
    // batches whose pairs are done come back to the reader, which fills their records again
    let (back_tx, back_rx) = std::sync::mpsc::sync_channel::<(Vec<Fq>, Vec<Fq>)>(16);
    let (p1, p2) = (r1.to_string(), r2.to_string());
    let reader = std::thread::spawn(move || -> io::Result<u64> {
        let mut src = crate::fastq::PairedFq::new(&p1, &p2);
        loop {
            let (mut b1, mut b2) = if *FQ_REUSE { back_rx.try_recv().unwrap_or_default() } else { Default::default() };
            src.batch_into(200_000, &mut b1, &mut b2)?;
            if b1.is_empty() {
                break;
            }
            if tx.send((b1, b2)).is_err() {
                break;
            }
        }
        Ok(src.pairs())
    });
    let mut recs: Vec<Rec> = vec![];
    let mut c = Counts::default();
    for (b1, b2) in rx {
        c.pairs += b1.len() as u64;
        let got: Vec<Option<Vec<Rec>>> = b1
            .par_iter()
            .zip(b2.par_iter())
            .map(|(x, y)| {
                let st = aln::PairState::enter();
                let strict = G_STRICT.replace(0);
                let r = match self_screen(panel, x, y) {
                0 => None,
                1 => {
                    let mut r = panel.align_pair(x, y);
                    // the pair has k-mers that only the targets have, yet a mate finds no place: in a
                    // tandem repeat every k-mer can lie over the anchor limit; once more without it
                    if *UNIQ_OCC > 0 && placed(&r) < 2 && aln::OCC_DROPPED.get() {
                        UNIQ_RETRIES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        aln::OCC_OVERRIDE.set(*UNIQ_OCC);
                        let again = panel.align_pair(x, y);
                        aln::OCC_OVERRIDE.set(0);
                        if placed(&again) > placed(&r) {
                            r = again;
                        }
                    }
                    Some(r)
                }
                v => {
                    // a pair without unique k-mers ends with MAPQ 0: a cheap placement is enough
                    aln::OCC_CAP.set(if v == 3 { *ALIGN_OCC2 } else { *ALIGN_OCC });
                    aln::ALIGN_CAP.set(if v == 3 { 1 } else if v == 4 { *ALIGN_LO_CHAINS } else { *ALIGN_CHAINS });
                    aln::CAP_TARGETS.set(panel.n_targets);
                    let mut r = panel.align_pair(x, y);
                    // nothing in the targets: the anchor limit can hide a target copy of a repeat with
                    // many decoy copies (an L1 in the MHC); a pair (nearly) wholly made of target 31-mers
                    // is aligned once more with a high limit, and a strict whole-genome check judges it
                    if r.is_empty() && *EMPTY_OCC > 0 && crate::genome::G.get().is_some() && panel.target_kmers(&x.seq).min(panel.target_kmers(&y.seq)) >= *EMPTY_T
                        && (!*EMPTY_U61 || panel.unique61_known(&x.seq) || panel.unique61_known(&y.seq))
                    {
                        EMPTY_RETRIES.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if *FB_DEBUG {
                            eprintln!("fb-retry {}", x.name);
                        }
                        aln::OCC_CAP.set(0);
                        aln::OCC_OVERRIDE.set(*EMPTY_OCC);
                        if *EMPTY_CHAINS > 0 {
                            aln::ALIGN_CAP.set(*EMPTY_CHAINS);
                        }
                        G_STRICT.set(*EMPTY_MARGIN);
                        if *EMPTY_ONLY {
                            aln::ONLY_SEQS.set(panel.n_targets);
                        }
                        let tr = std::time::Instant::now();
                        r = panel.align_pair(x, y);
                        crate::genome::prof_add(6, tr);
                        aln::ONLY_SEQS.set(0);
                        G_STRICT.set(0);
                        aln::OCC_OVERRIDE.set(0);
                    }
                    aln::OCC_CAP.set(0);
                    aln::ALIGN_CAP.set(0);
                    if r.is_empty() && *FB_DEBUG {
                        eprintln!("fb-empty {} {} {}", x.name, String::from_utf8_lossy(&x.seq), String::from_utf8_lossy(&y.seq));
                    }
                    Some(r)
                }
                };
                st.leave();
                G_STRICT.set(strict);
                r
            })
            .collect();
        for g in got.into_iter().flatten() {
            c.screened += 1;
            if !g.is_empty() {
                c.aligned += 1;
                recs.extend(g);
            }
        }
        progress(c.pairs);
        if *FQ_REUSE {
            let _ = back_tx.try_send((b1, b2));
        }
    }
    drop(back_tx);
    reader.join().map_err(|_| io::Error::other("FASTQ reader failed"))??;
    Ok((recs, c))
}

fn self_screen(panel: &Panel, x: &Fq, y: &Fq) -> u8 {
    let (ux, tx) = panel.screen_read(&x.seq);
    if ux {
        return 1;
    }
    let (uy, ty) = panel.screen_read(&y.seq);
    if uy {
        return 1;
    }
    if panel.pbits.is_empty() {
        return 0;
    }
    if (tx >= *U61_T && panel.unique61_known(&x.seq)) || (ty >= *U61_T && panel.unique61_known(&y.seq)) {
        return 1;
    }
    // a pair whose mates both lie (nearly) wholly in the targets is aligned even without unique
    // k-mers, as minimap2 aligns every read; it keeps a low MAPQ through the pair rule
    // a strong mate (nearly all its 31-mers in the targets, ALIGN_STRONG) carries a weak one down to
    // ALIGN_WEAK target 31-mers: a mate with many differences (a variant-rich HLA allele)
    // or both mates together (ALIGN_SUM, each at least ALIGN_SUM_MIN): two mates of a paralog-rich stretch
    // with variants each fall short alone
    let pass = |a: u32, b: u32| {
        (a.max(b) >= *ALIGN_T && a.min(b) >= *ALIGN_T2)
            || (*ALIGN_STRONG > 0 && a.max(b) >= *ALIGN_STRONG && a.min(b) >= *ALIGN_WEAK)
            || (*ALIGN_SUM > 0 && a + b >= *ALIGN_SUM && a.min(b) >= *ALIGN_SUM_MIN)
    };
    // a lower sum (ALIGN_SUM_LO) lets in mates with a few sequencing errors in a repeat-rich stretch,
    // where each error costs up to 31 target 31-mers; they are aligned with one chain (code 4)
    let lo = |a: u32, b: u32| *ALIGN_SUM_LO > 0 && a + b >= *ALIGN_SUM_LO && a.min(b) >= *ALIGN_SUM_MIN;
    if *ALIGN_T == 0 || !(pass(tx, ty) || lo(tx, ty)) {
        if *FB_DEBUG {
            eprintln!("fb0 {} {tx} {ty}", x.name);
        }
        return 0;
    }
    // distinct k-mers only: a tandem repeat (poly-A, satellite) repeats one target 31-mer many times
    // and a read nearer to a decoy than to the targets comes from that copy outside
    let ((ax, bx), (ay, by)) = (panel.target_decoy_kmers(&x.seq), panel.target_decoy_kmers(&y.seq));
    if *FB_DEBUG {
        eprintln!("fbc {} {ax} {bx} {ay} {by}", x.name);
    }
    let ok = |t: u32, d: u32| !*ALIGN_DECOY || d <= t + *ALIGN_DM;
    let full = pass(ax, ay);
    if !full && !lo(ax, ay) {
        return 0;
    }
    if ok(ax, bx) && ok(ay, by) {
        if !full && !(bx <= ax + *ALIGN_LO_DM && by <= ay + *ALIGN_LO_DM) {
            return 0;
        }
        return if full { 2 } else { 4 };
    }
    if !full {
        return 0;
    }
    // nearer to a decoy: still placed, but with a single target chain (ALIGN_DM2 more decoy 31-mers)
    let near = |t: u32, d: u32| d <= t + *ALIGN_DM2;
    if *ALIGN_DM2 > *ALIGN_DM && near(ax, bx) && near(ay, by) { 3 } else { 0 }
}
thread_local! {
    /// a pair aligned only on the second try (EMPTY_OCC) stays only when the whole-genome check, with
    /// one more tier of the copy limit (EMPTY_GOCC), finds places outside and its place in the
    /// targets beats them all by this many points
    static G_STRICT: std::cell::Cell<i32> = const { std::cell::Cell::new(0) };
}
static EMPTY_SMIN: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_EMPTY_SMIN", "").ok().and_then(|v| v.parse().ok()).unwrap_or(40));
static EMPTY_U61: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_EMPTY_U61", "").is_ok_and(|v| v != "0"));
static EMPTY_ONLY: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_EMPTY_ONLY", "").map_or(true, |v| v != "0"));
static CANDS_TRIM: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_CANDS_TRIM", "").map_or(true, |v| v != "0"));
static EMPTY_CANDS: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_EMPTY_CANDS", "").ok().and_then(|v| v.parse().ok()).unwrap_or(16));
static EMPTY_MARGIN: std::sync::LazyLock<i32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_EMPTY_MARGIN", "").ok().and_then(|v| v.parse().ok()).unwrap_or(10));
static EMPTY_GOCC: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_EMPTY_GOCC", "").ok().and_then(|v| v.parse().ok()).unwrap_or(100000));
static EMPTY_OCC: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_EMPTY_OCC", "").ok().and_then(|v| v.parse().ok()).unwrap_or(150));
static EMPTY_T: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_EMPTY_T", "").ok().and_then(|v| v.parse().ok()).unwrap_or(80));
static EMPTY_CHAINS: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_EMPTY_CHAINS", "").ok().and_then(|v| v.parse().ok()).unwrap_or(2));
pub static EMPTY_RETRIES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static ALIGN_SUM: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_SUM", "").ok().and_then(|v| v.parse().ok()).unwrap_or(130));
static ALIGN_SUM_LO: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_SUM_LO", "").ok().and_then(|v| v.parse().ok()).unwrap_or(110));
static ALIGN_LO_CHAINS: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_LO_CHAINS", "").ok().and_then(|v| v.parse().ok()).unwrap_or(1));
static ALIGN_LO_DM: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_LO_DM", "").ok().and_then(|v| v.parse().ok()).unwrap_or(0));
static ALIGN_SUM_MIN: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_SUM_MIN", "").ok().and_then(|v| v.parse().ok()).unwrap_or(25));
static ALIGN_DM2: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_DM2", "").ok().and_then(|v| v.parse().ok()).unwrap_or(60));
static ALIGN_T2: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_T2", "").ok().and_then(|v| v.parse().ok()).unwrap_or(*ALIGN_T));
static ALIGN_OCC: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_OCC", "").ok().and_then(|v| v.parse().ok()).unwrap_or(50));
static ALIGN_DECOY: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_DECOY", "").map_or(true, |v| v != "0"));
static ALIGN_DM: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_DM", "").ok().and_then(|v| v.parse().ok()).unwrap_or(25));
static FB_DEBUG: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("PJALIGN_FB_DEBUG").is_ok());
static ALIGN_CHAINS: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_CHAINS", "").ok().and_then(|v| v.parse().ok()).unwrap_or(3));
static ALIGN_STRONG: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_STRONG", "").ok().and_then(|v| v.parse().ok()).unwrap_or(115));
static ALIGN_WEAK: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_WEAK", "").ok().and_then(|v| v.parse().ok()).unwrap_or(40));
static SCREEN_SKIP: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_SCREEN_SKIP", "").ok().and_then(|v| v.parse().ok()).unwrap_or(16));
static SCREEN_PREFETCH: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_SCREEN_PREFETCH", "").map_or(true, |v| v != "0"));
thread_local! {
    static SCREEN_BUF: std::cell::RefCell<Vec<u64>> = const { std::cell::RefCell::new(Vec::new()) };
    static U61_BUF: std::cell::RefCell<Vec<u64>> = const { std::cell::RefCell::new(Vec::new()) };
}
#[inline]
fn prefetch_word(v: &[u64], i: usize) {
    #[cfg(target_arch = "x86_64")]
    unsafe {
        use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
        _mm_prefetch(v.as_ptr().add(i) as *const i8, _MM_HINT_T0);
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = (v, i);
}
static ALIGN_OCC2: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_OCC2", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20));
static ALIGN_T: std::sync::LazyLock<u32> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_ALIGN_T", "").ok().and_then(|v| v.parse().ok()).unwrap_or(60));

#[cfg(test)]
mod variant_tests {
    use super::*;

    #[test]
    fn variant_kmers_keep_only_what_belongs_to_the_targets_and_is_new() {
        let mut x = 7u64;
        let mut dna = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 33) as usize & 3]
                })
                .collect()
        };
        let (target, other, foreign) = (dna(6000), dna(4000), dna(200_000));
        let dir = std::env::temp_dir().join(format!("pjalign-var-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = |n: &str| dir.join(n).to_str().unwrap().to_string();
        let text = |b: &[u8]| String::from_utf8(b.to_vec()).unwrap();
        // the allele: one base changed at 2500, a stretch of 100 bases of another chromosome at 4500;
        // before it 200 kb that do not belong to the target
        let mut allele = target.clone();
        allele[2500] = if allele[2500] == b'A' { b'C' } else { b'A' };
        allele[4500..4600].copy_from_slice(&other[1000..1100]);
        std::fs::write(path("ref.fa"), format!(">c1\n{}\n>c2\n{}\n", text(&target), text(&other))).unwrap();
        std::fs::write(path("var.fa"), format!(">a\n{}{}\n", text(&foreign), text(&allele))).unwrap();
        let tg = vec![Target { name: "t".into(), seq: target.clone(), chrom: "c1".into(), start: 0 }];
        let mut unique = AHashSet::new();
        kmers(&target, |k| {
            unique.insert(k);
        });
        for _ in 0..2 {
            // the second time from the cache
            let (seqs, new) = variant_kmers(&path("ref.fa"), &path("var.fa"), &tg, &unique, "k").unwrap();
            assert_eq!(seqs, vec![allele.clone()]);
            // 31 over the changed base, 30 over each edge of the foreign stretch (its inside is in the reference)
            assert!((89..=91).contains(&new.len()), "{}", new.len());
            kmers(&allele[2470..2531], |k| assert!(new.contains(&k)));
            kmers(&other, |k| assert!(!new.contains(&k)));
            kmers(&target, |k| assert!(!new.contains(&k)));
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn shifted_place_in_a_tandem_repeat() {
        let mut x = 7u64;
        let mut rnd = |n: usize| -> Vec<u8> {
            (0..n).map(|_| { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); b"ACGT"[(x >> 40) as usize & 3] }).collect()
        };
        let (left, unit, right) = (rnd(400), rnd(31), rnd(400));
        let r = [left, unit.repeat(12), right].concat();
        let sc = aln::Opts::sr().sc;
        let lead = |a: usize| shift_lead(&r[a..a + 150], &r, (a as i64, a as i64), 0, &sc);
        // unique sequence, wholly inside the repeat, and 60 bases of the left side as an anchor
        assert_eq!(lead(100), None);
        assert_eq!(lead(480), Some(0));
        assert!(lead(340).is_some_and(|x| x >= 100), "{:?}", lead(340));
    }
}
