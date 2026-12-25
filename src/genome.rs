//! Whole-genome minimizer index: where else in the genome does a read pair fit?
//!
//! The panel (targets + decoys) only knows the copies of the target sequences that the decoy scan
//! found. A read from a copy outside the panel that no decoy covers (an Alu, an L1, a diverged
//! segmental duplication) still finds its best place in the targets. The genome index answers, for
//! the few pairs whose panel placement is unsure, whether the pair fits a place outside the targets
//! better than its place in them.
//!
//! - Index: canonical 19-mer minimizers (window PJALIGN_GENOME_W, default 15) of the whole reference,
//!   minimizers seen more than PJALIGN_GENOME_COPIES (20,000) times left out, positions bucketed by hash; the reference
//!   itself 2-bit packed. Built once and cached next to the reference (`REF.pjalign-genome.w15c20000`),
//!   then mapped from disk.
//! - Query: anchors of each mate, grouped by diagonal into places; pairs of places of the two mates
//!   (opposite strands, same contig, within an insert) and places of one mate with its partner found
//!   by local alignment next to it; each mate aligned at a place with a banded local alignment.
use rayon::prelude::*;
use std::io::{self, BufRead, BufReader, Write};

use crate::aln;

pub const K: usize = 19;
/// minimizers seen more often than this in the genome are not kept (repeat copies: Alu has ~10^6)
static MAX_COPIES_V: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_GENOME_COPIES", "").ok().and_then(|v| v.parse().ok()).unwrap_or(20000));
/// hash buckets: 2^B
const B: u32 = 27;
const MAGIC: u64 = 0x314E_4547_4A50; // "PJGEN1"

static GW: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_GENOME_W", "").ok().and_then(|v| v.parse().ok()).unwrap_or(15).clamp(1, 64));

static DBG2: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("PJALIGN_G_DEBUG2").is_ok());

/// counters: [score_at calls, ns], [rescue calls, ns], [anchors+places ns, calls]
pub static PROF: [std::sync::atomic::AtomicU64; 10] = [const { std::sync::atomic::AtomicU64::new(0) }; 10];
pub fn prof_add(i: usize, t: std::time::Instant) {
    PROF[i].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    PROF[i + 1].fetch_add(t.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
}
pub fn prof() -> String {
    let g = |i: usize| PROF[i].load(std::sync::atomic::Ordering::Relaxed);
    format!("score_at {} ({:.1} s), rescue {} ({:.1} s), places {} ({:.1} s), second tries {} ({:.1} s), their checks {} ({:.1} s)", g(0), g(1) as f64 / 1e9, g(2), g(3) as f64 / 1e9, g(4), g(5) as f64 / 1e9, g(6), g(7) as f64 / 1e9, g(8), g(9) as f64 / 1e9)
}

pub struct Genome {
    pub names: Vec<String>,
    pub starts: Vec<u64>,
    pub lens: Vec<u64>,
    seq: &'static [u64],
    bk: &'static [u32],
    pos: &'static [u32],
    chk: &'static [u16],
    _keep: Option<Vec<u64>>,
}

#[inline]
fn code(c: u8) -> u8 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

#[inline]
fn hash64(mut x: u64) -> u64 {
    x = (!x).wrapping_add(x << 21);
    x ^= x >> 24;
    x = x.wrapping_add(x << 3).wrapping_add(x << 8);
    x ^= x >> 14;
    x = x.wrapping_add(x << 2).wrapping_add(x << 4);
    x ^= x >> 28;
    x.wrapping_add(x << 31)
}

/// canonical k-mer hashes of s from k-mer start `from` to `to` (exclusive): (hash, strand) with
/// strand true when the canonical k-mer is the reverse complement; u64::MAX for k-mers with N
fn khashes(s: &[u8], out: &mut Vec<(u64, bool)>) {
    out.clear();
    if s.len() < K {
        return;
    }
    let mask = (1u64 << (2 * K)) - 1;
    let shift = 2 * (K as u64 - 1);
    let (mut f, mut r, mut l) = (0u64, 0u64, 0usize);
    for (i, &c) in s.iter().enumerate() {
        let x = code(c);
        if x > 3 {
            l = 0;
        } else {
            f = ((f << 2) | x as u64) & mask;
            r = (r >> 2) | ((3 - x as u64) << shift);
            l += 1;
        }
        if i + 1 >= K {
            if l >= K {
                let (c, st) = if f < r { (f, false) } else { (r, true) };
                out.push((hash64(c), st));
            } else {
                out.push((u64::MAX, false));
            }
        }
    }
}

/// minimizers of the k-mer hashes: for every window of w consecutive k-mers starting in [a, b) the
/// smallest (leftmost on ties), each position once: (hash, k-mer index, strand)
fn minimizers(h: &[(u64, bool)], w: usize, a: usize, b: usize, mut f: impl FnMut(u64, usize, bool)) {
    if h.len() < w {
        return;
    }
    let last = h.len() - w; // last window start
    let b = b.min(last + 1);
    if a >= b {
        return;
    }
    let mut dq: std::collections::VecDeque<usize> = std::collections::VecDeque::with_capacity(w + 1);
    let mut prev = usize::MAX;
    for i in a..b + w - 1 {
        while let Some(&j) = dq.back() {
            if h[j].0 > h[i].0 {
                dq.pop_back();
            } else {
                break;
            }
        }
        dq.push_back(i);
        if i + 1 >= a + w {
            let st = i + 1 - w;
            while let Some(&j) = dq.front() {
                if j < st {
                    dq.pop_front();
                } else {
                    break;
                }
            }
            let m = *dq.front().unwrap();
            if m != prev && h[m].0 != u64::MAX {
                f(h[m].0, m, h[m].1);
                prev = m;
            }
        }
    }
}

static GENOME_PASSES: std::sync::LazyLock<usize> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_GENOME_PASSES", "").ok().and_then(|v| v.parse().ok()).unwrap_or(4));

fn map_file(path: &str) -> io::Result<(&'static [u64], Option<Vec<u64>>)> {
    let f = std::fs::File::open(path)?;
    let len = f.metadata()?.len() as usize;
    #[cfg(unix)]
    {
        use std::os::fd::AsRawFd;
        let p = unsafe { libc::mmap(std::ptr::null_mut(), len, libc::PROT_READ, libc::MAP_SHARED, f.as_raw_fd(), 0) };
        if p != libc::MAP_FAILED {
            return Ok((unsafe { std::slice::from_raw_parts(p as *const u64, len / 8) }, None));
        }
    }
    let mut v = vec![0u64; len / 8];
    use std::io::Read;
    let mut f = f;
    f.read_exact(unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u8, len / 8 * 8) })?;
    let s: &'static [u64] = unsafe { std::slice::from_raw_parts(v.as_ptr(), v.len()) };
    Ok((s, Some(v)))
}

fn words_of<T>(n: usize) -> usize {
    (n * std::mem::size_of::<T>()).div_ceil(8)
}

impl Genome {
    /// the index of `reference`, from its cache or built once (minutes, ~7 GB while building)
    pub fn load(reference: &str) -> io::Result<Genome> {
        let path = format!("{reference}.pjalign-genome.w{}c{}", *GW, *MAX_COPIES_V);
        if std::fs::metadata(&path).is_err() {
            eprintln!("pjalign: whole-genome index (once; cached in {path})");
            Self::build(reference, &path)?;
        }
        let (w, keep) = map_file(&path)?;
        let bad = || io::Error::new(io::ErrorKind::InvalidData, format!("{path}: not a pjalign genome index (delete it to rebuild)"));
        if w.len() < 8 || w[0] != MAGIC || w[1] != K as u64 || w[2] != *GW as u64 || w[3] != B as u64 || w[4] != *MAX_COPIES_V as u64 {
            return Err(bad());
        }
        let (nc, nseq, n) = (w[5] as usize, w[6] as usize, w[7] as usize);
        let mut o = 8;
        let nlen = w[o] as usize;
        o += 1;
        let nb: &[u8] = unsafe { std::slice::from_raw_parts(w[o..].as_ptr() as *const u8, nlen) };
        o += nlen.div_ceil(8);
        let names: Vec<String> = String::from_utf8_lossy(nb).split('\n').take(nc).map(|s| s.to_string()).collect();
        let lens: Vec<u64> = w[o..o + nc].to_vec();
        o += nc;
        let mut starts = Vec::with_capacity(nc);
        let mut acc = 0u64;
        for &l in &lens {
            starts.push(acc);
            acc += l;
        }
        let seq = &w[o..o + nseq];
        o += nseq;
        let nbk = (1usize << B) + 1;
        let bk: &'static [u32] = unsafe { std::slice::from_raw_parts(w[o..].as_ptr() as *const u32, nbk) };
        o += words_of::<u32>(nbk);
        let pos: &'static [u32] = unsafe { std::slice::from_raw_parts(w[o..].as_ptr() as *const u32, n) };
        o += words_of::<u32>(n);
        let chk: &'static [u16] = unsafe { std::slice::from_raw_parts(w[o..].as_ptr() as *const u16, n) };
        o += words_of::<u16>(n);
        if o > w.len() || names.len() != nc {
            return Err(bad());
        }
        Ok(Genome { names, starts, lens, seq, bk, pos, chk, _keep: keep })
    }

    fn build(reference: &str, path: &str) -> io::Result<()> {
        use std::io::{Seek, SeekFrom};
        let t0 = std::time::Instant::now();
        let w = *GW;
        // built in PJALIGN_GENOME_PASSES passes over parts of the buckets (the minimizers in one pass
        // take 7 GB / passes): a computer with 16 GB holds one part at a time; the reference is read
        // once per pass, the 2-bit genome only in the first
        let passes = (*GENOME_PASSES).clamp(1, 64);
        let nbuck = 1usize << B;
        let mut names: Vec<String> = vec![];
        let mut lens: Vec<u64> = vec![];
        let mut seq: Vec<u64> = vec![];
        let tmp = format!("{path}.tmp");
        let tmp_chk = format!("{path}.chk.tmp");
        let mut f = io::BufWriter::with_capacity(1 << 24, std::fs::File::create(&tmp)?);
        let mut fc = io::BufWriter::with_capacity(1 << 24, std::fs::File::create(&tmp_chk)?);
        let wu = |f: &mut io::BufWriter<std::fs::File>, x: u64| f.write_all(&x.to_le_bytes());
        let pad = |f: &mut io::BufWriter<std::fs::File>, bytes: usize| f.write_all(&vec![0u8; bytes.div_ceil(8) * 8 - bytes]);
        let nbk = nbuck + 1;
        let mut bk = vec![0u32; nbk];
        let (mut n, mut total) = (0usize, 0u64);
        let (mut t_scan, mut t_sort) = (0f64, 0f64);
        let mut bk_at = 0u64;
        for pass in 0..passes {
            let (lo, hi) = ((nbuck * pass / passes) as u64, (nbuck * (pass + 1) / passes) as u64);
            let first = pass == 0;
            let tp = std::time::Instant::now();
            let mut ents: Vec<(u64, u64)> = Vec::with_capacity(450_000_000 / passes + 1_000_000);
            let mut base = 0u64;
            let mut contig: Vec<u8> = vec![];
            let mut name: Option<String> = None;
            let mut flush = |name: &str, contig: &mut Vec<u8>, ents: &mut Vec<(u64, u64)>, base: &mut u64| {
                if first {
                    // 2-bit sequence, appended at base (N as A: no minimizer covers it)
                    for (i, &c) in contig.iter().enumerate() {
                        let g = *base + i as u64;
                        let wi = (g >> 5) as usize;
                        if wi >= seq.len() {
                            seq.push(0);
                        }
                        let x = code(c);
                        if x < 4 {
                            seq[wi] |= (x as u64) << ((g & 31) * 2);
                        }
                    }
                    names.push(name.to_string());
                    lens.push(contig.len() as u64);
                }
                const P: usize = 1 << 20;
                let nk = contig.len().saturating_sub(K - 1);
                let b0 = *base;
                let parts: Vec<Vec<(u64, u64)>> = (0..nk.div_ceil(P))
                    .into_par_iter()
                    .map(|pi| {
                        let a = pi * P;
                        let b = ((pi + 1) * P).min(nk);
                        // k-mers a .. b + w - 1 (windows starting in [a, b))
                        let ke = (b + w - 1).min(nk);
                        let mut h = vec![];
                        khashes(&contig[a..ke + K - 1], &mut h);
                        let mut v = vec![];
                        minimizers(&h, w.min(h.len().max(1)), 0, b - a, |x, i, st| {
                            let bu = x >> (64 - B);
                            if bu >= lo && bu < hi {
                                v.push((x, ((b0 + (a + i) as u64) << 1) | st as u64));
                            }
                        });
                        v
                    })
                    .collect();
                for p in parts {
                    ents.extend(p);
                }
                *base += contig.len() as u64;
                contig.clear();
            };
            for line in BufReader::with_capacity(1 << 22, std::fs::File::open(reference)?).lines() {
                let line = line?;
                if let Some(h) = line.strip_prefix('>') {
                    if let Some(nm) = name.take() {
                        flush(&nm, &mut contig, &mut ents, &mut base);
                    }
                    name = Some(h.split_whitespace().next().unwrap_or("").to_string());
                } else {
                    contig.extend(line.trim_end().as_bytes());
                }
            }
            if let Some(nm) = name.take() {
                flush(&nm, &mut contig, &mut ents, &mut base);
            }
            total = base;
            if total >= 1 << 32 {
                let _ = std::fs::remove_file(&tmp);
                let _ = std::fs::remove_file(&tmp_chk);
                return Err(io::Error::new(io::ErrorKind::InvalidData, "genome index: reference over 4 Gb"));
            }
            t_scan += tp.elapsed().as_secs_f64();
            let ts = std::time::Instant::now();
            ents.par_sort_unstable();
            ents.dedup();
            // minimizers with too many copies out (all copies of a minimizer lie in one pass)
            let mut keep: Vec<bool> = vec![true; ents.len()];
            {
                let mut i = 0;
                while i < ents.len() {
                    let mut j = i + 1;
                    while j < ents.len() && ents[j].0 == ents[i].0 {
                        j += 1;
                    }
                    if j - i > *MAX_COPIES_V {
                        keep[i..j].iter_mut().for_each(|x| *x = false);
                    }
                    i = j;
                }
            }
            let mut m = 0usize;
            for i in 0..ents.len() {
                if keep[i] {
                    ents[m] = ents[i];
                    m += 1;
                }
            }
            ents.truncate(m);
            drop(keep);
            t_sort += ts.elapsed().as_secs_f64();
            if first {
                // header (count of minimizers patched at the end), names, lengths, genome, buckets (patched)
                for x in [MAGIC, K as u64, w as u64, B as u64, *MAX_COPIES_V as u64, names.len() as u64, seq.len() as u64, 0u64] {
                    wu(&mut f, x)?;
                }
                let nb = names.join("\n");
                wu(&mut f, nb.len() as u64)?;
                f.write_all(nb.as_bytes())?;
                f.write_all(&vec![0u8; nb.len().div_ceil(8) * 8 - nb.len()])?;
                for &l in &lens {
                    wu(&mut f, l)?;
                }
                f.write_all(unsafe { std::slice::from_raw_parts(seq.as_ptr() as *const u8, seq.len() * 8) })?;
                seq = vec![];
                bk_at = f.stream_position()?;
                f.write_all(&vec![0u8; nbk * 4])?;
                pad(&mut f, nbk * 4)?;
            }
            for e in &ents {
                bk[(e.0 >> (64 - B)) as usize + 1] += 1;
                f.write_all(&((e.1 >> 1) as u32).to_le_bytes())?;
                let c = ((e.0 >> (64 - B - 15)) & 0x7fff) as u16 | ((e.1 as u16 & 1) << 15);
                fc.write_all(&c.to_le_bytes())?;
            }
            n += ents.len();
            if passes > 1 {
                eprintln!("pjalign: genome index part {}/{passes}", pass + 1);
            }
        }
        pad(&mut f, n * 4)?;
        fc.flush()?;
        drop(fc);
        io::copy(&mut std::fs::File::open(&tmp_chk)?, &mut f)?;
        pad(&mut f, n * 2)?;
        for i in 1..nbk {
            bk[i] += bk[i - 1];
        }
        let mut file = f.into_inner().map_err(|e| e.into_error())?;
        file.seek(SeekFrom::Start(7 * 8))?;
        file.write_all(&(n as u64).to_le_bytes())?;
        file.seek(SeekFrom::Start(bk_at))?;
        file.write_all(unsafe { std::slice::from_raw_parts(bk.as_ptr() as *const u8, nbk * 4) })?;
        file.flush()?;
        drop(file);
        std::fs::remove_file(&tmp_chk)?;
        std::fs::rename(&tmp, path)?;
        eprintln!("pjalign: genome index {} contigs, {total} bases, {n} minimizers (scan {t_scan:.0} s, sort {t_sort:.0} s, all {:.0} s)", names.len(), t0.elapsed().as_secs_f64());
        Ok(())
    }

    pub fn contig(&self, name: &str) -> Option<usize> {
        self.names.iter().position(|n| n == name)
    }

    /// bases [a, b) of the concatenated genome as ACGT
    pub fn bases(&self, a: u64, b: u64) -> Vec<u8> {
        const L: [u8; 4] = *b"ACGT";
        (a..b).map(|g| L[((self.seq[(g >> 5) as usize] >> ((g & 31) * 2)) & 3) as usize]).collect()
    }

    /// contig of a global position
    pub fn contig_of(&self, g: u64) -> usize {
        self.starts.partition_point(|&s| s <= g) - 1
    }

    /// anchors of q: (reverse, diagonal = global position of the query's first base on the strand it
    /// aligns to, query k-mer start in that orientation); minimizers with more than max_occ copies left out
    pub fn anchors(&self, q: &[u8], max_occ: usize, out: &mut Vec<u64>) {
        out.clear();
        let mut h = vec![];
        khashes(q, &mut h);
        let qlen = q.len() as i64;
        let w = (*GW).min(h.len().max(1));
        let mut hits: Vec<(u64, usize, bool)> = vec![];
        minimizers(&h, w, 0, h.len(), |x, i, st| hits.push((x, i, st)));
        for (x, qi, qs) in hits {
            let b = (x >> (64 - B)) as usize;
            let (lo, hi) = (self.bk[b] as usize, self.bk[b + 1] as usize);
            let c = ((x >> (64 - B - 15)) & 0x7fff) as u16;
            let n = self.chk[lo..hi].iter().filter(|&&y| y & 0x7fff == c).count();
            if *DBG2 {
                eprintln!("gmin\t{qi}\t{qs}\t{n}\t{}", hi - lo);
            }
            if n == 0 || n > max_occ {
                continue;
            }
            for i in lo..hi {
                let y = self.chk[i];
                if y & 0x7fff != c {
                    continue;
                }
                let rs = y >> 15 != 0;
                let rel = rs != qs;
                let rp = self.pos[i] as i64;
                let qp = if rel { qlen - qi as i64 - K as i64 } else { qi as i64 };
                out.push(pack(rel, rp - qp, qp as u32));
            }
        }
    }
}

/// a place of one mate: strand, diagonal range, distinct anchored query positions
#[derive(Clone, Copy, Debug)]
pub struct Place {
    pub rev: bool,
    pub d: i64,
    pub n: u32,
}

const DOFF: i64 = 1 << 20;
/// an anchor as one sortable word: strand, diagonal, query position
#[inline]
fn pack(rev: bool, d: i64, qp: u32) -> u64 {
    ((rev as u64) << 63) | (((d + DOFF) as u64) << 10) | (qp as u64 & 1023)
}

/// anchors grouped into places (diagonals within 24 of each other), most anchors first
/// places in diagonal order: `places` before its final sort is in (strand, diagonal) order; the two
/// strands merged
pub fn places_by_d(a: &mut [u64]) -> (Vec<Place>, Vec<Place>) {
    let by_n = places_unsorted(a);
    let k = by_n.partition_point(|p| !p.rev);
    let (f, r) = by_n.split_at(k);
    let mut by_d = Vec::with_capacity(by_n.len());
    let (mut i, mut j) = (0, 0);
    while i < f.len() || j < r.len() {
        if j == r.len() || (i < f.len() && f[i].d <= r[j].d) {
            by_d.push(f[i]);
            i += 1;
        } else {
            by_d.push(r[j]);
            j += 1;
        }
    }
    // by count of minimizers (few values), descending, each in diagonal order: a counting sort
    let top = by_d.iter().map(|p| p.n as usize).max().unwrap_or(0);
    let mut start = vec![0usize; top + 2];
    for p in &by_d {
        start[top - p.n as usize + 1] += 1;
    }
    for i in 1..start.len() {
        start[i] += start[i - 1];
    }
    let mut by_n = vec![Place { rev: false, d: 0, n: 0 }; by_d.len()];
    for p in &by_d {
        let k = &mut start[top - p.n as usize];
        by_n[*k] = *p;
        *k += 1;
    }
    (by_n, by_d)
}

pub fn places(a: &mut [u64]) -> Vec<Place> {
    let mut out = places_unsorted(a);
    out.sort_unstable_by(|x, y| y.n.cmp(&x.n).then(x.d.cmp(&y.d)));
    out
}

/// sorts anchors by strand and diagonal (the order of the query positions within one diagonal does not
/// matter for the places): 33 bits in three passes of 11
fn sort_by_d(a: &mut [u64]) {
    if a.len() < 256 {
        a.sort_unstable();
        return;
    }
    // the strand moved down next to the diagonal, which has 32 bits
    let key = |x: u64| ((x >> 10) & 0xffff_ffff) | (x >> 63) << 32;
    if a.iter().any(|&x| (x << 1) >> 43 != 0) {
        a.sort_unstable();
        return;
    }
    let mut n = [[0u32; 2048]; 3];
    for &x in a.iter() {
        let k = key(x);
        for (p, n) in n.iter_mut().enumerate() {
            n[(k >> (11 * p)) as usize & 2047] += 1;
        }
    }
    let mut b = vec![0u64; a.len()];
    let mut pass = |from: &[u64], to: &mut [u64], p: usize| {
        let mut at = 0;
        for c in n[p].iter_mut() {
            at += std::mem::replace(c, at);
        }
        for &x in from {
            let c = &mut n[p][(key(x) >> (11 * p)) as usize & 2047];
            to[*c as usize] = x;
            *c += 1;
        }
    };
    pass(a, &mut b, 0);
    pass(&b, a, 1);
    pass(a, &mut b, 2);
    a.copy_from_slice(&b);
}

fn places_unsorted(a: &mut [u64]) -> Vec<Place> {
    sort_by_d(a);
    let rev = |x: u64| x >> 63 != 0;
    let dg = |x: u64| ((x >> 10) & ((1u64 << 53) - 1)) as i64 - DOFF;
    let mut out: Vec<Place> = vec![];
    let mut i = 0;
    let mut qs: Vec<u32> = vec![];
    while i < a.len() {
        let mut j = i + 1;
        while j < a.len() && rev(a[j]) == rev(a[i]) && dg(a[j]) - dg(a[j - 1]) <= 24 {
            j += 1;
        }
        let n = if j - i == 1 {
            1
        } else {
            qs.clear();
            qs.extend(a[i..j].iter().map(|&x| (x & 1023) as u32));
            qs.sort_unstable();
            qs.dedup();
            qs.len() as u32
        };
        out.push(Place { rev: rev(a[i]), d: dg(a[i + (j - i) / 2]), n });
        i = j;
    }
    out
}

pub static G: std::sync::OnceLock<Genome> = std::sync::OnceLock::new();

const PAD: i64 = 24;
static BAND_OLD: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| std::env::var("PJALIGN_G_BAND_OLD").is_ok());
static BAND_W: std::sync::LazyLock<i64> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_BAND", "").ok().and_then(|v| v.parse().ok()).unwrap_or(12).clamp(1, PAD));

/// best local alignment score of q against r around the diagonal j = i + off (|t| <= w), affine gaps
/// (first piece of the two-piece cost: gaps inside the band are short), score only
pub fn band_score(q: &[u8], r: &[u8], off: i64, w: i64, sc: &aln::Score) -> i32 {
    const NEG: i32 = i32::MIN / 4;
    let wd = (2 * w + 1) as usize;
    let (oe, e) = (sc.q + sc.e, sc.e);
    let mut hp = vec![0i32; wd + 1];
    let mut fp = vec![NEG; wd + 1];
    let mut hc = vec![0i32; wd + 1];
    let mut fc = vec![NEG; wd + 1];
    let m = r.len() as i64;
    let mut best = 0;
    for (i, &qi) in q.iter().enumerate() {
        let mut ev = NEG;
        let mut hl = 0i32; // H of (i, t - 1)
        for ti in 0..wd {
            let j = i as i64 + off + ti as i64 - w;
            if j < 0 || j >= m {
                hc[ti] = 0;
                fc[ti] = NEG;
                hl = 0;
                ev = NEG;
                continue;
            }
            let x = r[j as usize];
            let s = if qi == b'N' || x == b'N' { -1 } else if qi == x { sc.a } else { -sc.b };
            let dg = hp[ti] + s;
            // gap in r (consumes q): from (i - 1, t + 1)
            let f = (hp[ti + 1] - oe).max(fp[ti + 1] - e);
            // gap in q (consumes r): from (i, t - 1)
            ev = (hl - oe).max(ev - e);
            let h = dg.max(f).max(ev).max(0);
            hc[ti] = h;
            fc[ti] = f;
            hl = h;
            best = best.max(h);
        }
        hc[wd] = 0;
        fc[wd] = NEG;
        std::mem::swap(&mut hp, &mut hc);
        std::mem::swap(&mut fp, &mut fc);
    }
    best
}

/// band_score without the dynamic programming where that is exact: the ungapped local score on the
/// diagonal itself, when no gapped path (at most a*|q| - gap open) and no other diagonal of the band
/// (at most a * its matches) can reach it; None otherwise
pub fn band_score_fast(q: &[u8], r: &[u8], off: i64, w: i64, sc: &aln::Score) -> Option<i32> {
    let n = q.len() as i64;
    let m = r.len() as i64;
    let gapped = sc.a * n as i32 - (sc.q + sc.e);
    let (mut cur, mut u) = (0i32, 0i32);
    for i in 0..n {
        let j = i + off;
        if j < 0 || j >= m {
            cur = 0;
            continue;
        }
        let (qi, x) = (q[i as usize], r[j as usize]);
        let s = if qi == b'N' || x == b'N' { -1 } else if qi == x { sc.a } else { -sc.b };
        cur = (cur + s).max(0);
        u = u.max(cur);
    }
    if u < gapped {
        return None;
    }
    for t in -w..=w {
        if t == 0 {
            continue;
        }
        let lo = (-(off + t)).max(0);
        let hi = (m - off - t).min(n);
        if hi <= lo {
            continue;
        }
        let (qs, rs) = (&q[lo as usize..hi as usize], &r[(lo + off + t) as usize..(hi + off + t) as usize]);
        let mt = qs.iter().zip(rs).filter(|(a, b)| a == b && **a != b'N').count() as i32;
        if sc.a * mt > u {
            return None;
        }
    }
    Some(u)
}

/// band_score when the whole band lies inside r (no edge handling): the diagonal and vertical moves
/// of a row elementwise (vectorized), the horizontal moves in one short scan; same result
pub fn band_score_inner(q: &[u8], r: &[u8], off: i64, w: i64, sc: &aln::Score) -> i32 {
    const NEG: i16 = -16384;
    const MAXW: usize = 64;
    let wd = (2 * w + 1) as usize;
    debug_assert!(q.len() < 4000 && wd < MAXW && off - w >= 0 && q.len() as i64 - 1 + off + w < r.len() as i64);
    let (oe, e) = ((sc.q + sc.e) as i16, sc.e as i16);
    let (sa, sb) = (sc.a as i16, -sc.b as i16);
    let mut hp = [0i16; MAXW];
    let mut fp = [NEG; MAXW];
    let mut h0 = [0i16; MAXW];
    let mut fc = [NEG; MAXW];
    let mut best = 0i16;
    for (i, &qi) in q.iter().enumerate() {
        let base = (i as i64 + off - w) as usize;
        let rr = &r[base..base + wd];
        let qn = qi == b'N';
        for t in 0..wd {
            let x = rr[t];
            let s = if qn || x == b'N' { -1 } else if qi == x { sa } else { sb };
            let dg = hp[t] + s;
            let f = (hp[t + 1] - oe).max(fp[t + 1] - e);
            h0[t] = dg.max(f).max(0);
            fc[t] = f;
        }
        let mut ev = NEG;
        let mut hl = 0i16;
        for t in 0..wd {
            ev = (hl - oe).max(ev - e);
            let h = h0[t].max(ev);
            h0[t] = h;
            hl = h;
            best = best.max(h);
        }
        hp[..wd].copy_from_slice(&h0[..wd]);
        hp[wd] = 0;
        fp[..wd].copy_from_slice(&fc[..wd]);
        fp[wd] = NEG;
    }
    best as i32
}

/// places scored side by side by `band_lanes`
const LANES: usize = 16;
type Lane = [i16; LANES];

/// band_score_inner for up to LANES pairs of equally long sequences at once: q and r hold one row per
/// position, one column per pair (r without N); r is long enough for the whole band
fn band_lanes(q: &[Lane], r: &[Lane], off: usize, w: usize, sc: &aln::Score) -> Lane {
    #[cfg(target_arch = "x86_64")]
    if std::arch::is_x86_feature_detected!("avx2") {
        // SAFETY: the processor has AVX2
        return unsafe { band_lanes_avx2(q, r, off, w, sc) };
    }
    #[cfg(target_arch = "aarch64")]
    return band_lanes_neon(q, r, off, w, sc);
    #[cfg(not(target_arch = "aarch64"))]
    band_lanes_in(q, r, off, w, sc)
}

/// band_lanes_in written with NEON instructions, which every 64-bit ARM processor has: the lanes in two halves
#[cfg(target_arch = "aarch64")]
fn band_lanes_neon(q: &[Lane], r: &[Lane], off: usize, w: usize, sc: &aln::Score) -> Lane {
    use std::arch::aarch64::*;
    let wd = 2 * w + 1;
    let mut out = [0i16; LANES];
    for half in 0..2 {
        // SAFETY: NEON is part of the target; loads and stores stay inside the 16 values of a Lane
        unsafe {
            let load = |x: &Lane| vld1q_s16(x.as_ptr().add(8 * half));
            let zero = vdupq_n_s16(0);
            let neg = vdupq_n_s16(-16384);
            let (oe, e) = (vdupq_n_s16((sc.q + sc.e) as i16), vdupq_n_s16(sc.e as i16));
            let (sa, sb) = (vdupq_n_s16(sc.a as i16), vdupq_n_s16(-sc.b as i16));
            let (n, one) = (vdupq_n_s16(b'N' as i16), vdupq_n_s16(-1));
            let mut h = [zero; 64];
            let mut f = [neg; 64];
            let mut best = zero;
            for (i, qi) in q.iter().enumerate() {
                let qi = load(qi);
                let rr = &r[i + off - w..][..wd];
                let is_n = vceqq_s16(qi, n);
                let (hit, miss) = (vbslq_s16(is_n, one, sa), vbslq_s16(is_n, one, sb));
                let (mut ev, mut hl) = (neg, zero);
                for t in 0..wd {
                    let s = vbslq_s16(vceqq_s16(qi, load(&rr[t])), hit, miss);
                    let fv = vmaxq_s16(vsubq_s16(h[t + 1], oe), vsubq_s16(f[t + 1], e));
                    ev = vmaxq_s16(vsubq_s16(hl, oe), vsubq_s16(ev, e));
                    let gap = vmaxq_s16(vmaxq_s16(ev, fv), zero);
                    hl = vmaxq_s16(vaddq_s16(h[t], s), gap);
                    best = vmaxq_s16(best, hl);
                    h[t] = hl;
                    f[t] = fv;
                }
            }
            vst1q_s16(out.as_mut_ptr().add(8 * half), best);
        }
    }
    out
}

/// band_lanes_in written with AVX2 instructions (the compiler shuffles the lanes of the portable
/// version back and forth between vectors)
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn band_lanes_avx2(q: &[Lane], r: &[Lane], off: usize, w: usize, sc: &aln::Score) -> Lane {
    use std::arch::x86_64::*;
    let wd = 2 * w + 1;
    let zero = _mm256_setzero_si256();
    let neg = _mm256_set1_epi16(-16384);
    let (oe, e) = (_mm256_set1_epi16((sc.q + sc.e) as i16), _mm256_set1_epi16(sc.e as i16));
    let (sa, sb) = (_mm256_set1_epi16(sc.a as i16), _mm256_set1_epi16(-sc.b as i16));
    let (n, one) = (_mm256_set1_epi16(b'N' as i16), _mm256_set1_epi16(-1));
    // SAFETY: a Lane is 32 bytes, the load needs no alignment
    let load = |x: &Lane| unsafe { _mm256_loadu_si256(x.as_ptr().cast()) };
    let mut h = [zero; 64];
    let mut f = [neg; 64];
    let mut best = zero;
    for (i, qi) in q.iter().enumerate() {
        let qi = load(qi);
        let rr = &r[i + off - w..][..wd];
        let is_n = _mm256_cmpeq_epi16(qi, n);
        let (hit, miss) = (_mm256_blendv_epi8(sa, one, is_n), _mm256_blendv_epi8(sb, one, is_n));
        let (mut ev, mut hl) = (neg, zero);
        for t in 0..wd {
            let s = _mm256_blendv_epi8(miss, hit, _mm256_cmpeq_epi16(qi, load(&rr[t])));
            let fv = _mm256_max_epi16(_mm256_sub_epi16(h[t + 1], oe), _mm256_sub_epi16(f[t + 1], e));
            ev = _mm256_max_epi16(_mm256_sub_epi16(hl, oe), _mm256_sub_epi16(ev, e));
            let gap = _mm256_max_epi16(_mm256_max_epi16(ev, fv), zero);
            hl = _mm256_max_epi16(_mm256_add_epi16(h[t], s), gap);
            best = _mm256_max_epi16(best, hl);
            h[t] = hl;
            f[t] = fv;
        }
    }
    let mut out = [0i16; LANES];
    // SAFETY: out is 32 bytes, the store needs no alignment
    unsafe { _mm256_storeu_si256(out.as_mut_ptr().cast(), best) };
    out
}

/// one step on all lanes of the portable version: a single operation per loop, which the compiler turns into one vector
/// instruction (a loop with the whole recursion stays scalar)
#[cfg_attr(target_arch = "aarch64", allow(dead_code))]
#[inline(always)]
fn lanes(a: &Lane, b: &Lane, f: impl Fn(i16, i16) -> i16) -> Lane {
    let mut o = [0; LANES];
    for l in 0..LANES {
        o[l] = f(a[l], b[l]);
    }
    o
}

#[cfg_attr(target_arch = "aarch64", allow(dead_code))]
#[inline(always)]
fn band_lanes_in(q: &[Lane], r: &[Lane], off: usize, w: usize, sc: &aln::Score) -> Lane {
    const NEG: i16 = -16384;
    let wd = 2 * w + 1;
    let (oe, e) = ([(sc.q + sc.e) as i16; LANES], [sc.e as i16; LANES]);
    let (sa, sb) = (sc.a as i16, -sc.b as i16);
    let max = |a: &Lane, b: &Lane| lanes(a, b, |x, y| if x > y { x } else { y });
    let sub = |a: &Lane, b: &Lane| lanes(a, b, |x, y| x.wrapping_sub(y));
    let add = |a: &Lane, b: &Lane| lanes(a, b, |x, y| x.wrapping_add(y));
    let zero = [0i16; LANES];
    // H and F of the previous row, overwritten from left to right
    let mut h = [[0i16; LANES]; 64];
    let mut f = [[NEG; LANES]; 64];
    let mut best = zero;
    for (i, qi) in q.iter().enumerate() {
        let rr = &r[i + off - w..][..wd];
        // score of a match and of a mismatch in this row (an N scores -1 against any base)
        let hit = lanes(qi, qi, |x, _| if x == b'N' as i16 { -1 } else { sa });
        let miss = lanes(qi, qi, |x, _| if x == b'N' as i16 { -1 } else { sb });
        let gain = sub(&hit, &miss);
        let (mut ev, mut hl) = ([NEG; LANES], zero);
        for t in 0..wd {
            let eq = lanes(qi, &rr[t], |x, y| if x == y { -1 } else { 0 });
            let s = add(&miss, &lanes(&eq, &gain, |x, y| x & y));
            let fv = max(&sub(&h[t + 1], &oe), &sub(&f[t + 1], &e));
            ev = max(&sub(&hl, &oe), &sub(&ev, &e));
            hl = max(&max(&add(&h[t], &s), &fv), &max(&ev, &zero));
            best = max(&best, &hl);
            h[t] = hl;
            f[t] = fv;
        }
    }
    best
}

static FAST: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| crate::switch("PJALIGN_G_FAST", "").map_or(true, |v| v != "0"));

/// scale of the quality-aware score (one point of the plain score)
pub const QSCALE: i32 = 16;

/// band_score with the mismatch cost scaled by the base quality (full cost from phred 30 up):
/// a sequencing error usually sits on a low quality, a difference between copies on any
pub fn band_score_q(q: &[u8], qual: &[u8], r: &[u8], off: i64, w: i64, sc: &aln::Score) -> i32 {
    const NEG: i32 = i32::MIN / 4;
    let wd = (2 * w + 1) as usize;
    let (oe, e) = ((sc.q + sc.e) * QSCALE, sc.e * QSCALE);
    let mut hp = vec![0i32; wd + 1];
    let mut fp = vec![NEG; wd + 1];
    let mut hc = vec![0i32; wd + 1];
    let mut fc = vec![NEG; wd + 1];
    let m = r.len() as i64;
    let mut best = 0;
    for (i, &qi) in q.iter().enumerate() {
        let qv = qual.get(i).map_or(30, |&v| v.min(30) as i32);
        let mm = (sc.b * QSCALE * qv + 15) / 30;
        let mut ev = NEG;
        let mut hl = 0i32;
        for ti in 0..wd {
            let j = i as i64 + off + ti as i64 - w;
            if j < 0 || j >= m {
                hc[ti] = 0;
                fc[ti] = NEG;
                hl = 0;
                ev = NEG;
                continue;
            }
            let x = r[j as usize];
            let s = if qi == b'N' || x == b'N' { -QSCALE } else if qi == x { sc.a * QSCALE } else { -mm };
            let dg = hp[ti] + s;
            let f = (hp[ti + 1] - oe).max(fp[ti + 1] - e);
            ev = (hl - oe).max(ev - e);
            let h = dg.max(f).max(ev).max(0);
            hc[ti] = h;
            fc[ti] = f;
            hl = h;
            best = best.max(h);
        }
        hc[wd] = 0;
        fc[wd] = NEG;
        std::mem::swap(&mut hp, &mut hc);
        std::mem::swap(&mut fp, &mut fc);
    }
    best
}

impl Genome {
    /// quality-aware score of q (read orientation, qual in read orientation) at diagonal d on strand rev
    pub fn score_at_q(&self, q: &[u8], qrc: &[u8], qual: &[u8], rev: bool, d: i64, sc: &aln::Score) -> i32 {
        let qq = if rev { qrc } else { q };
        let qv: Vec<u8> = if rev { qual.iter().rev().copied().collect() } else { qual.to_vec() };
        let c = self.contig_of(d.max(0) as u64);
        let (cs, ce) = (self.starts[c] as i64, (self.starts[c] + self.lens[c]) as i64);
        let a = (d - PAD).max(cs);
        let b = (d + qq.len() as i64 + PAD).min(ce);
        if b <= a {
            return 0;
        }
        let r = self.bases(a as u64, b as u64);
        band_score_q(qq, &qv, &r, d - a, *BAND_W, sc)
    }

    /// score of q (read orientation) aligned at diagonal d on strand rev, banded
    pub fn score_at(&self, q: &[u8], qrc: &[u8], rev: bool, d: i64, sc: &aln::Score) -> i32 {
        let t = std::time::Instant::now();
        let x = self.score_at_in(q, qrc, rev, d, sc);
        prof_add(0, t);
        x
    }
    /// score_at for many places of one mate at once (same scores)
    pub fn scores_at(&self, q: &[u8], qrc: &[u8], at: &[(bool, i64)], sc: &aln::Score) -> Vec<i32> {
        let n = q.len() as i64;
        let w = *BAND_W;
        let lanes = *FAST && !*BAND_OLD && 2 * w + 1 < 64 && (1..4000).contains(&n);
        let mut out = vec![0; at.len()];
        // places whose band lies inside the contig go side by side, the others one by one
        let mut side: Vec<usize> = Vec::with_capacity(at.len());
        for (i, &(rev, d)) in at.iter().enumerate() {
            let c = self.contig_of(d.max(0) as u64);
            let (cs, ce) = (self.starts[c] as i64, (self.starts[c] + self.lens[c]) as i64);
            if lanes && d - PAD >= cs && d + n + PAD <= ce {
                side.push(i);
            } else {
                out[i] = self.score_at(q, qrc, rev, d, sc);
            }
        }
        let mut ql = vec![[0i16; LANES]; q.len()];
        let mut rl = vec![[0i16; LANES]; q.len() + 2 * PAD as usize];
        for some in side.chunks(LANES) {
            // a few leftover places cost less one by one
            if some.len() < 3 {
                for &i in some {
                    out[i] = self.score_at(q, qrc, at[i].0, at[i].1, sc);
                }
                continue;
            }
            for (l, &i) in some.iter().enumerate() {
                let (rev, d) = at[i];
                for (row, &b) in ql.iter_mut().zip(if rev { qrc } else { q }) {
                    row[l] = b as i16;
                }
                let a = (d - PAD) as u64;
                for (g, row) in (a..).zip(rl.iter_mut()) {
                    row[l] = b"ACGT"[((self.seq[(g >> 5) as usize] >> ((g & 31) * 2)) & 3) as usize] as i16;
                }
            }
            let s = band_lanes(&ql, &rl, PAD as usize, w as usize, sc);
            for (l, &i) in some.iter().enumerate() {
                out[i] = s[l] as i32;
            }
        }
        out
    }
    fn score_at_in(&self, q: &[u8], qrc: &[u8], rev: bool, d: i64, sc: &aln::Score) -> i32 {
        let qq = if rev { qrc } else { q };
        let c = self.contig_of(d.max(0) as u64);
        let (cs, ce) = (self.starts[c] as i64, (self.starts[c] + self.lens[c]) as i64);
        let a = (d - PAD).max(cs);
        let b = (d + qq.len() as i64 + PAD).min(ce);
        if b <= a {
            return 0;
        }
        let r = self.bases(a as u64, b as u64);
        let off = d - a; // j - i on the diagonal
        if *BAND_OLD {
            return aln::local_band(qq, &r, off - PAD, off + PAD, sc).0;
        }
        if *FAST {
            if let Some(v) = band_score_fast(qq, &r, off, *BAND_W, sc) {
                return v;
            }
        }
        let w = *BAND_W;
        if *FAST && 2 * w + 1 < 64 && qq.len() < 4000 && off - w >= 0 && qq.len() as i64 - 1 + off + w < r.len() as i64 {
            return band_score_inner(qq, &r, off, w, sc);
        }
        band_score(qq, &r, off, w, sc)
    }

    /// diagonals of q's minimizers (any copy count) on strand rev with the position in [lo, hi):
    /// the copies of each minimizer are in position order, so a window is two binary searches
    pub fn window_diags(&self, q: &[u8], rev_want: bool, lo: i64, hi: i64) -> Vec<i64> {
        let mut h = vec![];
        khashes(q, &mut h);
        let qlen = q.len() as i64;
        let w = (*GW).min(h.len().max(1));
        let mut ms: Vec<(u64, usize, bool)> = vec![];
        minimizers(&h, w, 0, h.len(), |x, i, st| ms.push((x, i, st)));
        let mut out = vec![];
        for (x, qi, qs) in ms {
            let b = (x >> (64 - B)) as usize;
            let (blo, bhi) = (self.bk[b] as usize, self.bk[b + 1] as usize);
            let c = ((x >> (64 - B - 15)) & 0x7fff) as u16;
            let ch = &self.chk[blo..bhi];
            let s0 = blo + ch.partition_point(|&y| (y & 0x7fff) < c);
            let s1 = blo + ch.partition_point(|&y| (y & 0x7fff) <= c);
            if s0 >= s1 {
                continue;
            }
            let ps = &self.pos[s0..s1];
            let (a, z) = (ps.partition_point(|&p| (p as i64) < lo - qlen), ps.partition_point(|&p| (p as i64) < hi + qlen));
            for i in s0 + a..s0 + z {
                let rs = self.chk[i] >> 15 != 0;
                let rel = rs != qs;
                if rel != rev_want {
                    continue;
                }
                let qp = if rel { qlen - qi as i64 - K as i64 } else { qi as i64 };
                out.push(self.pos[i] as i64 - qp);
            }
        }
        out.sort_unstable();
        out
    }

    /// the copies of each minimizer of q (any copy count kept in the index): (first, end, k-mer
    /// index, strand), for many window lookups of one read (`runs_in`)
    pub fn runs(&self, q: &[u8]) -> Vec<(usize, usize, usize, bool)> {
        let mut h = vec![];
        khashes(q, &mut h);
        let w = (*GW).min(h.len().max(1));
        let mut ms: Vec<(u64, usize, bool)> = vec![];
        minimizers(&h, w, 0, h.len(), |x, i, st| ms.push((x, i, st)));
        let mut out = vec![];
        for (x, qi, qs) in ms {
            let b = (x >> (64 - B)) as usize;
            let (blo, bhi) = (self.bk[b] as usize, self.bk[b + 1] as usize);
            let c = ((x >> (64 - B - 15)) & 0x7fff) as u16;
            let ch = &self.chk[blo..bhi];
            let s0 = blo + ch.partition_point(|&y| (y & 0x7fff) < c);
            let s1 = blo + ch.partition_point(|&y| (y & 0x7fff) <= c);
            if s0 < s1 {
                out.push((s0, s1, qi, qs));
            }
        }
        out
    }

    /// the best supported diagonal of a read (its `runs`) on strand rev_want with the position in
    /// [lo, hi): (distinct minimizers, diagonal)
    pub fn runs_in(&self, runs: &[(usize, usize, usize, bool)], qlen: usize, rev_want: bool, lo: i64, hi: i64) -> Option<(u32, i64)> {
        let qlen = qlen as i64;
        let mut ds: Vec<i64> = vec![];
        for &(s0, s1, qi, qs) in runs {
            let ps = &self.pos[s0..s1];
            let (a, z) = (ps.partition_point(|&p| (p as i64) < lo - qlen), ps.partition_point(|&p| (p as i64) < hi + qlen));
            for i in s0 + a..s0 + z {
                let rel = (self.chk[i] >> 15 != 0) != qs;
                if rel == rev_want {
                    let qp = if rel { qlen - qi as i64 - K as i64 } else { qi as i64 };
                    ds.push(self.pos[i] as i64 - qp);
                }
            }
        }
        ds.sort_unstable();
        let mut best: Option<(u32, i64)> = None;
        let mut i = 0;
        while i < ds.len() {
            let mut j = i + 1;
            while j < ds.len() && ds[j] - ds[j - 1] <= 24 {
                j += 1;
            }
            if best.is_none_or(|b| (j - i) as u32 > b.0) {
                best = Some(((j - i) as u32, ds[i + (j - i) / 2]));
            }
            i = j;
        }
        best
    }

    /// best local alignment of q on strand rev within [lo, hi) (same contig as lo): (score, diagonal)
    pub fn rescue(&self, q: &[u8], qrc: &[u8], rev: bool, lo: i64, hi: i64, sc: &aln::Score) -> (i32, i64) {
        let t = std::time::Instant::now();
        let x = self.rescue_in(q, qrc, rev, lo, hi, sc);
        prof_add(2, t);
        x
    }
    fn rescue_in(&self, q: &[u8], qrc: &[u8], rev: bool, lo: i64, hi: i64, sc: &aln::Score) -> (i32, i64) {
        let qq = if rev { qrc } else { q };
        let c = self.contig_of(lo.max(0) as u64);
        let (cs, ce) = (self.starts[c] as i64, (self.starts[c] + self.lens[c]) as i64);
        let (a, b) = (lo.max(cs), hi.min(ce));
        if b - a < qq.len() as i64 {
            return (0, 0);
        }
        let r = self.bases(a as u64, b as u64);
        let (s, qs, _, rs, _) = aln::local_seeded(qq, &r, sc);
        (s, a + rs as i64 - qs as i64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rnd(n: usize, mut x: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 32) as usize & 3]
            })
            .collect()
    }

    #[test]
    fn finds_read_place_both_strands() {
        let dir = std::env::temp_dir().join(format!("pjalign-genome-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("g.fa");
        let (c1, c2) = (rnd(50_000, 7), rnd(30_000, 11));
        std::fs::write(&fa, format!(">a\n{}\n>b\n{}\n", String::from_utf8_lossy(&c1), String::from_utf8_lossy(&c2))).unwrap();
        let g = Genome::load(fa.to_str().unwrap()).unwrap();
        assert_eq!(g.names, vec!["a", "b"]);
        assert_eq!(g.bases(50_000 + 100, 50_000 + 110), c2[100..110].to_vec());
        let sc = aln::Opts::sr().sc;
        let q = c2[12_345..12_495].to_vec();
        let qrc = aln::revcomp(&q);
        for (read, rev) in [(&q, false), (&qrc, true)] {
            let mut an = vec![];
            g.anchors(read, 200, &mut an);
            let p = places(&mut an);
            assert_eq!(p[0].rev, rev);
            assert_eq!(p[0].d, 50_000 + 12_345);
            let rc = aln::revcomp(read);
            assert_eq!(g.score_at(read, &rc, rev, p[0].d, &sc), 300);
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn band_score_counts_mismatch_and_gap() {
        let sc = aln::Opts::sr().sc;
        let r = rnd(200, 3);
        let mut q = r[20..170].to_vec();
        assert_eq!(band_score(&q, &r, 20, 8, &sc), 300);
        q[75] = if q[75] == b'A' { b'C' } else { b'A' };
        assert_eq!(band_score(&q, &r, 20, 8, &sc), 298 - 8);
        let mut d = r[20..170].to_vec();
        d.remove(75);
        // one deleted base: 149 matches, gap 12 + 2
        assert_eq!(band_score(&d, &r, 20, 8, &sc), 298 - 14);
    }

    #[test]
    fn anchors_in_order_of_strand_and_diagonal() {
        let mut x = 5u64;
        let mut next = || {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            x >> 20
        };
        for n in [3, 300, 5000] {
            let mut a: Vec<u64> = (0..n).map(|_| pack(next() % 2 == 1, (next() % 3_200_000_000) as i64 - 150, (next() % 150) as u32)).collect();
            let mut b = a.clone();
            b.sort_unstable();
            sort_by_d(&mut a);
            assert!(a.iter().zip(&b).all(|(x, y)| x >> 10 == y >> 10));
            a.sort_unstable();
            assert_eq!(a, b);
        }
    }

    #[test]
    fn band_score_fast_agrees_where_it_answers() {
        let sc = aln::Opts::sr().sc;
        let r = rnd(400, 7);
        let mut seed = 11u64;
        let mut hits = 0;
        for k in 0..2000 {
            let mut q = r[100..250].to_vec();
            for _ in 0..(k % 4) {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let i = (seed >> 33) as usize % q.len();
                q[i] = b"ACGT"[(seed >> 20) as usize % 4];
            }
            if k % 7 == 0 {
                q.remove(60);
            }
            let off = 100 + (k as i64 % 5) - 2;
            if let Some(v) = band_score_fast(&q, &r, off, 12, &sc) {
                assert_eq!(v, band_score(&q, &r, off, 12, &sc));
                hits += 1;
            }
            assert_eq!(band_score_inner(&q, &r, off, 12, &sc), band_score(&q, &r, off, 12, &sc));
            // side by side: every lane another place, one read with an N
            if k % 11 == 0 {
                q[40] = b'N';
            }
            let ql: Vec<Lane> = q.iter().map(|&b| [b as i16; LANES]).collect();
            let rl: Vec<Lane> = (0..q.len() + 48).map(|i| std::array::from_fn(|l| r[70 + 2 * l + i] as i16)).collect();
            let want: Lane = std::array::from_fn(|l| band_score(&q, &r, 70 + 2 * l as i64 + 24, 12, &sc) as i16);
            assert_eq!(band_lanes(&ql, &rl, 24, 12, &sc), want);
            assert_eq!(band_lanes_in(&ql, &rl, 24, 12, &sc), want);
        }
        // a tandem repeat: the shifted diagonal matches better
        let rep: Vec<u8> = b"ACGTTGCA".iter().cycle().take(300).copied().collect();
        let mut q = rep[50..200].to_vec();
        q[3] = b'A';
        let v = band_score_fast(&q, &rep, 50 + 8, 12, &sc);
        assert!(v.is_none() || v == Some(band_score(&q, &rep, 58, 12, &sc)));
        assert!(hits > 100);
    }

    #[test]
    fn band_score_q_weights_mismatch_by_quality() {
        let sc = aln::Opts::sr().sc;
        let r = rnd(200, 5);
        let mut q = r[20..170].to_vec();
        let mut qual = vec![30u8; q.len()];
        assert_eq!(band_score_q(&q, &qual, &r, 20, 8, &sc), 300 * QSCALE);
        q[75] = if q[75] == b'A' { b'C' } else { b'A' };
        // full cost at phred 30, a third at phred 10
        assert_eq!(band_score_q(&q, &qual, &r, 20, 8, &sc), (298 - 8) * QSCALE);
        qual[75] = 10;
        assert_eq!(band_score_q(&q, &qual, &r, 20, 8, &sc), 298 * QSCALE - (8 * QSCALE * 10 + 15) / 30);
    }
}
