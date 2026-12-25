//! Known haplotypes of the targets (`--variants`) for the alignment itself. The MHC and the KIR genes
//! differ so much between people that a read often fits another copy of the reference better than its
//! own locus, whose reference allele is another one. Such a read is compared with the known haplotypes
//! as well: the score it reaches there counts for the place of the reference that the haplotype lies on.
//! The alignment that is written out is always the one to the reference.

use crate::aln;
use ahash::AHashMap;
use rayon::prelude::*;

/// length of the stretches that are compared to leave out repeated haplotypes
const D: usize = 120;
/// bases kept on both sides of a difference
const FLANK: usize = 200;
/// a place of the haplotype without an anchor to the target this close has no place there
const MAX_REACH: i64 = 20_000;
/// largest difference of the two distances between neighbouring anchors that is bridged
const MAX_SKEW: i64 = 600;

fn num(name: &str, d: f32) -> f32 {
    crate::switch(name, "").ok().and_then(|v| v.parse().ok()).unwrap_or(d)
}

/// the same stretch at most this far from a place it was seen on adds nothing
const SAME: i64 = 5000;
/// places this far below the best score of the read are left as they are
const REACH: i32 = 60;

#[derive(PartialEq, Debug)]
struct Lift {
    target: usize,
    /// collinear places that haplotype and target share: haplotype, target
    anchors: Vec<(u32, u32)>,
}

impl Lift {
    /// expected target position of a haplotype position, and how far it can be off
    fn at(&self, p: u32) -> Option<(i64, i64)> {
        let i = self.anchors.partition_point(|a| a.0 <= p);
        let p = p as i64;
        let on = |a: (u32, u32)| (a.1 as i64 + p - a.0 as i64, (p - a.0 as i64).abs());
        match (i.checked_sub(1).map(|i| self.anchors[i]), self.anchors.get(i).copied()) {
            (Some(a), Some(b)) => {
                let skew = ((b.0 as i64 - a.0 as i64) - (b.1 as i64 - a.1 as i64)).abs();
                let near = if on(a).1 <= on(b).1 { on(a) } else { on(b) };
                (near.1 <= 100 || (skew <= MAX_SKEW && near.1 <= MAX_REACH)).then_some((near.0, skew.min(MAX_SKEW)))
            }
            (Some(a), None) | (None, Some(a)) => (on(a).1 <= 1000).then_some((on(a).0, 50)),
            _ => None,
        }
    }
}

pub struct Haps {
    idx: aln::Index,
    /// of each sequence of the index: its haplotype and where it starts there
    from: Vec<(usize, u32)>,
    lifts: Vec<Lift>,
}

fn stretch_hashes(s: &[u8], mut f: impl FnMut(usize, u64)) {
    const B: u64 = 0x9E37_79B9_7F4A_7C15;
    let top = (0..D - 1).fold(1u64, |a, _| a.wrapping_mul(B));
    let mut h = 0u64;
    for i in 0..s.len() {
        if i >= D {
            h = h.wrapping_sub((s[i - D] as u64 + 1).wrapping_mul(top));
        }
        h = h.wrapping_mul(B).wrapping_add(s[i] as u64 + 1);
        if i + 1 >= D {
            f(i + 1 - D, h ^ (h >> 29));
        }
    }
}

/// longest run of anchors that rises in both coordinates
fn collinear(a: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut tail: Vec<usize> = vec![];
    let mut prev = vec![usize::MAX; a.len()];
    for i in 0..a.len() {
        let j = tail.partition_point(|&t| a[t].1 < a[i].1);
        if j > 0 {
            prev[i] = tail[j - 1];
        }
        if j == tail.len() {
            tail.push(i);
        } else {
            tail[j] = i;
        }
    }
    let mut out = vec![];
    let mut i = tail.last().copied().unwrap_or(usize::MAX);
    while i != usize::MAX {
        out.push(a[i]);
        i = prev[i];
    }
    out.reverse();
    out
}

/// places of known stretches: the places of one hash are linked, so that a hash with one place,
/// which nearly all are, needs no list of its own
#[derive(Default)]
struct Seen {
    head: AHashMap<u64, u32>,
    /// place, target, next one of the same hash (u32::MAX: none)
    places: Vec<(i64, u32, u32)>,
}

impl Seen {
    fn push(&mut self, h: u64, target: u32, at: i64) {
        let n = self.places.len() as u32;
        let next = self.head.insert(h, n).unwrap_or(u32::MAX);
        self.places.push((at, target, next));
    }

    fn near(&self, h: u64, target: u32, at: i64) -> bool {
        let mut i = self.head.get(&h).copied().unwrap_or(u32::MAX);
        while let Some(&(x, t, next)) = self.places.get(i as usize) {
            if t == target && (x - at).abs() <= SAME {
                return true;
            }
            i = next;
        }
        false
    }
}

/// parts of the table of known stretches
const PARTS: usize = 32;

fn part_of(h: u64) -> usize {
    (h >> 40) as usize % PARTS
}

fn hashes_of(s: &[u8]) -> Vec<(usize, u64)> {
    let mut v = Vec::with_capacity(s.len());
    stretch_hashes(s, |i, h| v.push((i, h)));
    v
}

/// where a haplotype lies on the targets, and the haplotype in their direction
fn place(p: &[u8], once: &AHashMap<u64, (u32, u32, bool)>) -> Option<(Lift, Vec<u8>)> {
    let mut by: AHashMap<(u32, bool), Vec<(u32, u32)>> = AHashMap::new();
    crate::targeted::kmers_strand(p, |i, k, rev| {
        if let Some(&(t, r, rr)) = once.get(&k).filter(|v| v.0 != u32::MAX) {
            by.entry((t, rev != rr)).or_default().push((i as u32, r));
        }
    });
    let ((target, turned), mut a) = by.into_iter().max_by_key(|e| (e.1.len(), std::cmp::Reverse(e.0)))?;
    let mut p = p.to_vec();
    if turned {
        p = aln::revcomp(&p);
        let l = p.len() as u32;
        a.iter_mut().for_each(|x| x.0 = l - x.0 - crate::targeted::K as u32);
        a.reverse();
    }
    let mut a = collinear(&a);
    // every 20th base is enough
    let mut last = None;
    a.retain(|x| {
        let keep = last.is_none_or(|l| x.0 >= l + 20);
        if keep {
            last = Some(x.0);
        }
        keep
    });
    Some((Lift { target: target as usize, anchors: a }, p))
}

/// what is worked out from the haplotypes and the targets alone: kept in a file next to the reference
#[derive(Default, PartialEq, Debug)]
pub struct Parts {
    /// the haplotypes: how many stretches, how many bases
    pub given: (usize, usize),
    /// 31-mers of the haplotypes that the reference lacks (`variant_kmers`)
    pub kmers: Vec<u64>,
    /// sequence of the haplotypes that has no place on the targets
    pub rest: Vec<Vec<u8>>,
    /// stretches that differ from the targets, with flanks
    pub seqs: Vec<Vec<u8>>,
    from: Vec<(usize, u32)>,
    lifts: Vec<Lift>,
}

/// fixed 64-bit checksum (the same on every machine and in every version)
pub fn checksum(b: &[u8], h: u64) -> u64 {
    let mut h = h ^ b.len() as u64;
    let mut words = b.chunks_exact(8);
    let mut add = |w: u64| {
        h = (h.rotate_left(23) ^ w).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        h ^= h >> 32;
    };
    words.by_ref().for_each(|w| add(u64::from_le_bytes(w.try_into().unwrap())));
    let mut last = [0u8; 8];
    last[..words.remainder().len()].copy_from_slice(words.remainder());
    add(u64::from_le_bytes(last));
    h
}

/// changes with the format of the file and with everything `Parts::build` and `variant_kmers` do
const FORMAT: u64 = u64::from_le_bytes(*b"pjhaps01");

impl Parts {
    /// file: format, key, length and checksum of the rest, then the parts
    pub fn save(&self, path: &str, key: u64) -> std::io::Result<()> {
        let mut o: Vec<u8> = vec![];
        let num = |o: &mut Vec<u8>, n: usize| o.extend((n as u64).to_le_bytes());
        num(&mut o, self.given.0);
        num(&mut o, self.given.1);
        num(&mut o, self.kmers.len());
        self.kmers.iter().for_each(|k| o.extend(k.to_le_bytes()));
        for v in [&self.rest, &self.seqs] {
            num(&mut o, v.len());
            for s in v {
                num(&mut o, s.len());
                o.extend(s);
            }
        }
        for &(l, b) in &self.from {
            num(&mut o, l);
            num(&mut o, b as usize);
        }
        num(&mut o, self.lifts.len());
        for l in &self.lifts {
            num(&mut o, l.target);
            num(&mut o, l.anchors.len());
            for a in &l.anchors {
                o.extend(a.0.to_le_bytes());
                o.extend(a.1.to_le_bytes());
            }
        }
        let head = [FORMAT, key, o.len() as u64, checksum(&o, 0)];
        // under another name first: a second run never reads half a file
        let tmp = format!("{path}.{}.tmp", std::process::id());
        let write = || {
            let mut f = std::fs::File::create(&tmp)?;
            for h in head {
                std::io::Write::write_all(&mut f, &h.to_le_bytes())?;
            }
            std::io::Write::write_all(&mut f, &o)?;
            drop(f);
            std::fs::rename(&tmp, path)
        };
        write().inspect_err(|_| {
            let _ = std::fs::remove_file(&tmp);
        })
    }

    /// None: no file, one of other haplotypes or targets, or a damaged one
    pub fn load(path: &str, key: u64) -> Option<Parts> {
        let all = std::fs::read(path).ok()?;
        let word = |i: usize| all.get(8 * i..8 * i + 8).map(|w| u64::from_le_bytes(w.try_into().unwrap()));
        if (word(0)?, word(1)?) != (FORMAT, key) {
            return None;
        }
        let b = all.get(32..)?;
        if (b.len() as u64, checksum(b, 0)) != (word(2)?, word(3)?) {
            return None;
        }
        let mut at = 0usize;
        let mut take = |n: usize| {
            let s = b.get(at..at.checked_add(n)?)?;
            at += n;
            Some(s)
        };
        fn u(b: &[u8]) -> usize {
            u64::from_le_bytes(b.try_into().unwrap()) as usize
        }
        let given = (u(take(8)?), u(take(8)?));
        let n = u(take(8)?);
        let kmers = take(n.checked_mul(8)?)?.chunks_exact(8).map(|k| u(k) as u64).collect();
        let mut lists = [vec![], vec![]];
        for v in &mut lists {
            for _ in 0..u(take(8)?) {
                let n = u(take(8)?);
                v.push(take(n)?.to_vec());
            }
        }
        let [rest, seqs] = lists;
        let mut from = vec![];
        for _ in 0..seqs.len() {
            from.push((u(take(8)?), u(take(8)?) as u32));
        }
        let mut lifts = vec![];
        for _ in 0..u(take(8)?) {
            let target = u(take(8)?);
            let n = u(take(8)?);
            let half = |a: &[u8]| u32::from_le_bytes(a.try_into().unwrap());
            let anchors = take(n.checked_mul(8)?)?.chunks_exact(8).map(|a| (half(&a[..4]), half(&a[4..]))).collect();
            lifts.push(Lift { target, anchors });
        }
        Some(Parts { given, kmers, rest, seqs, from, lifts })
    }

    /// `pieces`: haplotypes of the targets, `targets`: their sequences in the reference
    pub fn build(pieces: &[Vec<u8>], targets: &[Vec<u8>]) -> Parts {
        // places of the 31-mers that the targets have once
        let once = || {
            let mut once: AHashMap<u64, (u32, u32, bool)> = AHashMap::new();
            for (t, s) in targets.iter().enumerate() {
                crate::targeted::kmers_strand(s, |i, k, rev| {
                    once.entry(k).and_modify(|v| v.0 = u32::MAX).or_insert((t as u32, i as u32, rev));
                });
            }
            once
        };
        // stretches with the places of the targets they lie on: the same sequence at another place, as
        // on a haplotype without the genes between two copies, is one of its own. In parts by hash, so
        // that they are filled and asked in parallel
        let seen = || {
            let hashes: Vec<Vec<(usize, u64)>> = targets.par_iter().map(|s| hashes_of(s)).collect();
            (0..PARTS)
                .into_par_iter()
                .map(|n| {
                    let mut m = Seen::default();
                    for (t, v) in hashes.iter().enumerate() {
                        for &(i, h) in v.iter().filter(|x| part_of(x.1) == n) {
                            m.push(h, t as u32, i as i64);
                        }
                    }
                    m
                })
                .collect::<Vec<_>>()
        };
        let (once, mut seen) = rayon::join(once, seen);
        let placed: Vec<Option<(Lift, Vec<u8>)>> = pieces.par_iter().map(|p| place(p, &once)).collect();
        drop(once);
        let mut rest: Vec<Vec<u8>> = pieces.iter().zip(&placed).filter(|x| x.1.is_none()).map(|x| x.0.clone()).collect();
        let (mut seqs, mut from, mut lifts) = (vec![], vec![], vec![]);
        // one haplotype after the other: which of them brings a stretch depends on the order
        for (lift, p) in placed.into_iter().flatten() {
            let target = lift.target as u32;
            let hashes = hashes_of(&p);
            // stretches that neither the targets nor an earlier haplotype have, with flanks
            let mut new: Vec<usize> = seen
                .par_iter_mut()
                .enumerate()
                .flat_map_iter(|(n, seen)| {
                    let mut new = vec![];
                    for &(i, h) in hashes.iter().filter(|x| part_of(x.1) == n) {
                        let Some((at, _)) = lift.at(i as u32) else { continue };
                        if !seen.near(h, target, at) {
                            seen.push(h, target, at);
                            new.push(i);
                        }
                    }
                    new
                })
                .collect();
            new.par_sort_unstable();
            let mut runs: Vec<(usize, usize)> = vec![];
            for i in new {
                let (b, e) = (i.saturating_sub(FLANK), (i + D + FLANK).min(p.len()));
                match runs.last_mut() {
                    Some(r) if b <= r.1 => r.1 = e,
                    _ => runs.push((b, e)),
                }
            }
            let mut off: Vec<(usize, usize)> = vec![];
            for i in (0..hashes.len()).filter(|&i| lift.at(i as u32).is_none()) {
                match off.last_mut() {
                    Some(r) if i <= r.1 => r.1 = i + D,
                    _ => off.push((i, i + D)),
                }
            }
            rest.extend(off.into_iter().map(|(b, e)| p[b..e].to_vec()));
            for (b, e) in runs {
                seqs.push(p[b..e].to_vec());
                from.push((lifts.len(), b as u32));
            }
            lifts.push(lift);
        }
        Parts { given: (pieces.len(), pieces.iter().map(|p| p.len()).sum()), kmers: vec![], rest, seqs, from, lifts }
    }
}

impl Haps {
    #[cfg(test)]
    fn build(pieces: &[Vec<u8>], targets: &[Vec<u8>]) -> Haps {
        Haps::new(Parts::build(pieces, targets))
    }

    pub fn new(parts: Parts) -> Haps {
        let Parts { seqs, from, lifts, .. } = parts;
        let names = from.iter().map(|(l, b)| format!("hap{l}:{b}")).collect();
        let opts = aln::Opts { win: 11, chain_ratio: num("PJALIGN_HAPS_RATIO", 0.8), max_occ: num("PJALIGN_HAPS_OCC", 50.0) as usize, max_align: num("PJALIGN_HAPS_ALIGN", 12.0) as usize, memo: false, ..aln::Opts::sr() };
        Haps { idx: aln::Index::new(names, seqs, opts), from, lifts }
    }

    pub fn size(&self) -> (usize, usize) {
        (self.idx.seqs.len(), self.idx.seqs.iter().map(|s| s.len()).sum())
    }

    /// raises the score of the read's hits on the targets to the best one among the haplotypes there;
    /// a place that only a haplotype showed is aligned and added
    pub fn raise(&self, idx: &aln::Index, q: &[u8], hits: &mut Vec<aln::Hit>) {
        let full = q.len() as i32 * idx.opts.sc.a;
        let mut up: Vec<(usize, i32, f32)> = vec![];
        let on = aln::with_ends_kept(|| self.idx.map(q));
        let best = hits.first().map_or(full / 2 + REACH, |h| h.score).max(on.first().map_or(0, |h| h.score));
        let floor = best - REACH;
        for h in on {
            if h.score < floor {
                break;
            }
            let (l, b) = self.from[h.seq];
            let l = &self.lifts[l];
            let lead = if h.fwd { h.q_st } else { q.len() - h.q_en } as i64;
            let Some((at, off)) = l.at(b + h.r_st as u32) else { continue };
            let near = |z: &aln::Hit| {
                let zl = if z.fwd { z.q_st } else { q.len() - z.q_en } as i64;
                z.seq == l.target && z.fwd == h.fwd && ((z.r_st as i64 - zl) - (at - lead)).abs() <= off + 60
            };
            let i = match hits.iter().position(near) {
                Some(i) => i,
                None => {
                    let s = &idx.seqs[l.target];
                    let w0 = (at - lead - off - 60).max(0) as usize;
                    let w1 = ((at - lead + q.len() as i64 + off + 60).max(0) as usize).min(s.len());
                    if w0 + 60 >= w1 {
                        continue;
                    }
                    let qo = if h.fwd { q.to_ascii_uppercase() } else { aln::revcomp(q) };
                    let Some(mut z) = aln::Index::small_for(&s[w0..w1], aln::Opts::sr_single(), &qo).map(&qo).into_iter().find(|z| z.fwd) else { continue };
                    z.seq = l.target;
                    z.r_st += w0;
                    z.r_en += w0;
                    z.fwd = h.fwd;
                    z.by_hap = true;
                    if !h.fwd {
                        (z.q_st, z.q_en) = (q.len() - z.q_en, q.len() - z.q_st);
                    }
                    hits.push(z);
                    hits.len() - 1
                }
            };
            match up.iter_mut().find(|u| u.0 == i) {
                Some(u) => u.1 = u.1.max(h.score),
                None => up.push((i, h.score, h.chain)),
            }
        }
        for (i, s, c) in up {
            let z = &mut hits[i];
            if s > z.score {
                z.raise = s - z.score;
                z.score = s;
                z.by_hap = true;
                z.chain = z.chain.max(c);
            }
        }
        hits.sort_by_key(|h| std::cmp::Reverse(h.score));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_read_of_a_known_haplotype_finds_its_locus() {
        let mut x = 11u64;
        let mut dna = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 33) as usize & 3]
                })
                .collect()
        };
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        // a gene with a copy that differs in 6 bases; the haplotype of the gene has 8 other ones there
        // and 7 bases more before them
        let mut t = dna(9000);
        let copy: Vec<u8> = t[2000..2600].to_vec();
        t[6000..6600].copy_from_slice(&copy);
        for i in 0..6 {
            t[6220 + 25 * i] = other(t[6220 + 25 * i]);
        }
        let mut hap = t.clone();
        for i in 0..8 {
            hap[2205 + 18 * i] = other(hap[2205 + 18 * i]);
        }
        hap.splice(1500..1500, dna(7));
        for turned in [false, true] {
            let piece = if turned { aln::revcomp(&hap) } else { hap.clone() };
            let haps = Haps::build(&[piece], std::slice::from_ref(&t));
            let idx = aln::Index::new(vec!["t".into()], vec![t.clone()], aln::Opts::sr());
            for rev in [false, true] {
                let mut r = hap[2207..2357].to_vec();
                if rev {
                    r = aln::revcomp(&r);
                }
                let mut h = idx.map(&r);
                let before = h.first().map(|z| z.r_st);
                haps.raise(&idx, &r, &mut h);
                assert_ne!(before, Some(2200));
                assert_eq!((h[0].score, h[0].fwd, h[0].nm), (300, !rev, 8), "{turned} {rev}");
                assert!(h[0].r_st >= 2200 && h[0].r_en <= 2350);
                assert!(h.len() < 2 || h[1].score < 280);
            }
        }
    }

    #[test]
    fn the_same_haplotype_sequence_counts_at_every_place_it_lies_on() {
        let mut x = 5u64;
        let mut dna = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 33) as usize & 3]
                })
                .collect()
        };
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        // two copies of 600 bases; one haplotype has the changed copy at the first place, one at the second
        let mut t = dna(30_000);
        let copy: Vec<u8> = t[4000..4600].to_vec();
        t[20_000..20_600].copy_from_slice(&copy);
        let mut changed = copy.clone();
        for i in 0..6 {
            changed[210 + 22 * i] = other(changed[210 + 22 * i]);
        }
        let (mut a, mut b) = (t.clone(), t.clone());
        a[4000..4600].copy_from_slice(&changed);
        b[20_000..20_600].copy_from_slice(&changed);
        let idx = aln::Index::new(vec!["t".into()], vec![t.clone()], aln::Opts::sr());
        let r = &changed[200..350];
        for (pieces, places) in [(vec![a.clone()], vec![4200]), (vec![a, b], vec![4200, 20_200])] {
            let mut h = idx.map(r);
            Haps::build(&pieces, std::slice::from_ref(&t)).raise(&idx, r, &mut h);
            let mut top: Vec<usize> = h.iter().filter(|z| z.score == 300).map(|z| z.r_st).collect();
            top.sort();
            assert_eq!(top, places);
        }
    }

    #[test]
    fn parts_are_the_same_from_the_file() {
        let mut x = 5u64;
        let mut dna = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 33) as usize & 3]
                })
                .collect()
        };
        let t = dna(6000);
        let mut h = t.clone();
        for i in (3000..3400).step_by(40) {
            h[i] = if h[i] == b'A' { b'C' } else { b'A' };
        }
        // a haplotype of the target, and one that has no place on it
        let mut parts = Parts::build(&[h, dna(700)], &[t]);
        parts.kmers = vec![3, u64::MAX, 7];
        assert!(!parts.seqs.is_empty() && parts.rest.len() == 1 && parts.given == (2, 6700));
        let path = std::env::temp_dir().join(format!("pjalign-haps-{}", std::process::id())).to_string_lossy().into_owned();
        parts.save(&path, 9).unwrap();
        assert_eq!(Parts::load(&path, 9), Some(parts));
        // other haplotypes, a changed base, a cut file
        assert_eq!(Parts::load(&path, 8), None);
        let mut b = std::fs::read(&path).unwrap();
        b[200] ^= 1;
        std::fs::write(&path, &b).unwrap();
        assert_eq!(Parts::load(&path, 9), None);
        b[200] ^= 1;
        b.pop();
        std::fs::write(&path, &b).unwrap();
        assert_eq!(Parts::load(&path, 9), None);
        std::fs::write(&path, &b[..20]).unwrap();
        assert_eq!(Parts::load(&path, 9), None);
        std::fs::remove_file(&path).unwrap();
    }
}
