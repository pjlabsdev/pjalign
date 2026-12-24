//! Alignment records of read pairs, duplicate marking as samtools markdup, and SAM/BAM output
//! (from brca12-wgs src/fastq.rs, main 81a3375).
use crate::fastq::Fq;
use crate::targeted::Hit;

use noodles::sam;
use std::io::{self, Write};

/// one alignment record before it is written
#[derive(Clone)]
pub struct Rec {
    pub name: Vec<u8>,
    pub flag: u16,
    pub tid: usize,
    pub pos: u64, // 0-based
    pub mapq: u8,
    pub cigar: Vec<(u32, char)>,
    pub mate_tid: Option<usize>,
    pub mate_pos: u64,
    pub tlen: i64,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
    pub sa: Option<String>,
    pub nm: i32,
    pub end: u64,
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        })
        .collect()
}

/// SAM records of one pair (primary, supplementary, unmapped mate placed at its partner)
pub fn pair_records(name: &[u8], r1: &Fq, r2: &Fq, h1: &[Hit], h2: &[Hit], names: &[String]) -> Vec<Rec> {
    let p1 = h1.iter().find(|h| !h.supp);
    let p2 = h2.iter().find(|h| !h.supp);
    if p1.is_none() && p2.is_none() {
        return vec![];
    }
    let proper = match (p1, p2) {
        (Some(a), Some(b)) => {
            a.tid == b.tid && a.rev != b.rev && {
                let (l, r) = if a.pos <= b.pos { (a, b) } else { (b, a) };
                !l.rev && r.rev && r.end.max(l.end) - l.pos <= 2000
            }
        }
        _ => false,
    };
    let tlen = |a: &Hit, b: &Hit| -> i64 {
        if a.tid != b.tid {
            return 0;
        }
        let (s, e) = (a.pos.min(b.pos), a.end.max(b.end));
        let v = (e - s) as i64;
        if a.pos < b.pos || (a.pos == b.pos && !a.rev) { v } else { -v }
    };
    let sa_of = |hs: &[Hit], skip: usize| -> Option<String> {
        let other: Vec<String> = hs
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != skip)
            .map(|(_, h)| {
                let cig: String = h.cigar.iter().map(|(n, c)| format!("{n}{c}")).collect();
                format!("{},{},{},{},{},{};", names[h.tid], h.pos + 1, if h.rev { '-' } else { '+' }, cig, h.mapq, h.nm)
            })
            .collect();
        if other.is_empty() { None } else { Some(other.concat()) }
    };
    let mut out = vec![];
    for (mate, (r, hs, own, other)) in [(r1, h1, p1, p2), (r2, h2, p2, p1)].into_iter().enumerate() {
        let first: u16 = if mate == 0 { 0x40 } else { 0x80 };
        match own {
            None => {
                // unmapped read placed at its mapped partner
                let o = other.unwrap();
                let mut flag = 0x1 | 0x4 | first;
                if o.rev {
                    flag |= 0x20;
                }
                out.push(Rec {
                    name: name.to_vec(), flag, tid: o.tid, pos: o.pos, mapq: 0, cigar: vec![], mate_tid: Some(o.tid), mate_pos: o.pos,
                    tlen: 0, seq: r.seq.clone(), qual: r.qual.clone(), sa: None, nm: 0, end: o.pos + 1,
                });
            }
            Some(_) => {
                for (i, h) in hs.iter().enumerate() {
                    let mut flag = 0x1 | first;
                    if proper {
                        flag |= 0x2;
                    }
                    if h.rev {
                        flag |= 0x10;
                    }
                    if h.supp {
                        flag |= 0x800;
                    }
                    let (mate_tid, mate_pos, tl) = match other {
                        Some(o) => {
                            if o.rev {
                                flag |= 0x20;
                            }
                            (Some(o.tid), o.pos, if h.supp { 0 } else { tlen(h, o) })
                        }
                        None => {
                            flag |= 0x8;
                            (Some(h.tid), h.pos, 0)
                        }
                    };
                    let (seq, qual) = if h.rev { (revcomp(&r.seq), r.qual.iter().rev().cloned().collect()) } else { (r.seq.clone(), r.qual.clone()) };
                    out.push(Rec {
                        name: name.to_vec(), flag, tid: h.tid, pos: h.pos, mapq: h.mapq, cigar: h.cigar.clone(), mate_tid, mate_pos,
                        tlen: tl, seq, qual, sa: sa_of(hs, i), nm: h.nm, end: h.end,
                    });
                }
            }
        }
    }
    out
}

/// duplicates of pairs as samtools markdup: same chromosome, unclipped 5' positions and
/// orientations of both reads; the pair with the highest sum of base qualities >= 15 is kept
pub fn mark_duplicates(recs: &mut [Rec]) {
    let five = |r: &Rec| -> (usize, i64, bool) {
        let lead = |c: &[(u32, char)]| c.iter().take_while(|x| x.1 == 'S' || x.1 == 'H').map(|x| x.0 as i64).sum::<i64>();
        if r.flag & 0x10 != 0 {
            let rev: Vec<(u32, char)> = r.cigar.iter().rev().cloned().collect();
            (r.tid, r.end as i64 + lead(&rev), true)
        } else {
            (r.tid, r.pos as i64 - lead(&r.cigar), false)
        }
    };
    // records by name (all of them: a duplicate pair is flagged in its secondary and
    // supplementary records as well), in record order within a name
    use rayon::prelude::*;
    let mut order: Vec<usize> = (0..recs.len()).collect();
    order.par_sort_by(|&x, &y| recs[x].name.cmp(&recs[y].name).then(x.cmp(&y)));
    let mut runs: Vec<(usize, usize)> = vec![];
    let mut a = 0;
    while a < order.len() {
        let mut b = a + 1;
        while b < order.len() && recs[order[b]].name == recs[order[a]].name {
            b += 1;
        }
        runs.push((a, b));
        a = b;
    }
    let keyed: Vec<((usize, i64, bool, usize, i64, bool), u64, usize)> = runs
        .par_iter()
        .enumerate()
        .filter_map(|(ri, &(a, b))| {
            let idx: Vec<usize> = order[a..b].iter().copied().filter(|&i| recs[i].flag & 0x900 == 0).collect();
            if idx.len() != 2 || idx.iter().any(|&i| recs[i].flag & 0x4 != 0) {
                return None;
            }
            let (p, q) = (five(&recs[idx[0]]), five(&recs[idx[1]]));
            let key = if (p.0, p.1) <= (q.0, q.1) { (p.0, p.1, p.2, q.0, q.1, q.2) } else { (q.0, q.1, q.2, p.0, p.1, p.2) };
            let score: u64 = idx.iter().map(|&i| recs[i].qual.iter().filter(|&&q| q >= 15).map(|&q| q as u64).sum::<u64>()).sum();
            Some((key, score, ri))
        })
        .collect();
    // per position key: the pair with the highest score (then the first name) stays, the rest are duplicates
    let mut ks: Vec<usize> = (0..keyed.len()).collect();
    ks.par_sort_by(|&x, &y| {
        let (u, v) = (&keyed[x], &keyed[y]);
        u.0.cmp(&v.0).then(v.1.cmp(&u.1)).then(recs[order[runs[u.2].0]].name.cmp(&recs[order[runs[v.2].0]].name))
    });
    let mut dup_runs: Vec<usize> = vec![];
    for w in 1..ks.len() {
        if keyed[ks[w]].0 == keyed[ks[w - 1]].0 {
            dup_runs.push(keyed[ks[w]].2);
        }
    }
    for ri in dup_runs {
        let (a, b) = runs[ri];
        for k in a..b {
            recs[order[k]].flag |= 0x400;
        }
    }
}

/// coordinate-sorted BAM with BAI index; `pg` = (program id, version) for the @PG line
pub fn write_bam(path: &str, contigs: &[(String, u64)], recs: &[Rec], pg: (&str, &str)) -> io::Result<()> {
    use noodles::sam::alignment::record::Flags;
    use noodles::sam::alignment::record::cigar::op::{Kind, Op};
    use noodles::sam::alignment::record_buf::{Cigar, QualityScores, Sequence, data::field::Value};
    let mut text = format!("@HD\tVN:1.6\tSO:coordinate\n");
    for (n, l) in contigs {
        text.push_str(&format!("@SQ\tSN:{n}\tLN:{l}\n"));
    }
    text.push_str(&format!("@PG\tID:{0}\tPN:{0}\tVN:{1}\n", pg.0, pg.1));
    let header: sam::Header = text.parse().map_err(io::Error::other)?;
    use noodles::sam::alignment::io::Write as _;
    let mut w = noodles::bam::io::Writer::new(std::fs::File::create(path)?);
    w.write_header(&header)?;
    for r in recs {
        let kind = |c: char| match c {
            'M' => Kind::Match,
            'I' => Kind::Insertion,
            'D' => Kind::Deletion,
            'N' => Kind::Skip,
            'S' => Kind::SoftClip,
            'H' => Kind::HardClip,
            'P' => Kind::Pad,
            '=' => Kind::SequenceMatch,
            _ => Kind::SequenceMismatch,
        };
        let cigar: Cigar = r.cigar.iter().map(|&(n, c)| Op::new(kind(c), n as usize)).collect();
        let mut data = noodles::sam::alignment::record_buf::Data::default();
        use noodles::sam::alignment::record::data::field::Tag;
        if r.flag & 0x4 == 0 {
            data.insert(Tag::EDIT_DISTANCE, Value::from(r.nm));
        }
        if let Some(sa) = &r.sa {
            data.insert(Tag::OTHER_ALIGNMENTS, Value::String(sa.as_bytes().into()));
        }
        let mut b = noodles::sam::alignment::RecordBuf::builder()
            .set_name(r.name.clone())
            .set_flags(Flags::from(r.flag))
            .set_reference_sequence_id(r.tid)
            .set_alignment_start(noodles::core::Position::try_from(r.pos as usize + 1).map_err(io::Error::other)?)
            .set_cigar(cigar)
            .set_template_length(r.tlen as i32)
            .set_sequence(Sequence::from(r.seq.clone()))
            .set_quality_scores(QualityScores::from(r.qual.clone()))
            .set_data(data);
        if let Some(q) = noodles::sam::alignment::record::MappingQuality::new(r.mapq) {
            b = b.set_mapping_quality(q);
        }
        if let Some(t) = r.mate_tid {
            b = b.set_mate_reference_sequence_id(t)
                .set_mate_alignment_start(noodles::core::Position::try_from(r.mate_pos as usize + 1).map_err(io::Error::other)?);
        }
        w.write_alignment_record(&header, &b.build())?;
    }
    w.try_finish()?;
    drop(w);
    match noodles::bam::fs::index(path)? {
        noodles::bam::Index::Bai(index) => noodles::bam::bai::fs::write(format!("{path}.bai"), &index)?,
        noodles::bam::Index::Csi(_) => return Err(io::Error::other("BAM index: expected BAI")),
    }
    Ok(())
}


/// SAM text (header and records) to any writer, in the order of `recs`
pub fn write_sam(w: &mut dyn Write, contigs: &[(String, u64)], recs: &[Rec], pg: (&str, &str), sorted: bool) -> io::Result<()> {
    writeln!(w, "@HD\tVN:1.6\tSO:{}", if sorted { "coordinate" } else { "unsorted" })?;
    for (n, l) in contigs {
        writeln!(w, "@SQ\tSN:{n}\tLN:{l}")?;
    }
    writeln!(w, "@PG\tID:{0}\tPN:{0}\tVN:{1}", pg.0, pg.1)?;
    // records are formatted in parallel chunks and written in order (same bytes)
    use rayon::prelude::*;
    for chunk in recs.chunks(1 << 16) {
        let parts: Vec<Vec<u8>> = chunk
            .par_chunks(4096)
            .map(|c| {
                let mut buf: Vec<u8> = Vec::with_capacity(c.len() * 400);
                for r in c {
                    sam_line(&mut buf, contigs, r).expect("writing to memory");
                }
                buf
            })
            .collect();
        for p in parts {
            w.write_all(&p)?;
        }
    }
    Ok(())
}

fn sam_line(w: &mut Vec<u8>, contigs: &[(String, u64)], r: &Rec) -> io::Result<()> {
    let r = r;
    let cig: String = if r.cigar.is_empty() { "*".into() } else { r.cigar.iter().map(|(n, c)| format!("{n}{c}")).collect() };
    let rnext = match r.mate_tid {
        Some(t) if t == r.tid => "=".to_string(),
        Some(t) => contigs[t].0.clone(),
        None => "*".to_string(),
    };
    let qual: String = if r.qual.is_empty() { "*".into() } else { r.qual.iter().map(|&q| (q + 33) as char).collect() };
    write!(
        w,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        String::from_utf8_lossy(&r.name),
        r.flag,
        contigs[r.tid].0,
        r.pos + 1,
        r.mapq,
        cig,
        rnext,
        if r.mate_tid.is_some() { r.mate_pos + 1 } else { 0 },
        r.tlen,
        String::from_utf8_lossy(&r.seq),
        qual
    )?;
    if r.flag & 0x4 == 0 {
        write!(w, "\tNM:i:{}", r.nm)?;
    }
    if let Some(sa) = &r.sa {
        write!(w, "\tSA:Z:{sa}")?;
    }
    writeln!(w)?;
    Ok(())
}

/// the coordinate order of the BAM output (unmapped mates sit at their partner, after it)
pub fn sort(recs: &mut [Rec]) {
    use rayon::slice::ParallelSliceMut;
    recs.par_sort_by(|a, b| (a.tid, a.pos, a.flag & 0x4, &a.name).cmp(&(b.tid, b.pos, b.flag & 0x4, &b.name)));
}
