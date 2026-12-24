//! FASTQ input (from hla-wgs and brca12-wgs src/util.rs): reading that survives I/O errors (pause,
//! reopen, skip what was delivered); the record keeps the base qualities for SAM/BAM output.
use flate2::read::MultiGzDecoder;
use std::io::{BufRead, BufReader};

/// errors that a pause cannot cure: the content itself is wrong
pub fn permanent(e: &std::io::Error) -> bool {
    matches!(e.kind(), std::io::ErrorKind::InvalidData | std::io::ErrorKind::InvalidInput)
}

fn bad(msg: String) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidData, format!("PA-E003 {msg}"))
}

pub struct Fq {
    pub name: String,
    pub seq: Vec<u8>,
    /// base qualities (phred, without the +33 offset)
    pub qual: Vec<u8>,
}

/// how often an I/O error on the input is retried (env PJALIGN_IO_RETRIES, default 6)
pub fn io_retries() -> u32 {
    crate::switch("PJALIGN_IO_RETRIES", "BRCA12_IO_RETRIES").ok().and_then(|v| v.parse().ok()).unwrap_or(6)
}

/// Test hook: env PJALIGN_TEST_IO_FAULT=N makes the first read pass fail once after N records
/// (BAM/CRAM) or pairs (FASTQ), so that the retry path can be checked without pulling a disk.
pub fn test_fault(n: u64) -> bool {
    use std::sync::atomic::{AtomicBool, Ordering};
    static FIRED: AtomicBool = AtomicBool::new(false);
    match std::env::var("PJALIGN_TEST_IO_FAULT").ok().and_then(|v| v.parse::<u64>().ok()) {
        Some(at) if n >= at && !FIRED.swap(true, Ordering::SeqCst) => true,
        _ => false,
    }
}

/// pause before retry k (1-based): 5, 10, 20, 40, 80, 160 s, at most 300 s
pub fn backoff(k: u32) -> u64 {
    if std::env::var("PJALIGN_TEST_IO_FAULT").is_ok() {
        return 1;
    }
    (5u64 << (k.saturating_sub(1)).min(6)).min(300)
}

/// next n FASTQ records (name = header up to first space, /1 /2 stripped); I/O errors are returned
pub fn read_fq_res(r: &mut dyn BufRead, n: usize) -> std::io::Result<Vec<Fq>> {
    let mut out = Vec::with_capacity(n);
    read_fq_into(r, n, &mut out)?;
    Ok(out)
}

/// read_fq_res into the records of an earlier batch: their buffers are filled again in place, so a
/// run allocates its records once instead of three buffers per read (and frees none until the end)
pub fn read_fq_into(r: &mut dyn BufRead, n: usize, out: &mut Vec<Fq>) -> std::io::Result<()> {
    let (mut hd, mut plus) = (Vec::new(), Vec::new());
    let chomp = |x: &mut Vec<u8>| {
        while x.last().is_some_and(|c| *c == b'\n' || *c == b'\r') {
            x.pop();
        }
    };
    let mut k = 0usize;
    let res = (|| {
        while k < n {
            hd.clear();
            if r.read_until(b'\n', &mut hd)? == 0 {
                return Ok(());
            }
            chomp(&mut hd);
            if hd.first() != Some(&b'@') {
                return Err(bad(format!("not a FASTQ file: record {} does not start with '@'", k + 1)));
            }
            if k == out.len() {
                out.push(Fq { name: String::new(), seq: Vec::new(), qual: Vec::new() });
            }
            let f = &mut out[k];
            let trunc = || bad(format!("FASTQ ends in the middle of a record (record {}); the file is truncated", k + 1));
            f.seq.clear();
            if r.read_until(b'\n', &mut f.seq)? == 0 {
                return Err(trunc());
            }
            chomp(&mut f.seq);
            plus.clear();
            if r.read_until(b'\n', &mut plus)? == 0 {
                return Err(trunc());
            }
            f.qual.clear();
            if r.read_until(b'\n', &mut f.qual)? == 0 {
                return Err(trunc());
            }
            chomp(&mut f.qual);
            if plus.first() != Some(&b'+') {
                return Err(bad(format!("not a FASTQ record (record {}): the third line must start with '+'", k + 1)));
            }
            let h = &hd[1..];
            let e = h.iter().position(|&c| c == b' ' || c == b'\t').unwrap_or(h.len());
            let mut nm = &h[..e];
            if nm.len() > 2 && nm[nm.len() - 2] == b'/' {
                nm = &nm[..nm.len() - 2];
            }
            f.seq.make_ascii_uppercase();
            f.qual.iter_mut().for_each(|q| *q = q.saturating_sub(33));
            if f.qual.len() != f.seq.len() {
                return Err(bad(format!("FASTQ record {}: sequence and quality have different lengths", k + 1)));
            }
            f.name.clear();
            match std::str::from_utf8(nm) {
                Ok(v) => f.name.push_str(v),
                Err(_) => f.name.push_str(&String::from_utf8_lossy(nm)),
            }
            k += 1;
        }
        Ok(())
    })();
    out.truncate(k);
    res
}

/// open_reader that reports a missing or unreadable file instead of aborting
/// (gzip is recognised by its magic bytes, whatever the file is called)
pub fn try_open_reader(p: &str) -> std::io::Result<Box<dyn BufRead + Send>> {
    let mut f = BufReader::with_capacity(1 << 20, std::fs::File::open(p)?);
    let gz = f.fill_buf()?.starts_with(&[0x1f, 0x8b]);
    Ok(if gz { Box::new(BufReader::with_capacity(1 << 20, MultiGzDecoder::new(f))) } else { Box::new(f) })
}

/// Paired FASTQ reader that survives I/O errors: after a pause both files are reopened and the
/// records already delivered are skipped, so the caller sees the same sequence of batches as
/// in an uninterrupted read.
pub struct PairedFq {
    paths: [String; 2],
    rd: Option<[Box<dyn BufRead + Send>; 2]>,
    done: u64,
}

impl PairedFq {
    pub fn new(r1: &str, r2: &str) -> Self {
        PairedFq { paths: [r1.to_string(), r2.to_string()], rd: None, done: 0 }
    }

    fn try_batch_into(&mut self, n: usize, b1: &mut Vec<Fq>, b2: &mut Vec<Fq>) -> std::io::Result<()> {
        if self.rd.is_none() {
            let mut a = try_open_reader(&self.paths[0])?;
            let mut b = try_open_reader(&self.paths[1])?;
            let mut left = self.done;
            while left > 0 {
                let k = left.min(50_000) as usize;
                let (x, y) = (read_fq_res(&mut *a, k)?, read_fq_res(&mut *b, k)?);
                if x.len() != k || y.len() != k {
                    return Err(std::io::Error::other("input shorter than before the I/O error"));
                }
                left -= k as u64;
            }
            self.rd = Some([a, b]);
        }
        let [a, b] = self.rd.as_mut().unwrap();
        // R1 and R2 are decompressed side by side (gzip cannot be split; one thread per file halves
        // the reading time: 10.9 million pairs 31.5 s -> see CHANGELOG). Same records as before.
        let (r1, r2) = std::thread::scope(|sc| {
            let h = sc.spawn(|| read_fq_into(&mut **b, n, b2));
            let r1 = read_fq_into(&mut **a, n, b1);
            (r1, h.join().unwrap_or_else(|_| Err(std::io::Error::other("R2 reader failed"))))
        });
        r1?;
        r2?;
        if b1.len() != b2.len() {
            return Err(bad(format!("R1 and R2 hold different numbers of reads (after {} pairs)", self.done + b1.len().min(b2.len()) as u64)));
        }
        self.done += b1.len() as u64;
        if test_fault(self.done) {
            self.done -= b1.len() as u64;
            return Err(std::io::Error::other("injected test fault (PJALIGN_TEST_IO_FAULT)"));
        }
        Ok(())
    }

    /// next batch of up to n pairs; empty at the end of the input. A short I/O error (a disconnecting
    /// drive) is bridged by reopening both files; wrong content or giving up is returned as an error.
    pub fn batch(&mut self, n: usize) -> std::io::Result<(Vec<Fq>, Vec<Fq>)> {
        let (mut b1, mut b2) = (Vec::with_capacity(n), Vec::with_capacity(n));
        self.batch_into(n, &mut b1, &mut b2)?;
        Ok((b1, b2))
    }

    /// batch() into the records of an earlier batch (their buffers are reused)
    pub fn batch_into(&mut self, n: usize, b1: &mut Vec<Fq>, b2: &mut Vec<Fq>) -> std::io::Result<()> {
        let tries = io_retries();
        let mut attempt = 0;
        loop {
            match self.try_batch_into(n, b1, b2) {
                Ok(()) => return Ok(()),
                Err(e) => {
                    if permanent(&e) || e.kind() == std::io::ErrorKind::UnexpectedEof {
                        return Err(std::io::Error::new(e.kind(), format!("{} / {}: {e}", self.paths[0], self.paths[1])));
                    }
                    self.rd = None;
                    attempt += 1;
                    if attempt > tries {
                        return Err(std::io::Error::other(format!("PA-E004 {}: {e} (gave up after {tries} retries)", self.paths[0])));
                    }
                    let wait = backoff(attempt);
                    eprintln!("pjalign: {}: I/O error after {} pairs: {e}; retry {attempt}/{tries} in {wait}s", self.paths[0], self.done);
                    std::thread::sleep(std::time::Duration::from_secs(wait));
                }
            }
        }
    }

    /// pairs delivered so far
    pub fn pairs(&self) -> u64 {
        self.done
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Read, Write};

    #[test]
    fn gzip_is_recognised_by_its_content_not_its_name() {
        let dir = std::env::temp_dir().join(format!("pjalign-gz-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let text = b"@r1\nACGT\n+\nIIII\n";
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        gz.write_all(text).unwrap();
        let gz = gz.finish().unwrap();
        for (name, bytes) in [("R1.FASTQ.GZ", &gz[..]), ("r1.fq", &gz[..]), ("plain.fastq.gz", &text[..]), ("plain.fq", &text[..])] {
            let p = dir.join(name);
            std::fs::write(&p, bytes).unwrap();
            let mut out = Vec::new();
            try_open_reader(p.to_str().unwrap()).unwrap().read_to_end(&mut out).unwrap();
            assert_eq!(out, text, "{name}");
        }
        std::fs::remove_dir_all(&dir).ok();
    }
}
