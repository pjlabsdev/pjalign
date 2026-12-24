//! pjalign: own short-read aligner in Rust (PJ Labs).
//!
//! - [`aln`]: the aligner core, reads against a panel of sequences: exact k-mer anchors, chaining,
//!   alignment with two-piece affine gap costs, minimap2 presets (sr, hifi, asm5, asm10).
//! - [`targeted`]: whole-genome read pairs aligned to target regions of a reference, with a read
//!   filter of genome-unique 31-mers, decoys for paralogous loci, mate rescue and minimap2-style MAPQ.
//! - [`genome`]: minimizer index of the whole reference; unsure pairs that fit elsewhere better are left out.
//! - [`sam`]: records, duplicate marking, SAM and BAM output.
//! - [`fastq`]: paired FASTQ input that survives I/O errors.
//!
//! The result does not depend on the processor or the number of threads.
pub mod aln;
pub mod fastq;
pub mod genome;
pub mod haps;
pub mod sam;
pub mod targeted;

/// version of the crate, also written to the @PG line
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// A switch from the environment: the `PJALIGN_*` name first, then the name it had in hla-wgs or
/// brca12-wgs, so that scripts written for those tools keep working.
pub(crate) fn switch(name: &str, old: &str) -> Result<String, std::env::VarError> {
    std::env::var(name).or_else(|_| std::env::var(old))
}
