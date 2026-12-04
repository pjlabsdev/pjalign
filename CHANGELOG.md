# Changelog

## Unreleased

- MAPQ through the pair: a read without genome-unique 31-mers of its own (inside a repeat of the
  gene) keeps its pair MAPQ when it forms a proper pair with a fully aligned mate that has them, as
  minimap2 decides through the pair. Simulated chr13 + chr17, BRCA1/2 (45,326 reads): correct with
  MAPQ >= 20 99.312 % -> 99.881 % (306 -> 48 below 20), wrong with MAPQ >= 20 0 -> 0, reads from
  elsewhere in the genes with MAPQ >= 20 0 -> 0. `PJALIGN_PAIRUNIQ=0` gives the old output byte for byte.
- MAPQ formula of minimap2 as it is (second-best score and competing chain as a product, squared,
  log of the score in matches), only for alignments with at least 96 % identity; below that the
  cautious earlier formula stays, since the read may come from a copy outside the panel. Same set:
  correct with MAPQ >= 20 99.881 % -> 99.974 %, confidently wrong 0 -> 0, reads from elsewhere in
  the genes with MAPQ >= 20 0 -> 0 (2 without the identity limit). `PJALIGN_MAPQ2=0`: as before.
- Read filter also with panel-complete 31-mers (2 to 20 copies in the genome, all inside targets or
  decoys): such reads can be judged by the alignment. Not aligned 6 -> 4 of 45,326.
  `PJALIGN_COMPLETE=0`: genome-unique 31-mers only. The scan writes `REF.pjalign-kmers.complete`.
- Targeted mode aligns only chains of at least half the best chain's score (`PJALIGN_CHAIN_RATIO`,
  0 = all as before). Whole GRCh38, MHC + KIR + LPA + BRCA1/2, 10.9 million simulated pairs,
  4 threads: 266 s -> 157 s (median of 3); of 1,254,426 resolvable reads placed correctly
  1,250,067 -> 1,250,066, confidently wrong 3 -> 5, reads from elsewhere with MAPQ >= 20 29 -> 31.
- Tempo, same output byte for byte: R1 and R2 are decompressed in two threads, gzip with the
  pure-Rust zlib-rs (reading 10.9 million pairs 31.5 s -> 16.7 s); chain backtracking takes anchors
  from a heap instead of sorting all of them (157 s -> 142 s).
- pjalign-validate `resolve`: reads whose origin has a copy within 2 bases where some tool placed
  them cannot be placed by any aligner; `eval --exclude` leaves them out (13,604 of 1,268,030 in
  the whole-genome set, mostly LPA KIV-2 and MHC duplications).

## 0.1.0 (not released yet)

First version as a crate of its own. The aligner began in hla-wgs (`src/aln.rs`, where it replaced
minimap2 for the HLA panel) and was carried on in brca12-wgs (`src/aln.rs`, `src/aln_props.rs` and the
paired part of `src/fastq.rs`, main 81a3375), where it replaced minimap2 for whole-genome read pairs.

- Library `pjalign` with the modules `aln` (aligner core), `targeted` (targets, genome scan, decoys,
  read filter, pairing, mate rescue, MAPQ), `sam` (records, duplicate marking, SAM and BAM output)
  and `fastq` (paired input that survives I/O errors).
- Command line `pjalign map` (targeted mode with `--regions`, panel mode with `--panel`; SAM or BAM
  with index), `pjalign index` (genome scan ahead of time), `pjalign faidx`.
- `pjalign-validate`: read simulator with known origin, evaluation of placement and mapping
  quality inside the regions, timing (wall, CPU, peak memory), tables for README and paper.
- Same output as brca12-wgs 81a3375: on 1,339,399 simulated pairs (chr13 + chr17, BRCA1/BRCA2 and
  the exon CNV control windows) all 47,743 BAM records are identical byte for byte.
- Switches now carry the prefix `PJALIGN_`; the old names (`HLA_*`, `BRCA12_*`) still work.
- Error codes `PA-E001` to `PA-E006`, `PA-E099` (see docs/fehlercodes.md).
