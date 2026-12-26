# Changelog

## Unreleased

- A read stays sure although its mate is not aligned, or by less than half, when it has 20 61-mers of its
  own that nothing outside the targets has (`PJALIGN_SOLO61`): the mate can lie in a sequence that the
  reference lacks. The score that the haplotypes add no longer counts in the lead over places outside the
  targets (`PJALIGN_G_LEAD_RAISE`), as haplotypes are known for the targets alone. Pairs with 61 or fewer
  such 61-mers are compared with the whole genome (`PJALIGN_G_FEW61` 30 -> 62, `PJALIGN_HAPS_CHECK`
  61 -> 62). Counted by both ends, the hard set by the start:

  | set | | correct, MAPQ >= 20 | confidently wrong | from elsewhere, MAPQ >= 20 |
  |---|---|---|---|---|
  | HG002 | `--variants` | 1,221,304 -> 1,221,225 | 305 -> 301 | 0 |
  | | without | 1,218,138 -> 1,218,554 | 1,704 -> 1,709 | 0 |
  | CHM13 | `--variants` | 1,217,769 -> 1,217,902 | 292 -> 288 | 6 -> 0 |
  | | without | 1,212,402 -> 1,212,830 | 2,249 -> 2,254 | 4 -> 0 |
  | hard set | `--variants` | 1,245,261 -> 1,245,235 | 2 | 0 |
  | | without | 1,248,448 -> 1,248,430 | 7 | 0 |

  Without `--variants` 7 (HG002) and 6 (CHM13) more reads are not aligned. BRCA1/2 set: same counts. Reads
  of six GIAB genomes at BRCA1/2: 3,337 of 327,531 newly sure, all at the place BWA gives them. CPU time
  (quarter of the HG002 set, best of 3): +3 % with `--variants`, +20 % without.
- Less CPU time, output byte-identical on all sets below and on the BRCA1/2 set. Places in the whole genome
  are scored 16 at a time (AVX2, NEON, or portable code), their anchors are sorted by radix, and read ends
  that several haplotypes share are extended once. CPU seconds (user, 4 threads, one run each on a cloud
  machine whose times vary by 10 % and more):

  | set | with `--variants` (ten people) | without |
  |---|---|---|
  | HG002 | 559 -> 511 | 298 -> 274 |
  | CHM13 | 546 -> 481 | 321 -> 290 |
  | hard set | 380 -> 344 | 281 -> 248 |

  With the ten people `--variants` takes 39 to 87 % more CPU time than without, depending on the set.
- The haplotype file of the measurements (alternate contigs and ten people) can be downloaded: release
  `haplotypes-1`.
- `--variants`: the prepared haplotypes are kept in `REF.pjalign-kmers.haplotypes`, with a checksum of the
  variants, the regions and the reference. Start with the alternate contigs and the ten people from the
  second run on 40 -> 4 s, HG002 set (10.6 million pairs, 4 threads) 174 -> 139 s; output byte-identical.
- A read in a tandem repeat often fits as well some copies of the unit further. The lead over the best
  such place, with both ends more than 20 bases off and at most 600 bases away, now limits the MAPQ
  (`PJALIGN_SHIFT_DIV`: scores per 6 of MAPQ, 8 with `--variants`, 4 without; 0: off). Counted by both ends,
  the hard set by the start; `--variants` with the alternate contigs and the ten people:

  | set | | correct, MAPQ >= 20 | confidently wrong | minimap2: correct | wrong |
  |---|---|---|---|---|---|
  | HG002 | `--variants` | 1,221,800 -> 1,221,304 | 524 -> 305 | 1,218,089 | 2,107 |
  | | without | 1,218,333 -> 1,218,138 | 1,774 -> 1,704 | | |
  | CHM13 | `--variants` | 1,218,193 -> 1,217,769 | 537 -> 292 | 1,212,809 | 2,632 |
  | | without | 1,212,520 -> 1,212,402 | 2,324 -> 2,249 | | |
  | hard set | `--variants` | 1,245,633 -> 1,245,261 | 4 -> 2 | 1,247,419 | 46 |
  | | without | 1,248,667 -> 1,248,448 | 9 -> 7 | | |

  With 4 and `--variants`: 352 and 357 wrong ones on HG002 and CHM13, 193 and 207 more correct ones.
  Placement is unchanged, only MAPQ. BRCA1/2 set identical.
- More haplotypes for `--variants`: docs/befehle.md and validation/haplotypes_hprc.tsv give the stretches
  of ten people of the Human Pangenome Reference Consortium (neither HG002 nor CHM13 is among them) to add
  to the alternate contigs of GRCh38. The code is unchanged but for this: the file may be gzip. Counted by
  both ends, the hard set by the start:

  | set | haplotypes | correct, MAPQ >= 20 | confidently wrong | not aligned | from elsewhere, MAPQ >= 20 |
  |---|---|---|---|---|---|
  | HG002 | alternate contigs | 1,219,751 | 769 | 919 | 0 |
  | | and ten people | 1,221,800 | 524 | 550 | 0 |
  | | and 26 people | 1,221,110 | 529 | 555 | 0 |
  | | minimap2 | 1,218,089 | 2,107 | 719 | 0 |
  | CHM13 | alternate contigs | 1,218,342 | 676 | 942 | 4 |
  | | and ten people | 1,218,193 | 537 | 864 | 6 |
  | | and 26 people | 1,217,837 | 553 | 850 | 6 |
  | | minimap2 | 1,212,809 | 2,632 | 1,307 | 1 |
  | hard set | alternate contigs | 1,246,412 | 8 | 145 | 0 |
  | | and ten people | 1,245,633 | 4 | 140 | 0 |
  | | minimap2 | 1,247,419 | 46 | 110 | 3 |

- `pjalign-validate simulate --ends` and `eval --ends`: reads of an assembled genome are judged by both
  ends, not by the start alone (validation/README.md). About half of the confident errors of pjalign on
  the two real genomes were reads whose clipped start lies in an insertion; their aligned bases are at the
  right place. Same reads and alignments, both ways to count:

  | set | tool | confidently wrong, start | both ends | correct, MAPQ >= 20, both ends |
  |---|---|---|---|---|
  | HG002 | `--variants` | 1,485 | 769 | 1,219,751 |
  | | without | 2,546 | 1,774 | 1,218,333 |
  | | minimap2 | 2,971 | 2,107 | 1,218,089 |
  | CHM13 | `--variants` | 1,458 | 676 | 1,218,342 |
  | | without | 3,109 | 2,324 | 1,212,520 |
  | | minimap2 | 3,518 | 2,632 | 1,212,809 |

- A pair that fits a place outside the targets better as a whole is no longer always left out. If one
  mate clearly belongs to the targets, it is kept alone: its partner then lies in a sequence that the
  reference lacks, such as an inserted repeat. The mate needs two thirds of the full score, 20 61-mers of
  the targets alone and a lead of 40 over its places outside (`PJALIGN_G_ALONE`, 40, 0: off;
  `PJALIGN_G_ALONE_MIN`, 100; `PJALIGN_G_ALONE61`, 20). `PJALIGN_G_ALONE_MQ=0` gives it MAPQ 0.

  | set | not aligned | correct, MAPQ >= 20 | confidently wrong |
  |---|---|---|---|
  | HG002, `--variants` | 950 -> 919 | +26 | 1,485 |
  | HG002 | 3,624 -> 3,591 | +33 | 2,546 |
  | CHM13, `--variants` | 971 -> 942 | +28 | 1,458 |
  | CHM13 | 5,121 -> 5,075 | +46 | 3,109 |

  No new confidently wrong read and none from elsewhere on any set; the hard set (`--variants`) is
  unchanged. Half of the full score is enough for 22 more HG002 reads, but on CHM13 it adds two
  confidently wrong ones.
- `--variants`: the larger lead for a place that only the haplotypes prefer is now also asked for when
  the targets themselves fit the pair equally well elsewhere, or up to 10 points worse
  (`PJALIGN_HAPS_NEAR`, 11; 0: only better, as before). Set on HG002, checked on CHM13:

  | set, `--variants` | correct, MAPQ >= 20 | confidently wrong | minimap2: correct | wrong |
  |---|---|---|---|---|
  | HG002 | 1,219,656 -> 1,219,009 | 1,681 -> 1,485 | 1,217,225 | 2,971 |
  | CHM13 | 1,218,250 -> 1,217,532 | 1,637 -> 1,458 | 1,211,923 | 3,518 |
  | hard set | 1,247,035 -> 1,246,412 | 9 -> 8 | 1,247,419 | 46 |

  21 takes 129 more wrong ones on HG002 but costs 1,161 correct ones. Reads from elsewhere and not
  aligned ones unchanged; without `--variants` nothing changes.
- `--variants`: the haplotypes are prepared on all cores, with a leaner table of known stretches. Start
  with the MHC, KIR, LPA and BRCA regions 23 -> 12 s (4 threads), HG002 set 140 -> 125 s wall, same
  output. The extra CPU time of `--variants` is 60 to 80 % (2 alternating runs), not +50 % as noted for
  the first version.
- Fewer confidently wrong reads with `--variants`, checked on a second genome (CHM13, below):
  - The same haplotype sequence can lie at two places, as on a haplotype without the genes between two
    copies. It counted at the first one only; now at each.
  - A place that only the haplotypes prefer, while the targets themselves fit the pair better
    elsewhere, needs a lead of 45 points for MAPQ 20 (`PJALIGN_HAPS_DIV`, 14).
- The lead over the best place outside the targets limits the MAPQ as the lead inside them does, and a
  proper pair there counts its bonus against two mates apart (`PJALIGN_G_LEAD=0`: off).
- All reads of the regions. Nothing was set on CHM13 except the rule for places outside the targets,
  which came from five pairs of an L1 copy 4 kb beyond a region.

  | set | version | correct, MAPQ >= 20 | confidently wrong | not aligned | from elsewhere, MAPQ >= 20 | < 20 |
  |---|---|---|---|---|---|---|
  | HG002, 1,247,376 reads | `--variants` | 1,219,656 | 1,681 | 950 | 0 | 122 |
  | | without | 1,217,528 | 2,546 | 3,624 | 0 | 71 |
  | | minimap2 | 1,217,225 | 2,971 | 719 | 0 | 33 |
  | CHM13, 1,244,869 reads | `--variants` | 1,218,250 | 1,637 | 971 | 4 | 126 |
  | | without | 1,211,689 | 3,109 | 5,121 | 4 | 85 |
  | | minimap2 | 1,211,923 | 3,518 | 1,307 | 1 | 56 |
  | hard set, 1,268,030 reads | `--variants` | 1,247,035 | 9 | 145 | 0 | 40 |
  | | without | 1,248,667 | 9 | 169 | 0 | 24 |
  | | minimap2 | 1,247,419 | 46 | 110 | 3 | 20 |

  The hard set is simulated from the reference, where other haplotypes can only add doubt. BRCA1/2
  unchanged.
- `--variants FILE.fa`: known haplotypes of the regions (docs/befehle.md). They serve the read filter
  (a read of an allele far from the reference had no 31-mers of the regions and was left out) and the
  choice between copies: the score of a pair on a haplotype counts for the place of the reference that
  the haplotype lies on (src/haps.rs). A place that a haplotype gave is compared with the whole genome,
  up to 20,000 copies of a minimizer, and needs 61-mers that nothing outside the regions has. CPU
  +60 to 80 % (`PJALIGN_HAPS=0`: filter only).
- MAPQ of a mate: limited by the lead of its pair over the next pair that places this mate elsewhere
  (`PJALIGN_MATE_CAP=0`: off). A mate kept its own high MAPQ although the pair as a whole fitted
  another copy as well. For pairs with more than one difference to their place (with `--variants`:
  any), a lead of one mismatch no longer reaches MAPQ 20 (`PJALIGN_MATE_DIV`, `PJALIGN_MATE_CLEAN`).
- Both together, all reads of the regions, `--variants` with the alternate contigs of GRCh38 for chr6
  and chr19 (59 contigs). The limits were chosen on the HG002 set, one person; a second genome is
  still to be checked. None of the alternate contigs comes from HG002.

  | set | version | correct, MAPQ >= 20 | confidently wrong | not aligned | from elsewhere, MAPQ >= 20 | < 20 |
  |---|---|---|---|---|---|---|
  | HG002, 1,247,376 reads | before | 1,218,383 | 3,047 | 3,624 | 0 | 71 |
  | | now | 1,217,625 | 2,549 | 3,624 | 0 | 71 |
  | | now, `--variants` | 1,220,288 | 1,923 | 952 | 0 | 112 |
  | | minimap2 | 1,217,225 | 2,971 | 719 | 0 | 33 |
  | hard set, 1,268,030 reads | before | 1,249,635 | 12 | 169 | 2 | |
  | | now | 1,248,698 | 9 | 169 | 0 | 24 |
  | | now, `--variants` | 1,247,501 | 9 | 146 | 0 | 36 |
  | | minimap2 | 1,247,419 | 46 | 110 | 3 | 20 |

  BRCA1/2 set unchanged (45,324 of 45,326 correct with MAPQ >= 20). Of the 3,086 confidently wrong
  reads of HG002 before this change (`--variants` for the filter only), about 2,500 fit the wrong place
  of this reference better than the true one, about 480 differ only in the position of an indel in a
  short repeat, and 104 fitted the true place as well or better.
- Whole-genome check gives MAPQ back: a proper pair without 31-mers that only the targets have got
  MAPQ 0, also when the look at the whole genome showed its place ahead of every other. Such a pair
  now keeps the MAPQ of its scores when it leads the best place outside the targets by 20 points
  (`PJALIGN_G_LIFT`, 0 = off; `PJALIGN_G_LIFT61`, 20, for pairs with 61-mers of places outside).
  Correct with MAPQ >= 20, all reads of the regions: hard set 1,247,858 -> 1,249,635 (confidently
  wrong 12, from elsewhere 2, unchanged), second set (seed 7) 1,247,552 -> 1,249,341 (19 and 2,
  unchanged), BRCA1/2 set 45,322 -> 45,324 of 45,326, HG002 set (below) 1,213,123 -> 1,218,383
  (minimap2 1,217,225). There, confidently wrong 3,016 -> 3,047 (minimap2 2,971), by more than 1,000
  bases 2,062 -> 2,069 (1,877): most of the added ones lie 20 to 60 bases off in short tandem
  repeats. A limit of 10 gives 319 more correct reads on HG002, but also two pairs of copies
  elsewhere. No measurable cost. Measured, not taken: `PJALIGN_PAIR_MQ=9`, 903 more correct but 161
  more confidently wrong on the hard set.
- `pjalign-validate simulate HAPLOTYPE.fa --chain REF_to_HAPLOTYPE.chain.gz` draws reads from an
  assembled genome of a person and lifts their origin to the reference; `eval --tol N` sets the
  distance that counts as correct (20). HG002 (T2T v1.1, both haplotypes, 1,247,376 reads of the
  regions): pjalign leaves 3,624 reads unaligned, minimap2 719. Most of them come from alleles of
  the MHC that differ too much from the reference to pass the read filter. The sets simulated from
  the reference do not show this.
- Pairs with k-mers that only the targets have are aligned again without the anchor limit when a mate
  finds no place (`PJALIGN_UNIQ_OCC`, 5000 hits, 0 = off): in a tandem repeat of the MHC
  (chr6:31,427,700-31,428,200) every k-mer lies over the limit of 50. Hard set, all 1,268,030 reads:
  not aligned 190 -> 169 (minimap2 110; 104 of ours are reads that minimap2 places at a wrong place
  outside the regions, see below), correct with MAPQ >= 20 1,247,841 -> 1,247,858, everything else
  unchanged; 5,167 pairs tried again, CPU +2 % (mean of 4 alternating runs). Measured, not taken:
  second try from 60 instead of 80 target 31-mers (`PJALIGN_EMPTY_T=60`) 155 not aligned at +12 %
  CPU; with `PJALIGN_ALIGN_SUM_LO=90 PJALIGN_ALIGN_LO_DM=25` 147 at +25 %. Of the 31 pairs that only
  minimap2 placed right, 13 tie with 6 to 8 equal copies outside the targets.

- Whole-genome check: a pair that stays although a place outside the targets fits it as well gets
  MAPQ 0 (`PJALIGN_G_CAP=0`, -1 = off), and confident pairs with a difference to the targets and
  fewer than 30 61-mers of the targets alone are checked too (`PJALIGN_G_FEW61`, 0 = off). Hard set,
  all 1,268,030 reads, no exclusion list: from elsewhere with MAPQ >= 20 5 -> 2 (minimap2 3),
  correct with MAPQ >= 20 1,247,848 -> 1,247,841 (minimap2 1,247,419), from elsewhere with
  MAPQ < 20 21 -> 22 (minimap2 20), the rest unchanged; CPU about 10 % more. The gain is two pairs
  from this set, so it is small evidence. 62 instead of 30: same output, 45 % more CPU; 15: 4 from
  elsewhere; checking every pair (`PJALIGN_G_MQ=61`): same 2, five times the CPU. BRCA1/2 set
  unchanged.
- Correction to the numbers further down: "not aligned" and "from elsewhere" leave out 13,612 reads
  of the regions (`eval --exclude`, reads with a copy within 2 bases). Over all reads pjalign leaves
  190 unaligned and minimap2 110. minimap2 places the 104 extra ones of the excluded reads outside
  the regions, at a wrong place.

- Whole-genome check: of the candidate places only the first 16 (second tries) or 128 of each kind
  (inside, outside the targets) are scored; candidates below that count of their kind are dropped
  before the stable sort (`PJALIGN_CANDS_TRIM`, 0 = sort all, up to 100,000 for a pair in an L1).
  Same order of the scored ones, same output; checks of second tries 7.2 -> 6.7 s.

- Mate rescue: the window index holds only the k-mers of the mate and its reverse complement (the
  only ones the mapping looks up), found by one scan of the window against a small table of them
  (`PJALIGN_SMALL_FOR`, 0 = all k-mers of the window). Same positions per k-mer, same output;
  12 -> 6 us per window (199,000 windows on the hard set).

- FASTQ input: batches whose pairs are done go back to the reader, which fills their records again
  in place (`PJALIGN_FQ_REUSE`, 0 = new records for every batch). Three allocations per read and
  their frees across threads are gone; same output, hard set wall 42 -> 38 s, CPU about 5 % less
  (memory +130 MB).

- Test against the genome outside the panel: the fallback count (more 61-mers elsewhere than at the
  place) reuses the lookups of the share test and looks up only the rest, fetched ahead
  (`PJALIGN_MARGIN_REUSE`, 0 = second pass over all 61-mers without prefetch). Same output.

- Extension of read ends: each anti-diagonal is computed in whole blocks of 16 cells (the cells past
  its end go into padding and are set back afterwards), so the loop runs fully in vector registers
  without a scalar remainder (`PJALIGN_EXT_CHUNK`, 0 = old loop). Same cells and output; time in
  the extension on the hard set 28.2 -> 22.9 s.

- Panel mode no longer keeps the per-thread memo of small alignments (`PJALIGN_DP_SMALL=1` keeps
  it): reads rarely repeat an alignment, and hashing both sequences cost more than it saved. Same
  output, about 2 % less CPU.

- Mate rescue: the small index of the 2 kb window beside the partner is filled directly (count
  the positions of each k-mer in its table slot, then place them) instead of sorting all k-mers by
  hash (`PJALIGN_SMALL_DIRECT`, 0 = old way). The same positions in the same order for every k-mer,
  same output on both validation sets, about 5 % less CPU.

- The two large caches are built in parts, so that a computer with 16 GB builds them without
  swapping: the 61-mer filter of the genome outside the panel in `PJALIGN_BLOOM_PASSES` (8) passes
  over parts of its words, each written straight to the cache file (before: the whole 2 GB filter
  under random writes plus a second copy for writing; on a Mac with 16 GB this thrashed in the
  memory compressor for hours), the whole-genome index in `PJALIGN_GENOME_PASSES` (4) passes over
  parts of its buckets (before: about 7 GB of minimizers at once). The reference is read once per
  pass. Both cache files are byte for byte the same as before.

- Read filter: every 16th 31-mer of a read is looked up first (`PJALIGN_SCREEN_SKIP`, 1 = off); a
  read without a target bit among them (most reads come from elsewhere) is left out without the
  rest of the lookups. Same output on both validation sets (8 and 16; 24 loses 2 reads), about 8 % less CPU.

- Filter of the genome's 61-mers outside the panel in blocks of one cache line (all three bits of
  a 61-mer in one 512-bit block, `PJALIGN_BLOOM_BLOCK`, 0 = the old filter): one memory access per
  lookup instead of three. New cache file REF.<suffix>.bloom61b (2 GB, built once in about 7 min
  on 4 threads). About 7 % less CPU; correct with MAPQ >= 20 1,247,788 -> 1,247,786, all other
  counts unchanged.

- Second try of empty cheap-pass pairs: a pair whose records fall short of a perfect fit by more
  than `PJALIGN_EMPTY_SMIN` (40) points (a mismatch costs 10, a clipped base 2) is left out without
  the whole-genome check, and so is one whose place in the targets scores that far below a perfect
  fit (reads of other copies of a repeat differ by a few per cent; those of the target copy fit it
  nearly perfectly): 85 % of these checks are saved. The second try then starts at 80 target
  31-mers per mate (`PJALIGN_EMPTY_T`, was 100) with an anchor limit of 150 (`PJALIGN_EMPTY_OCC`,
  was 300) and 2 chains (`PJALIGN_EMPTY_CHAINS`, was 5).
- Cheap pass: a pair with at least 110 target 31-mers together (`PJALIGN_ALIGN_SUM_LO`, 0 = off;
  each mate at least `PJALIGN_ALIGN_SUM_MIN`) and no more decoy than target 31-mers per mate
  (`PJALIGN_ALIGN_LO_DM`, 0) is aligned as well, with one chain (`PJALIGN_ALIGN_LO_CHAINS`): mates
  with a few sequencing errors in a repeat-rich stretch, where each error costs up to 31 target
  31-mers.
- Both: not aligned 101 -> 86 (minimap2 110); wrong, wrong with MAPQ < 20 and reads from elsewhere
  unchanged (1, 38, 5); about 4 % more CPU (A/B in one run, twice). Measured on the way: second
  try from 60 target 31-mers and `PJALIGN_ALIGN_LO_DM` 25: 74 not aligned but 20 % more CPU; from
  100: 93 at equal CPU.
- Whole-genome check: places by count of minimizers through a counting sort over the diagonal
  order (same output).
- 61-mer tests against the rest of the genome: the filter words of the next 8 61-mers are fetched
  from memory ahead; the test for genome-unique 61-mers of the targets fetches the panel words of
  all 61-mers, then the genome words of those in the panel, before reading them (same output,
  about 2 % less CPU).
- Whole-genome check: when no place at all was found (every minimizer of both mates over the copy
  limit, a young L1), one more tier with all minimizers of the index (`PJALIGN_G_BLIND`, 20000,
  0 = off). Reads from elsewhere with MAPQ < 20 7 -> 5.
- A pair of the cheap pass without any record whose mates are both (nearly) wholly target 31-mers
  (`PJALIGN_EMPTY_T`, 100) is aligned once more with an anchor limit of `PJALIGN_EMPTY_OCC` (300,
  0 = off) and `PJALIGN_EMPTY_CHAINS` (5) chains: the limit hid the target copy of repeats with many
  decoy copies. Such a pair stays only when the whole-genome check, with all minimizers
  (`PJALIGN_EMPTY_GOCC`), finds places outside and its place in the targets beats them by
  `PJALIGN_EMPTY_MARGIN` (10) points. Not aligned 103 -> 101, reads from elsewhere unchanged,
  0.5-3 % more CPU. 80 target 31-mers: 96 but 13 % more CPU; without the extra tier and margin
  reads from elsewhere rose to 67. The second try chains only the targets (`PJALIGN_EMPTY_ONLY`)
  and its check scores 16 places per side (`PJALIGN_EMPTY_CANDS`; 4 lets reads from elsewhere
  in): with 80 target 31-mers then 94 not aligned, 60: 86, but still 14-25 % more CPU.
- Whole-genome check: a pair tied between its place in the targets and places outside (also by
  base quality) is left out from 6 equal places outside on (`PJALIGN_G_TIE_K`, was 80): reads from
  elsewhere with MAPQ < 20 62 -> 7, wrong with MAPQ < 20 40 -> 38, not aligned 74 -> 103 (minimap2:
  8, 216, 110), so every number of the hard set is now better than minimap2's. 80 keeps the
  previous output; 8: 14 / 87; 3: 5 / 118; 1: 2 / 170.
- Extension in 16-bit lanes where that is exact (lengths and costs keep every value far from the
  16-bit limits, see `fits16`; `PJALIGN_EXT16=0` off): twice the cells per instruction, same output
  (self-checks against the row-wise version pass). Extension 38 -> 25 CPU-s on the hard set, run
  about 8-12 % less CPU in A/B.
- Duplicate marking in parallel (records grouped by a sorted name order instead of hash maps of
  copied names), and the records and indexes are not freed before the process ends: same output,
  about 2 s less wall time at the end of a run on the hard set.
- A small index (under 256 kb, such as the window of a mate rescue) is built in the calling
  thread instead of split over the thread pool (`PJALIGN_SMALL_INDEX`, bytes): same output,
  about 4 % less CPU in A/B.
- Faster whole-genome check, same output: where the band lies inside the reference window, a row
  of the banded scoring is computed elementwise and the gaps in the read in one short scan
  (scoring 21.8 -> 13.8 CPU-s, run 211 -> 191 CPU-s in A/B).
- Faster whole-genome check, same output: the banded score is the ungapped one on the diagonal
  where no gap and no other diagonal can reach it (`PJALIGN_G_FAST=0` off), and each place is
  scored once per pair. Scoring 39.9 -> 21.8 CPU-s on the hard set, run 224 -> 210 CPU-s.
- Whole-genome check: a close call (a place outside ties with the place in the targets or beats
  it by at most the margin) is decided by a quality-aware score of both places, where a mismatch
  on a low base quality costs less (`PJALIGN_G_QUAL`, the pair is left out when outside scores
  more than 16 sixteenths of a point higher, -1 = off). Reads from elsewhere with MAPQ < 20
  94 -> 62, every other number unchanged; 8: also 62 but not aligned 74 -> 75.
- Whole-genome check: a pair that fits a place outside the targets exactly as well as its place in
  them is left out when at least 80 distinct places outside fit equally well (`PJALIGN_G_TIE_K`,
  0 = off): such a pair comes from the targets with a chance of about 1 in 80. Reads from
  elsewhere with MAPQ < 20 120 -> 94, every other number unchanged. 50: 70 but not aligned
  74 -> 75; 15: 46 but 76.
- Whole-genome check: for a mate in a repeat, its 500 best places outside the targets are paired
  with places of the other mate in the insert window found through the minimizer index
  (`PJALIGN_G_WIN`, 0 = off): reads from elsewhere with MAPQ < 20 318 -> 120, every other number
  unchanged, CPU unchanged within noise. 200: 148, 1000 and 2000: 116 at 6-9 % more CPU.
- Whole-genome check: 128 places scored per side instead of 8 (`PJALIGN_G_CANDS`), and a pair is
  left out only when a place outside beats its place in the targets by more than 8 points
  (`PJALIGN_G_MARGIN`, under one mismatch): reads from elsewhere with MAPQ < 20 381 -> 318, every
  other number unchanged. 128 without the margin: 264, but a read of the MHC with two sequencing
  errors fits an Alu pair elsewhere 8 points better (not aligned 74 -> 75). Leaving out ties
  as well (pairs that fit inside and outside equally, 113 of the remaining 208 pairs): 181, but
  not aligned 74 -> 159 (minimap2 110), rejected.
- Fixed: the output could differ from run to run with more than one thread (2-4 records of reads
  from elsewhere with MAPQ 0 in 6 million pairs; one thread was always the same). The mate rescue
  builds a small index with rayon, and while that waits its thread can take up another read pair,
  which then saw the cheap-pass switches of the first one (and gave them back reset). Each pair now
  starts from the defaults and gives the switches back as it found them (`aln::PairState`). 6
  million pairs at 4 threads: 5 of 5 runs the same, and the same as at 1 thread.
- Whole-genome check (`src/genome.rs`): pairs with a mate below MAPQ 20 are aligned against an
  index of the whole reference (canonical 19-mer minimizers, window 15, minimizers with more than
  20,000 copies left out, 2-bit genome; built once, ~1.5 min and ~7 GB, cached as
  `REF.pjalign-genome.w15c20000`, 3.5 GB, mapped from disk). A pair that fits a place outside the
  targets better than its place in them is left out. Places come from both mates (all pairs of
  places within 1,500 bases, a mate without a place of its own found through its minimizers inside
  the insert window), first with minimizers up to 200 copies, then up to 5,000 (`PJALIGN_G_OCC`,
  `PJALIGN_G_OCC_HI`); the first tier decides only when it also saw a place in the targets or the
  margin is over 40 points (`PJALIGN_G_EARLY`). Each mate is scored by a banded local alignment
  (band 12, `PJALIGN_G_BAND`). Hard set: reads from elsewhere placed into the regions with MAPQ < 20
  28,205 -> 381 (minimap2 8), every other number unchanged (correct with MAPQ >= 20 1,247,788,
  confidently wrong 1, not aligned 74, wrong with MAPQ < 20 40, from elsewhere with MAPQ >= 20 0);
  BRCA1/2 set 244 -> 4, else unchanged. Cost on the same machine: 194 -> 224 CPU-s, 6.1 -> 9.0 GB.
  `PJALIGN_GENOME=0`: as before, byte for byte. Rejected: up to 20,000 copies in the second tier
  (115 from elsewhere, but 1 more read not aligned, 277 CPU-s); a single tier (316 CPU-s);
  Smith-Waterman in the whole insert window for the mate (956 CPU-s).
- The cheap pass for pairs without unique 31-mers leaves out pairs from copies the panel does not
  hold: all aligned mates with 5 or more differences (`PJALIGN_FB_NM`), or 4 or more and placed
  outside by the genome test (`PJALIGN_FB_GONE`, `PJALIGN_FB_GONE_NM`). Hard set: reads from
  elsewhere placed into the regions with MAPQ < 20 51,047 -> 28,204 (minimap2 8), every other
  number unchanged; BRCA1/2 set unchanged. Rejected because they cost reads of the regions: 4
  differences (not aligned 74 -> 76), 3 (93), the genome test from 3 (79), 2 (95), 1 (134), alone (179).
- Pair MAPQ: a proper pair that beats the next pair by more than 20 score points (about four
  differences) takes the MAPQ of that margin, even when each mate alone fits two copies equally
  (`PJALIGN_PAIR_MQ`, 0 = as minimap2). Hard set: correct with MAPQ >= 20 1,247,599 -> 1,247,788,
  confidently wrong 1 -> 1, from elsewhere with MAPQ >= 20 0 -> 0; BRCA1/2 set unchanged. Without
  the minimum margin +1,010 correct but 3 more confidently wrong (LPA KIV-2 pairs whose true copy
  scores 10-20 points lower through sequencing errors) and 1 more from elsewhere. 30: +101.
  `PJALIGN_MQ_DEBUG` prints the scores behind each MAPQ.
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
- Targeted mode: k-mers with more than 50 hits in the panel give no anchors (`PJALIGN_MAX_OCC`,
  0.1.0: 5000), and decoys need 20 instead of 30 paralog k-mers per kb (`PJALIGN_DECOY_KMERS`; 27 Mb
  of decoys instead of 8). Whole-genome set as above, 4 threads, unresolvable reads now also from
  elsewhere (13,763): 145 s -> 83 s (minimap2 533 s); correct with MAPQ >= 20 1,244,286 ->
  1,245,491, not aligned 4,333 -> 3,328, confidently wrong 5 -> 5, from elsewhere with MAPQ >= 20
  24 -> 22. Decoys alone (20 / 15 / 10 k-mers) cost 304 / 635 / 1,178 s; the limit alone lets
  9 more reads from elsewhere in. BRCA1/2 set (45,326 reads): unchanged.
- A pair with a confident mate (MAPQ >= 20) that has 3 or more differences is aligned again with
  all anchors (`PJALIGN_OCC_RETRY`, 0 = off): the anchor limit can hide the true copy of a read from
  a paralog. Same set: 83 s -> 105 s, confidently wrong 5 -> 2 (minimap2 22), from elsewhere with
  MAPQ >= 20 22 -> 9 (minimap2 0), correct with MAPQ >= 20 1,245,491 -> 1,245,461.
  Only pairs where the limit dropped a k-mer are aligned again, and with a limit of 150
  (`PJALIGN_OCC_RETRY_MAX`): 105 s -> 70 s, confidently wrong 2, from elsewhere 9, correct with
  MAPQ >= 20 1,245,471. With 5000 the output is the same byte for byte as without the gate.
- Targeted mode looks reads up with minimizers (window 11 of 21-mers, as minimap2 -x sr) instead of
  every 21-mer (`PJALIGN_WIN`, 0 = all; `PJALIGN_FULL` = share of the read a chain must cover before
  every 21-mer is tried again, default 0). Whole-genome set, same run of the cloud machine:
  82 s -> 54 s, correct with MAPQ >= 20 1,245,471 -> 1,246,615 (minimap2 1,247,363), confidently
  wrong 2 -> 1, from elsewhere with MAPQ >= 20 9 -> 8, not aligned 3,328 -> 3,340. With
  `PJALIGN_FULL=0.8`: 65 s, 1,246,566, 1, 9, 3,328. BRCA1/2 set: correct with MAPQ >= 20
  45,314 -> 45,320 of 45,326.
- Chaining computes the gap log from a table, and targeted mode chains without the shape memo
  (same output byte for byte, a few percent less CPU).
- Read filter: a 32 MB bit filter in front of the hash set of filter 31-mers, and the count stops at
  two. Same output byte for byte; whole-genome set 173 -> 147 CPU seconds, 54 -> 47 s.
- Test against the rest of the genome (`PJALIGN_ELSEWHERE`, default on): a Bloom filter of the
  61-mers of GRCh38 outside targets and decoys (2^34 bits, cached as `REF.pjalign-kmers.bloom61`,
  2 GB). A read placed with MAPQ >= 20 and at least 2 differences whose 61-mers around the differences
  occur elsewhere (95 %, at least 12) gets MAPQ 0, with its mate. Read filter also with 61-mers
  (`PJALIGN_U61`, default on): a read with at least 85 target 31-mers passes with 5 61-mers that occur
  in the targets and nowhere else. The 31-mer filter now carries a second bit per slot (31-mer of the
  targets), 2^27 slots, 32 MB as before. Whole-genome set as above, same run, 4 threads: 55 s / 170
  CPU-s -> 59 s / 182 CPU-s (minimap2 605 s / 1,577 CPU-s); correct with MAPQ >= 20 1,246,615 ->
  1,248,119 (minimap2 1,247,363), not aligned 3,340 -> 1,677 (110), confidently wrong 1 -> 1 (22),
  from elsewhere with MAPQ >= 20 8 -> 5 (0). BRCA1/2 set: correct with MAPQ >= 20 45,314 -> 45,324 of
  45,326, not aligned 4 -> 0, wrong and from elsewhere with MAPQ >= 20 0 -> 0.
- Pairs without unique k-mers are aligned as well (MAPQ 0, as minimap2 aligns every read) when both
  mates lie nearly wholly in the targets (60 distinct target 31-mers, `PJALIGN_ALIGN_T`) and neither
  is nearer to a decoy than to the targets (`PJALIGN_ALIGN_DM` 10; decoy 31-mers in a 64 MB filter).
  Whole-genome set, 4 threads: not aligned 1,677 -> 607 (minimap2 110), correct with MAPQ >= 20,
  confidently wrong and from elsewhere with MAPQ >= 20 unchanged (1,248,119 / 1 / 5), 58 s -> 61 s.
  Without the decoy test 161 not aligned but 93 s; threshold 40: 69 but 133 s. BRCA1/2 set unchanged.
- Read filter: one 64-bit filter word per 31-mer with two bits for a filter 31-mer and one for a target
  31-mer (blocked Bloom filter, 32 MB): false hits that cost a hash set lookup ~4 % -> ~0.2 %. The
  filters (31-mer filter, genome 61-mers, target 61-mers, decoy 31-mers) ask Linux for 2 MB pages
  (`PJALIGN_HUGE=0`: not), same output. Whole-genome set, same run: 61.5 / 59.0 s -> 59.9 / 56.6 s
  (192 / 186 -> 188 / 173 CPU-s); correct with MAPQ >= 20 1,248,119 -> 1,248,127, not aligned 607 -> 585,
  confidently wrong 1, from elsewhere with MAPQ >= 20 5.
- Large tables (k-mer index, filters) on 2 MB pages through the allocator (Linux, `PJALIGN_HUGE=0`:
  not), and the k-mer index as an open-addressing table with key and value in one slot whose slots
  are prefetched for all minimizers of a read before they are read; index sorted in parallel. Same
  output byte for byte. Whole-genome set, same run: 57.5 / 59.8 s -> 53.8 / 55.0 s (allocator),
  51.8 / 54.6 s -> 49.8 / 50.3 s, 161 / 169 -> 158 / 157 CPU-s (table; seeding 23.0 -> 14.7 CPU-s;
  memory 5.5 -> 6.0 GB). minimap2 605 s / 1,577 CPU-s.
- Test against the rest of the genome, second rule: a read with sequencing errors of its own fails the
  95 % share (the 61-mers over its errors are nowhere); it still counts as coming from elsewhere when
  at least 20 of its 61-mers occur outside the panel and 30 more than at its place here
  (`PJALIGN_ELSEWHERE_MARGIN`, 0 = off; `PJALIGN_ELSEWHERE_MIN2`). Whole-genome set: from elsewhere
  with MAPQ >= 20 5 -> 0 (minimap2 0), correct with MAPQ >= 20 1,248,127 -> 1,247,599 (minimap2
  1,247,363), confidently wrong 1, not aligned 585 unchanged. Margin 20 / 40 / 50: from elsewhere 0 / 3
  / 5, correct with MAPQ >= 20 1,246,967 / 1,247,877 / 1,248,027. BRCA1/2 set: 45,324 -> 45,322.
  Chains of at least 60 / 70 % of the best (instead of 50 %): from elsewhere 5 -> 6 / 9, not taken.
- Pairs that lie wholly in the targets but whose 31-mers are also in a decoy (copies of an MHC or LPA
  segment) are aligned as well when the decoys hold at most 25 more of them (`PJALIGN_ALIGN_DM`,
  before 10), cheaply: at most 3 chains (`PJALIGN_ALIGN_CHAINS`) and 50 anchor hits per k-mer
  (`PJALIGN_ALIGN_OCC`); they keep MAPQ 0. Whole-genome set, same run: 60.7 / 60.3 s -> 60.3 / 60.0 s;
  not aligned 585 -> 310 (minimap2 110), placed wrongly with MAPQ < 20 29 -> 35, correct with MAPQ >= 20
  1,247,599, confidently wrong 1, from elsewhere with MAPQ >= 20 0 unchanged. BRCA1/2 set unchanged.
- A mate with many differences (a variant-rich allele, few target 31-mers) is aligned with its pair
  when the other mate lies nearly wholly in the targets: 115 distinct target 31-mers carry a mate with
  40 (`PJALIGN_ALIGN_STRONG`, `PJALIGN_ALIGN_WEAK`; 0 = off). Whole-genome set, same run: 69.2 / 69.4 s
  -> 66.4 / 66.0 s (within noise); not aligned 310 -> 282 (minimap2 110), correct with MAPQ >= 20
  1,247,599, confidently wrong 1, from elsewhere with MAPQ >= 20 0 unchanged. Lowering the threshold
  for both mates instead (40 / 20) gives 246 / 234 not aligned but costs 221 / 279 instead of 189 CPU-s,
  not taken. BRCA1/2 set unchanged.
- Read filter: the filter words of all 31-mers of a read are prefetched before they are read
  (`PJALIGN_SCREEN_PREFETCH=0`: scan as before). Same output byte for byte. Whole-genome set, same
  run: 73.6 / 71.9 s -> 65.7 / 67.0 s, 226 / 235 -> 211 / 217 CPU-s.
- The cheap pass for pairs without unique k-mers counts its chain limit (3) on the targets only and
  aligns at most one chain on the decoys: the best chains of a paralog read often lie on decoys and
  took all three places. Whole-genome set, same run: 231 / 232 -> 240 / 234 CPU-s; not aligned
  282 -> 248 (minimap2 110), placed wrongly with MAPQ < 20 35 -> 34, correct with MAPQ >= 20
  1,247,599, confidently wrong 1, from elsewhere with MAPQ >= 20 0 unchanged. BRCA1/2 set unchanged.
- Pairs of the targets whose 31-mers lie more in a decoy than in the targets (25 to 60 more,
  `PJALIGN_ALIGN_DM2`, 0 = off) are placed as well, with a single target chain and 20 anchor hits per
  k-mer (`PJALIGN_ALIGN_OCC2`); MAPQ 0. Whole-genome set, same run: 242 / 230 -> 255 / 252 CPU-s;
  not aligned 248 -> 113 (minimap2 110), placed wrongly with MAPQ < 20 34 -> 40, correct with
  MAPQ >= 20 1,247,599, confidently wrong 1, from elsewhere with MAPQ >= 20 0 unchanged. BRCA1/2 set
  unchanged.
- Faster start and end, same output byte for byte: the 2 GB genome filter is mapped from its cache
  instead of read (`PJALIGN_BLOOM_MAP=0`: read), the k-mers of the panel index are collected in
  parallel, and SAM records are sorted and formatted in parallel. One pair: 10.3 / 12.4 s -> 4.5 /
  5.1 s. Whole-genome set, same run: 76.2 / 71.8 s -> 63.4 / 65.8 s, 239 / 233 -> 215 / 223 CPU-s.
- Chaining: the bucket table per sequence is kept per thread (with 8,000 decoys a fresh one was a
  33 kB memset per read and strand), and buckets with too few anchors to reach the minimal chain
  score are skipped. Same output byte for byte. Whole-genome set, same run: 248 / 251 -> 241 / 235
  CPU-s (chaining 22.7 -> 16.7 CPU-s).
- Extension DP keeps its work arrays per thread between calls instead of allocating about 18
  vectors per call (1.39 million calls on the hard set). Same output byte for byte; hard set CPU
  time 218 -> 212 s, DP time from the internal counter 49 -> 37 s.
- Chaining writes the anchors of all sequences into one flat array per thread (counted first, then
  filled in sequence order) instead of one vector per sequence, and reuses the shifted anchors.
  Same output byte for byte; hard set, same run: 237 / 226 -> 217 / 215 CPU-s (anchors 12.0 -> 7.6 s).
- Faster start, same output byte for byte: the k-mer index sorts its k-mers by their table hash
  (a bijection, so runs and positions stay as before) and places the runs into the table in
  parallel through a prefix maximum of the linear probing, long sequences are cut into 1 Mb pieces,
  and the read filters are filled in parallel. Start before the first read on the hard set
  7.7 -> about 4.5 s (index 6.6 -> 2-3.4 s); whole run, same run: 63.5 / 69.0 -> 62.1 / 65.4 s.
- Seeds: the reverse complement, minimizer queue and k-mer lists of a read are kept per thread.
  Same output byte for byte; hard set, same run: 216 / 236 -> 215 / 216 CPU-s (seeds 25 -> 18 s).
- Chain DP: scores, predecessors, heap and marks are kept per thread. Same output byte for byte;
  hard set, same run: 222 / 225 -> 216 / 202 CPU-s (chain 14.7 -> 10.8 s).
- Read filter: bases are coded by a table lookup and only the 31-mers are kept between the prefetch
  and the test. Same output byte for byte; hard set, same run: 213.6 -> 197.6 CPU-s (second pair
  of runs; the first pair 238 -> 196).
- Bases are coded by a table lookup everywhere (index, seeds, 61-mer test, decoy test). Same
  output byte for byte; hard set, same run: 224 / 200 -> 180 / 178 CPU-s, 68.5 / 61.1 -> 54.9 /
  54.2 s.
- Pairs without unique 31-mers are also aligned (MAPQ 0, cheap pass) when both mates together have
  130 target 31-mers and each at least 25 (`PJALIGN_ALIGN_SUM`, `PJALIGN_ALIGN_SUM_MIN`; 0 = off):
  mates of paralog-rich MHC stretches with variants fell short of 60 one by one. Hard set, same
  run: not aligned 113 -> 74 (minimap2 110; 120 gives 68 at more cost), correct with MAPQ >= 20
  1,247,599 -> 1,247,599, confidently wrong 1 -> 1, from elsewhere with MAPQ >= 20 0 -> 0; CPU
  194 -> 216 s. BRCA1/2 set unchanged. Rejected: the 61-mer test from 55 instead of 85 target
  31-mers (4 reads from elsewhere with MAPQ >= 20).
- pjalign-validate `resolve`: reads whose origin has a copy within 2 bases where some tool placed
  them cannot be placed by any aligner; `eval --exclude` leaves them out (13,604 of 1,268,030 in
  the whole-genome set, mostly LPA KIV-2 and MHC duplications). It also marks reads from elsewhere
  placed into the regions on a copy within 2 bases; `eval` counts only excluded reads from inside
  the regions against `--all`.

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
