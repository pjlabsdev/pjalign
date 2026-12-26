# Commands

## pjalign map

```
pjalign map [options] REF.fa R1.fastq.gz R2.fastq.gz
```

| option | meaning |
|---|---|
| `--regions FILE.bed` | targeted mode: align to these regions of REF (BED, 0-based); REF needs a `.fai` |
| `--flank N` | bases added on both sides of each region (default 2000) |
| `--variants FILE.fa` | targeted mode: known haplotypes of the regions, see below |
| `--panel` | panel mode: REF is a small FASTA of similar sequences; every pair is aligned |
| `-o OUT.bam` / `-o OUT.sam` | output file; default SAM on standard output; BAM gets `OUT.bam.bai` |
| `-t N` | threads (default all cores); the output is the same for every N |
| `--no-markdup` | do not mark duplicates |

FASTQ may be plain or gzip (recognised by content). Read names of R1 and R2 must match; `/1` and
`/2` are removed. A short I/O error (disconnecting drive) is bridged: both files are reopened after a
pause and reading continues where it stopped (`PJALIGN_IO_RETRIES`, default 6).

### Known variants of the regions

A read of an allele that differs much from the reference (HLA, KIR) has too few 31-mers of the regions
and does not pass the read filter. `--variants` takes a FASTA (plain or gzip) with other haplotypes. Their stretches
that belong to the regions are found by 31-mers, so names and coordinates do not matter, and the same
file serves GRCh37 and GRCh38. The first run reads REF once and caches the 31-mers as
`REF.pjalign-kmers.variants`. The prepared haplotypes are kept in `REF.pjalign-kmers.haplotypes` (96 MB for
the example below with ten people; made anew when the variants, the regions or the reference change), so
that only the first run with a file prepares them.

The haplotypes also decide between the copies of a gene. A read of another allele often fits a
different copy of the reference better than its own locus. With `--variants` a pair with differences to
the regions is compared with the haplotypes, and the score it reaches there counts for the place of REF
that the haplotype lies on. The records are always alignments to REF, with its coordinates. This takes
40 to 90 % more CPU time, depending on the reads (4 threads, haplotypes of ten people). `PJALIGN_HAPS=0` uses the file for the read filter only.

A ready file (44 MB) with the alternate contigs of GRCh38 and the haplotypes of ten people for MHC, LPA,
KIR and BRCA1/2 is in the release [haplotypes-1](https://github.com/pjlabsdev/pjalign/releases/tag/haplotypes-1):

```
curl -fLO https://github.com/pjlabsdev/pjalign/releases/download/haplotypes-1/varianten-hprc10.fa.gz
# sha256 60ff20dde1a27d9a5db3a0bec9f92df663bda4bda0714f87d002b7d06e9795f2
pjalign map --regions regions.bed --variants varianten-hprc10.fa.gz REF.fa R1.fastq.gz R2.fastq.gz -o out.bam
```

To build one yourself: the alternate contigs of GRCh38 hold seven more MHC and many KIR haplotypes:

```
curl -s https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_full_analysis_set.fna.gz \
  | gzip -dc | awk '/^>/{p=($1~/^>chr(6|19)_.*_alt/)} p' > variants.fa
pjalign map --regions regions.bed --variants variants.fa REF.fa R1.fastq.gz R2.fastq.gz -o out.bam
```

They hold nothing for LPA and few haplotypes of HLA-DRB. The assemblies of the Human Pangenome Reference
Consortium (https://humanpangenome.org/data-use/: public domain, an acknowledgement is expected) fill the
gap. [validation/haplotypes_hprc.tsv](../validation/haplotypes_hprc.tsv) lists the stretches of ten people
for MHC, LPA, KIR and BRCA1/2 (0-based start); each is one line of

```
B=https://s3-us-west-2.amazonaws.com/human-pangenomics/working/HPRC
samtools faidx $B/$sample/assemblies/release2/${sample}_${haplotype}_hprc_r2_v1.0.1.fa.gz "$contig:$((start+1))-$end" >> variants.fa
```

Together with the alternate contigs they leave a third fewer confidently wrong reads on HG002 than the
alternate contigs alone. They take about 80 s more CPU time and about 30 s more on the first start (4 threads);
26 people instead of ten gave no further gain.

## pjalign index

```
pjalign index REF.fa --regions FILE.bed [--flank N] [--variants FILE.fa]
```

Scans REF once for the genome-unique 31-mers and decoys of the regions and caches them as
`REF.pjalign-kmers` (the cache knows its regions and is rebuilt when they change).

## pjalign faidx

`pjalign faidx REF.fa` writes `REF.fa.fai`, as samtools faidx does.

## pjalign-validate

See [validation/README.md](../validation/README.md): `simulate`, `count`, `run`, `eval`, `table`, `view`.

## Switches

Each changed behaviour can be switched back; the old names from hla-wgs and brca12-wgs still work.

| switch | effect |
|---|---|
| `PJALIGN_PAIRUNIQ=0` | a read without genome-unique 31-mers always gets MAPQ 0, even with a unique mate (0.1.0) |
| `PJALIGN_MAPQ2=0` | MAPQ with the earlier linear formula instead of the one of minimap2 |
| `PJALIGN_COMPLETE=0` | read filter with genome-unique 31-mers only |
| `PJALIGN_CHAIN_RATIO=x` | targeted mode: align chains of at least x times the best chain score (default 0.5; 0 = all) |
| `PJALIGN_MAX_OCC=n` | targeted mode: k-mers with more than n hits in the panel give no anchors (default 50; 0.1.0: 5000) |
| `PJALIGN_OCC_RETRY=n` | targeted mode: a pair with a mate of MAPQ >= 20 and n or more differences is aligned again without the anchor limit (default 3; 0 = off) |
| `PJALIGN_OCC_RETRY_MAX=n` | targeted mode: hit limit for that second alignment (default 150) |
| `PJALIGN_UNIQ_OCC=n` | targeted mode: a pair with k-mers of the targets alone and a mate without a place is aligned again with this hit limit (default 5000; 0 = off) |
| `PJALIGN_WIN=n` | targeted mode: look reads up with minimizers of n consecutive 21-mers (default 11; 0 = every 21-mer) |
| `PJALIGN_FULL=x` | targeted mode: seed again with every 21-mer when the best chain covers less than x of the read (default 0 = never) |
| `PJALIGN_ELSEWHERE=0` | targeted mode: no test against the rest of the genome (default on: a read placed with MAPQ >= 20 whose 61-mers around its differences occur exactly elsewhere in the genome gets MAPQ 0, with its mate); needs `REF.pjalign-kmers.bloom61` (2 GB, built once) |
| `PJALIGN_ELSEWHERE_NM=n` | that test only for reads with at least n differences (default 2: a single difference is mostly a sequencing error, and in an Alu or L1 some other copy has it) |
| `PJALIGN_ELSEWHERE_PCT=p`, `PJALIGN_ELSEWHERE_MIN=n`, `PJALIGN_ELSEWHERE_K=k` | share of those 61-mers that must occur elsewhere (default 95), their least number (12), k-mer length (61) |
| `PJALIGN_ELSEWHERE_MARGIN=n`, `PJALIGN_ELSEWHERE_MIN2=n` | second rule of that test: at least MIN2 (20) of the read's 61-mers outside the panel and n (30) more than at its place (0 = off) |
| `PJALIGN_U61=0` | targeted mode: read filter without 61-mers (default on: a read also passes with at least 5 61-mers that occur in the targets and nowhere else in the genome) |
| `PJALIGN_U61_MIN=n`, `PJALIGN_U61_T=n` | number of such 61-mers (default 5); 31-mers of the read in the targets before the test (default 85) |
| `PJALIGN_ALIGN_T=n` | targeted mode: a pair without unique k-mers is still aligned (MAPQ 0) when one mate has at least n distinct 31-mers of the targets and the other `PJALIGN_ALIGN_T2` (default 60 and 60; 0 = off) |
| `PJALIGN_ALIGN_STRONG=n`, `PJALIGN_ALIGN_WEAK=n` | for those pairs also: a mate with n (115) target 31-mers carries a mate with WEAK (40) (0 = off) |
| `PJALIGN_ALIGN_SUM=n`, `PJALIGN_ALIGN_SUM_MIN=n` | for those pairs also: both mates together n (130) target 31-mers, each at least MIN (25) (0 = off) |
| `PJALIGN_ALIGN_SUM_LO=n` / `PJALIGN_ALIGN_LO_CHAINS=c` / `PJALIGN_ALIGN_LO_DM=d` | and with a lower sum n (110, 0 = off) when no mate has more than d (0) decoy over target 31-mers, aligned with c (1) chains |
| `PJALIGN_FB_NM=n` | the cheap pass leaves out a pair whose aligned mates all have n (5) or more differences (0 = off) |
| `PJALIGN_FB_GONE=0`, `PJALIGN_FB_GONE_NM=n` | the cheap pass leaves out a pair that the genome test places outside the panel when its mates all have n (4) or more differences (0: keep it with MAPQ 0) |
| `PJALIGN_PAIR_MQ=m` | a proper pair that beats the next pair by more than m (20) score points gets the MAPQ of that margin, even when each mate alone fits two copies (0 = off, as minimap2) |
| `PJALIGN_GENOME=0` | no whole-genome check of unsure pairs (default on; the index `REF.pjalign-genome.w15c20000` is built once) |
| `PJALIGN_GENOME_W=w` / `PJALIGN_GENOME_COPIES=n` | minimizer window (15) and copy limit (20,000) of the whole-genome index (own cache file each) |
| `PJALIGN_G_MQ=q` | the whole-genome check looks at pairs with a mate below MAPQ q (20) |
| `PJALIGN_G_OCC=n` / `PJALIGN_G_OCC_HI=m` | copy limits of the two tiers of the whole-genome check (200, 5,000) |
| `PJALIGN_G_EARLY=s` | the first tier leaves a pair out without a place in the targets only by more than s (40) points |
| `PJALIGN_G_MARGIN=s` | a pair is left out when a place outside the targets scores more than s (8) above its place in them |
| `PJALIGN_G_CANDS=n` / `PJALIGN_G_IN=n` / `PJALIGN_G_BAND=w` | places scored per side (128), single-mate places in the targets (8), band of the scoring (12) |
| `PJALIGN_G_WIN=n` | places outside the targets per repeat mate whose partner is looked up in the insert window (500, 0 = off) |
| `PJALIGN_G_TIE_K=n` | a pair tied between the targets and outside is left out when n (6) places outside tie (0 = off) |
| `PJALIGN_G_CAP=n` | a pair that stays although a place outside the targets fits it as well, to within n (0) points, gets MAPQ 0 (-1 = off) |
| `PJALIGN_G_FEW61=n` | confident pairs with a difference to the targets and fewer than n (62) 61-mers that only the targets have are checked against the whole genome too (0 = off) |
| `PJALIGN_G_LIFT=n` | a proper pair checked against the whole genome whose place beats every place outside the targets by at least n (20) points keeps the MAPQ of its scores, even without 31-mers of the targets alone (0 = off) |
| `PJALIGN_G_LIFT61=n` | the same for a pair with 61-mers of places outside the targets (20) |
| `PJALIGN_G_QUAL=s` | close calls: left out when the quality-aware score outside is more than s/16 points higher (16, -1 = off) |
| `PJALIGN_G_FAST=0` | always the banded dynamic programming in the whole-genome check (same output, slower) |
| `PJALIGN_SMALL_INDEX=n` | indexes under n bytes (262144) are built in the calling thread |
| `PJALIGN_EXT16=0` | extension always in 32-bit lanes (same output, slower) |
| `PJALIGN_G_BLIND=n` | a whole-genome check that found no place at all looks again with minimizers up to n (20000) copies (0 = off) |
| `PJALIGN_EMPTY_OCC=n` / `PJALIGN_EMPTY_T=t` / `PJALIGN_EMPTY_CHAINS=c` | second try of an empty cheap-pass pair with at least t (80) target 31-mers per mate: anchor limit n (150, 0 = off), c (2) chains |
| `PJALIGN_EMPTY_SMIN=s` | second try: a pair more than s (40) points below a perfect fit (records or place) is left out without the whole-genome check (-1 = off) |
| `PJALIGN_EMPTY_MARGIN=s` / `PJALIGN_EMPTY_GOCC=n` | such a pair stays when its target place beats every place outside by s (10) points, looked up with minimizers up to n copies |
| `PJALIGN_EMPTY_ONLY=0` / `PJALIGN_EMPTY_CANDS=n` | second try: chain decoys as well; places per side in its whole-genome check (16) |
| `PJALIGN_BLOOM_BLOCK=0` | 61-mer filter of the genome outside the panel with three cache lines per lookup (old cache .bloom61) instead of one block (.bloom61b) |
| `PJALIGN_SCREEN_SKIP=n` | read filter looks at every n-th 31-mer (16) first and leaves out reads without a target bit there (1 = off) |
| `PJALIGN_CANDS_TRIM=0` | whole-genome check sorts all candidate places (old; default drops those below the scored count first, same result) |
| `PJALIGN_SMALL_FOR=0` | mate rescue indexes every k-mer of its window (old; default only the mate's k-mers, same result) |
| `PJALIGN_FQ_REUSE=0` | new FASTQ records for every batch (old; default refills the records of finished batches, same result) |
| `PJALIGN_MARGIN_REUSE=0` | genome-outside test: second pass over all 61-mers for the fallback count (old; same result) |
| `PJALIGN_EXT_CHUNK=0` | extension loop over the exact anti-diagonal length (old; default whole blocks of 16 cells, same result) |
| `PJALIGN_DP_SMALL=1` | keep the memo of small alignments in panel mode (off by default there; same result) |
| `PJALIGN_SMALL_DIRECT=0` | mate rescue builds its window index by sorting all k-mers (old way; default fills the table directly, same result) |
| `PJALIGN_BLOOM_PASSES=n` / `PJALIGN_GENOME_PASSES=n` | build the 61-mer filter in n (8) and the whole-genome index in n (4) passes over parts (less memory while building, same files) |
| `PJALIGN_G_DEBUG` | prints the scores of each whole-genome check (`gdb` lines) |
| `PJALIGN_MQ_DEBUG` | prints per mate: score, second score, chain scores, pair scores, MAPQ (stderr) |
| `PJALIGN_ALIGN_DM=n` | for those pairs: skip a mate with more than n more 31-mers in the decoys than in the targets, it comes from the copy outside (default 25); `PJALIGN_ALIGN_DECOY=0` drops that test |
| `PJALIGN_ALIGN_DM2=n`, `PJALIGN_ALIGN_OCC2=n` | pairs up to n (60) more decoy than target 31-mers are still placed, with one target chain and OCC2 (20) hits per k-mer (0 = off) |
| `PJALIGN_ALIGN_OCC=n`, `PJALIGN_ALIGN_CHAINS=n` | anchor hit limit (default 50) and most chains aligned (default 3) for those pairs; 0 = as for all pairs |
| `PJALIGN_SCREEN_PREFETCH=0` | read filter without prefetching its filter words (same output) |
| `PJALIGN_EXT_BW=n` | targeted mode: band of the end extensions (default 32 as minimap2-like `sr`; 24 gave the same numbers on the whole-genome set, 16 one read fewer with MAPQ >= 20; tempo gain within noise) |
| `PJALIGN_BLOOM_MAP=0` | read the genome filter into memory instead of mapping it (same output) |
| `PJALIGN_HUGE=0` | filters without 2 MB pages (default: asked for on Linux; same output) |
| `PJALIGN_DECOY_KMERS=n` | targeted mode: a 1 kb window becomes a decoy with at least n paralog k-mers (default 20; 0.1.0: 30); new cache |
| `PJALIGN_DECOY_COPIES=n` | targeted mode: k-mers with 2 to n copies in the genome count as paralog k-mers (default 20) |
| `PJALIGN_MAPQ=old` | MAPQ as before the minimap2-style pair MAPQ |
| `PJALIGN_SUBC=0` | MAPQ without competing chains |
| `PJALIGN_RESCUE=0` / `=old` | no mate rescue / rescue without the whole-read condition |
| `PJALIGN_PARTIAL=x` | a mate aligned with less than x of its bases counts as unaligned (default 0.5) |
| `PJALIGN_PARTIAL_MATE=0/1`, `PJALIGN_PARTIAL_KEEP=x` | whether such a mate takes its partner's MAPQ |
| `PJALIGN_DIAG=0` | no single-diagonal alignment in tandem repeats |
| `PJALIGN_RESCUE_AD`, `PJALIGN_EXT_AD`, `PJALIGN_RESCUE_V`, `PJALIGN_RESCUE_BAND` | alignment kernels (tempo only) |
