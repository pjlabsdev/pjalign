# pjalign

Own short-read aligner in Rust (PJ Labs). Research use only.

pjalign aligns Illumina read pairs in two ways:

- **Targeted mode** (`--regions`): whole-genome read pairs are aligned to chosen regions of a
  reference (genes with their flanks). One pass over the whole reference finds the 31-mers that occur
  only once in the genome (the read filter) and the paralogous loci of the regions (decoys, which join
  the alignment so that their reads go there). Pairs get mate rescue and a mapping quality computed as
  minimap2 does it. This is how brca12-wgs reads FASTQ.
- **Panel mode** (`--panel`): reads against a small FASTA of many similar sequences, for example
  all alleles of a gene family. This is how hla-wgs aligns.

The core is k-mer anchors, chaining and an alignment with two-piece affine gap costs (scores of the
minimap2 presets, so thresholds keep their meaning). The output does not depend on the processor or
the number of threads. No external program and no C library is needed.

Origin: hla-wgs `src/aln.rs` (main 7b22b0f), carried on in brca12-wgs (`src/aln.rs`, `src/aln_props.rs`,
paired part of `src/fastq.rs`, main 81a3375). pjalign 0.1.0 gives the same BAM records as
brca12-wgs 81a3375, byte for byte ([check](validation/results/sim_chr13_17/identity_brca12.txt)).

## Use

```
pjalign faidx GRCh38.fa
pjalign map --regions genes.bed GRCh38.fa R1.fastq.gz R2.fastq.gz -o out.bam      # targeted
pjalign map --panel alleles.fa R1.fastq.gz R2.fastq.gz > out.sam                  # panel
```

`--flank N` (default 2000) widens each region; `-t N` sets the threads. The genome scan is cached
next to the reference (`REF.pjalign-kmers`); `pjalign index` builds it ahead of time. BAM output is
sorted, duplicates are marked as samtools markdup does for pairs, and a `.bai` index is written.
Details: [docs/befehle.md](docs/befehle.md), [docs/verfahren.md](docs/verfahren.md),
[docs/fehlercodes.md](docs/fehlercodes.md).

As a library:

```toml
pjalign = { git = "https://github.com/pjlabsdev/pjalign", tag = "v0.1.0" }
```

## Validation

`pjalign-validate` simulates read pairs whose origin is written into the read name, so the truth does
not come from any aligner. It measures where pjalign and minimap2 2.28 (`-ax sr`, the authors' preset
for short reads) place each read, and how sure they are. Cloud measurement, chr13 + chr17 of GRCh38,
BRCA1 and BRCA2 at 30x plus the rest of both chromosomes at 2x (1,339,399 pairs, 4 threads):

| tool | reads from BRCA1/2 | placed correctly | correct, MAPQ ≥ 20 | wrong, MAPQ ≥ 20 | reads from elsewhere placed in BRCA1/2, MAPQ ≥ 20 | wall s | CPU s |
|---|---:|---:|---:|---:|---:|---:|---:|
| pjalign 0.1.0 | 45,326 | 99.987 % | 99.312 % | 0 | 0 | 12.3 | 37.1 |
| minimap2 2.28 | 45,326 | 99.996 % | 99.991 % | 0 | 0 | 83.9 | 322.8 |

Times are the median of three runs. pjalign is 6.8x faster in wall time because it aligns only the
pairs that touch the targets; minimap2 aligns the whole genome. Neither tool places a read wrongly with
confidence. pjalign gives MAPQ below 20 to 306 correctly placed reads that minimap2 places with
MAPQ ≥ 20: reads inside repeats of the gene (no genome-unique 31-mer of their own) whose mate is unique.
This rule comes from brca12-wgs, where it removed false variant calls; whether it can be relaxed
is the next round. Full table, commands and data sources: [validation/](validation/README.md).
The decisive measurement runs on the whole GRCh38 with full 30x data.

## License

MIT. Peter Jungwirth, PJ Labs.
