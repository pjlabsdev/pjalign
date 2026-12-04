# Validation

Every number in README, paper and pull requests comes from `pjalign-validate`.

## Truth

Simulated read pairs (`pjalign-validate simulate`): fragments of 400 ± 60 bases, reads of 150 bases,
sample variation (SNVs 1/1000, small insertions and deletions), sequencing errors rising from 0.1 %
to 1 % towards the 3' end, qualities to match. Each read name carries its origin
(`sim<i>:<chrom>:<pos R1>:<pos R2>:<f|r>`), so the truth does not depend on any aligner.
A read is placed correctly when its primary alignment starts (soft clips included) within 20 bases
of its origin. "Wrong, MAPQ ≥ 20" is the confident error. "Reads from elsewhere placed in the regions"
counts reads drawn outside the regions that a tool puts inside them.

## Original

minimap2 2.28 (`-ax sr`, prebuilt index), the release binary
https://github.com/lh3/minimap2/releases/tag/v2.28.

## Runs

| set | reference | reads | script | results |
|---|---|---|---|---|
| cloud, chr13 + chr17 | GRCh38 analysis set (1000 Genomes), chr13 and chr17 | BRCA1/2 ± 2 kb at 30x, both chromosomes at 2x, seed 1 | `run_sim_chr13_17.sh` | `results/sim_chr13_17/` |
| identity with brca12-wgs 81a3375 | same | same | see `results/sim_chr13_17/identity_brca12.txt` | identical |

Regions: `brca12_genes.bed` (BRCA1, BRCA2: the evaluation regions), `brca12_targets.bed` (the targets
brca12-wgs aligns to: genes ± 2 kb and the exon CNV control windows ± 500 bases).

To come: whole GRCh38 at 30x on the Mac (decisive), further gene families (HLA panel mode from
hla-wgs, paralog-rich genes), a set held back until the version is frozen.
