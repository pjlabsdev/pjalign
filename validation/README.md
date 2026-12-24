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

## Reads of a real genome

`simulate --chain` draws the reads from an assembled genome instead of the reference: real variants,
real copy numbers. HG002 T2T v1.1 and its chain files to GRCh38 are public
(https://s3-us-west-2.amazonaws.com/human-pangenomics/, T2T/HG002/assemblies). For `h` = mat and pat:

    pjalign-validate simulate hg002v1.1.$h.fasta.gz --chain changes/GRCh38_to_hg002v1.1.$h.chain.gz \
      --regions R.bed --name $h --out $h --seed 11 (pat: 12) --depth-target 15 --depth-genome 0.5

CHM13 (T2T v2.0, one haplotype, analysis_set/chm13v2.0.fa.gz with chain/v1_nflo/grch38-chm13v2.chain in
T2T/CHM13/assemblies of the same bucket) is the second genome: seed 21, `--depth-target 30
--depth-genome 1`.

`simulate --ends FILE` also writes where the right end of a read lies when that is not one read length from
its start; without `--out` it writes only this file, so the truth of a set can be made again from its
seed. With `eval --ends FILE` a read is right when its start **or** its right end (soft clips included) lies
within 20 bases of its origin. A read that starts in an insertion which the reference lacks has all its
aligned bases at the right place, but its start does not: by the start alone it counts as wrong, for
every tool. The files of the two haplotypes are joined with `cat` too. All numbers without the note "both
ends" count the start alone.

The files of both haplotypes of HG002 are then joined with `cat`. Mates from sequence that the reference lacks
are left out of the counts; `eval` reports those that land in the regions with MAPQ >= 20 on standard
error. The truth is as good as the chain: in tandem repeats and copies of different number, more than
one place can be right, for every tool alike.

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
