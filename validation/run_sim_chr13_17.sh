#!/usr/bin/env bash
# pjalign against minimap2 2.28 (-ax sr) on simulated read pairs, chr13 + chr17 (cloud size).
# Reference: chr13 and chr17 of the 1000 Genomes GRCh38 analysis set, cut by byte range:
#   https://s3.amazonaws.com/1000genomes/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa
# minimap2: https://github.com/lh3/minimap2/releases/tag/v2.28 (minimap2-2.28_x64-linux)
# Usage: validation/run_sim_chr13_17.sh WORKDIR (REF in WORKDIR/ref/chr13_17.fa, minimap2 on PATH)
set -euo pipefail
W=${1:?WORKDIR}
BIN=${PJALIGN_BIN:-target/release}
V=$(cd "$(dirname "$0")" && pwd)
cd "$W"
R=ref/chr13_17.fa
[ -s $R.fai ] || $BIN/pjalign faidx $R
[ -s sim1.R1.fq.gz ] || $BIN/pjalign-validate simulate $R --regions $V/brca12_genes.bed --out sim1 --seed 1 --depth-target 30 --depth-genome 2
[ -s ref/chr13_17.mmi ] || minimap2 -x sr -d ref/chr13_17.mmi $R
# one run to build the genome scan cache, not timed
[ -s $R.pjalign-kmers ] || $BIN/pjalign index $R --regions $V/brca12_targets.bed --flank 0
rm -f times.tsv eval.tsv
for i in 1 2 3; do
  $BIN/pjalign-validate run --label pjalign --out times.tsv -- $BIN/pjalign map -t 4 --regions $V/brca12_targets.bed --flank 0 $R sim1.R1.fq.gz sim1.R2.fq.gz -o pjalign.sam
  $BIN/pjalign-validate run --label minimap2-2.28 --out times.tsv --stdout minimap2.sam -- minimap2 -ax sr -t 4 ref/chr13_17.mmi sim1.R1.fq.gz sim1.R2.fq.gz
done
N=$($BIN/pjalign-validate count --regions $V/brca12_genes.bed sim1.R1.fq.gz)
$BIN/pjalign-validate eval --regions $V/brca12_genes.bed --label pjalign --all $N --out eval.tsv pjalign.sam
$BIN/pjalign-validate eval --regions $V/brca12_genes.bed --label minimap2-2.28 --all $N --out eval.tsv minimap2.sam
$BIN/pjalign-validate table eval.tsv --times times.tsv
