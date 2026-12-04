# How pjalign works

1. **Index.** Every k-mer (k = 21 for short reads) of the panel sequences is stored with its
   positions; k-mers seen more than `max_occ` times are not used as anchors.
2. **Anchors and chains.** The read's k-mers are looked up; anchors on the same sequence and strand are
   chained (largest gap 100, diagonal band 100, as minimap2 sr).
3. **Alignment.** Between anchors globally, beyond them as an extension with z-drop, both with
   two-piece affine gap costs (match 2, mismatch 8, gaps 12 + 2 l or 24 + l). Gaps are left-aligned.
   In tandem repeats each anchor diagonal is also aligned on its own.
4. **Pairs.** The best proper pair earns a bonus; a mate without a hit next to its partner is searched in
   a window beside it (mate rescue). MAPQ follows minimap2: best against second-best score, identity,
   number of anchors, competing chains; pair MAPQ as in minimap2 `pe.c`.
5. **Targeted mode.** Only pairs with at least two genome-unique 31-mers of the targets in one mate are
   aligned. Reads that fit a decoy (paralogous locus elsewhere) best are dropped. A read without such
   31-mers of its own, or whose mate is unaligned or aligned with less than half its bases, gets MAPQ 0.
6. **Output.** Records are placed on the reference, duplicates marked, sorted, written as SAM or BAM.
