# Error codes

| code | what | cause | what to do |
|---|---|---|---|
| PA-E001 | reference or panel FASTA cannot be read | missing file, no FASTA | check the path |
| PA-E002 | `REF.fai` missing | reference not indexed | `pjalign faidx REF.fa` |
| PA-E003 | FASTQ content wrong | truncated file, not FASTQ, R1/R2 differ in length | check or download the files again |
| PA-E004 | FASTQ unreadable after retries | drive gone for longer | reconnect the drive and start again |
| PA-E005 | region on a chromosome the reference lacks | BED and reference use different names (chr17 / 17) | use the reference's names |
| PA-E006 | BED file wrong | missing columns, end before start, no region | fix the BED |
| PA-E099 | other I/O error | see the message | |

Exit status 1 for these errors, 2 for a wrong command line.
