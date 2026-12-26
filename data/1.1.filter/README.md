# Trimmed reads

[Stage 1.1](../../bin/1.1.filter_trimmomatic.sh) runs Trimmomatic 0.39 in single-end mode with Phred+33 quality encoding. Each treatment starts independently from the same [raw reads](../raw/README.md).

| Treatment | File suffix | Parameters in execution order |
|---|---|---|
| T01 — Lax | `trim01` | `LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 CROP:140 HEADCROP:10 MINLEN:100` |
| T02 — Intermediate | `trim02` | `SLIDINGWINDOW:4:20 CROP:120 HEADCROP:20 MINLEN:100` |
| T03 — Stringent | `trim03` | `LEADING:30 TRAILING:30 SLIDINGWINDOW:4:30 CROP:140 HEADCROP:10 MINLEN:80` |

The script writes 237 compressed FASTQ files, one per individual and treatment. For example, sample `CY_01_S170` produces three files.

- `CY_01_S170.trim01.fastq.gz`
- `CY_01_S170.trim02.fastq.gz`
- `CY_01_S170.trim03.fastq.gz`

All three treatments proceed to [post-trimming quality assessment](../1.2.post-filter_quality_analysis/README.md). T01 was selected for downstream population genomic analyses. See Supplementary Table S2B for the comparison.
