# Initial read quality

[Stage 1.0](../../bin/1.0.quality_analysis.sh) runs FastQC 0.11.9 on the [raw reads](../raw/README.md) before trimming.

For each of the 79 individuals, FastQC writes an HTML report and a ZIP archive with the underlying statistics. For example, `CY_01_S170_R1_001.fastq.gz` produces the following files in this directory.

- `CY_01_S170_R1_001_fastqc.html`
- `CY_01_S170_R1_001_fastqc.zip`

Use the reports to inspect read quality before comparing it with [post-trimming quality](../1.2.post-filter_quality_analysis/README.md).
