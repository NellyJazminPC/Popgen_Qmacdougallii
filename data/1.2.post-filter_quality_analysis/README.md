# Post-trimming read quality

[Stage 1.2](../../bin/1.2.post-filter_quality_analysis.sh) runs FastQC 0.11.9 on the [trimmed reads](../1.1.filter/README.md) and combines the reports with MultiQC 1.18.

Provide exactly one `.fastq` or `.fastq.gz` file per individual and treatment. The script checks that MultiQC includes all 237 sample–treatment combinations.

| Output | Expected contents |
|---|---|
| `*_fastqc.html` | 237 individual FastQC reports |
| `*_fastqc.zip` | 237 FastQC archives read by MultiQC |
| `multiqc/multiqc_report.html` | One combined report for T01, T02 and T03 |
| `multiqc/multiqc_data/multiqc_fastqc.txt` | A table with 237 rows of FastQC metrics plus the header |

The summary retains the treatment suffix for each sample so that the three treatments can be compared directly.
