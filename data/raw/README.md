# Raw GBS reads

Place one 150 bp single-end FASTQ file per individual in `data/raw/`. The [sample metadata](../../metadata/Qmacdougallii_79ind_metadata.csv) list the 79 expected identifiers in `VCF_ID`.

Each filename starts with the exact `VCF_ID`, optionally followed by an underscore and a suffix. Both `.fastq` and `.fastq.gz` are accepted. For example, use either `CY_01_S170.fastq` or `CY_01_S170_R1_001.fastq.gz` for the same individual.

[Initial FastQC](../../bin/1.0.quality_analysis.sh) and [Trimmomatic](../../bin/1.1.filter_trimmomatic.sh) both read these files directly. Keep raw reads and local links outside version control.
