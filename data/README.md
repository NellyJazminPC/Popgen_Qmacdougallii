# Data

This directory organizes the input data and supporting files for the population genomic analyses of *Quercus macdougallii*. All paths beginning with `data/` are relative to the repository root.

## 1. Download and place the VCF files

Download both uncompressed VCF files from [Zenodo, version 3](https://doi.org/10.5281/zenodo.25084660). Both contain complete genotypes for the same 79 individuals from nine sampling sites. The reference genome is the *Quercus robur* PM1N haploid assembly.

Create the following directories if needed, then save each file under its original name.

| Dataset | Filename on Zenodo | Destination directory |
|---|---|---|
| SNP-only | [`qmacd_T01_qrob_NS79_biallelic_SNPs.vcf`](https://zenodo.org/api/records/25084660/files/qmacd_T01_qrob_NS79_biallelic_SNPs.vcf/content) | `data/1.3.assembly_variant_calling/filtered/` |
| All-sites | [`qmacd_T01_qrob_NS79_allsites_callable190060.vcf`](https://zenodo.org/api/records/25084660/files/qmacd_T01_qrob_NS79_allsites_callable190060.vcf/content) | `data/1.3.assembly_variant_calling/derived/diversity/` |

The **SNP-only VCF** contains 5,385 strictly biallelic SNPs. The **all-sites VCF** contains the same SNPs plus 184,675 invariant callable positions, for a total of 190,060 positions.

For pixy, create a BGZF-compressed copy of the all-sites VCF and a tabix index. Run these commands from the repository root with bgzip and tabix installed:

```bash
vcf="data/1.3.assembly_variant_calling/derived/diversity/qmacd_T01_qrob_NS79_allsites_callable190060.vcf"
bgzip -k "$vcf"
tabix -p vcf "${vcf}.gz"
```

## 2. Analysis-specific datasets

We derived the population structure and outlier screening panels independently from the SNP-only VCF.

| Panel | Filtering criteria | SNPs | Applications |
|---|---|---:|---|
| Canonical SNP panel | No additional allele-frequency or linkage disequilibrium (LD) filtering | 5,385 | Genetic diversity, population differentiation, private allelic richness, folded site-frequency spectrum and candidate allele frequencies |
| Population structure | Minor allele count ≥ 3 (3,112 SNPs), followed by LD pruning in 500 kb windows at an r² threshold of 0.2 | 2,056 | PCA, DAPC, ADMIXTURE and fastStructure |
| Outlier screening | Minor allele frequency ≥ 0.05, equivalent to a minor allele count ≥ 8 | 1,867 | pcadapt, BayeScan and OutFLANK |

The workflow generates the two derived VCFs at the following paths:

- **Population structure:** `data/1.3.assembly_variant_calling/derived/structure/qmacd_T01_qrob_NS79_MAC3_LD500kb_R2_0.2.vcf`
- **Outlier screening:** `data/1.6.snp_outlier_detection/main_maf05/variants.vcf`

We used the all-sites VCF to estimate nucleotide diversity (π), Watterson’s θ and Tajima’s D. For demographic inference, we used the folded site-frequency spectrum from the SNP-only VCF and a callable sequence length of 190,060 bp from the all-sites VCF.

See Supplementary Table S2 for details on read trimming, allele filtering and LD pruning.

## 3. Directory structure

### Sequence processing and variant calling

| Directory | Contents |
|---|---|
| [`raw/`](raw/) | Documentation of the original single-end GBS reads and sample naming conventions |
| [`1.0.quality_analysis/`](1.0.quality_analysis/) | Initial read quality assessment with FastQC |
| [`1.1.filter/`](1.1.filter/) | Read-trimming treatments and file naming conventions |
| [`1.2.post-filter_quality_analysis/`](1.2.post-filter_quality_analysis/) | Quality assessment of trimmed reads |
| [`1.3.assembly_variant_calling/`](1.3.assembly_variant_calling/) | Assembly, variant calling and filtering summaries, including documentation of the reference-based assembly |

### Population genomic analyses

| Directory | Contents |
|---|---|
| [`1.4.population_structure/`](1.4.population_structure/) | Ancestry coefficient matrices and model-selection summaries from ADMIXTURE and fastStructure |
| [`1.5.demography/`](1.5.demography/) | Site-frequency spectrum files and documentation for demographic inference |
| [`1.6.snp_outlier_detection/`](1.6.snp_outlier_detection/) | Input files and intermediate outputs for candidate SNP detection |
| [`1.7.sequence_annotation/`](1.7.sequence_annotation/) | Representative locus sequences and BLAST queries |
| [`1.8.outlier_allele_frequencies/`](1.8.outlier_allele_frequencies/) | Variant identifiers and reference and alternate alleles for allele-frequency plots |

### Reference genomes and supporting files

| Directory | Contents |
|---|---|
| [`reference_genomes/`](reference_genomes/) | Reference genome filenames, sources and documentation for *Q. robur* and *Q. lobata* |
| [`structure_formats/`](structure_formats/) | Population maps and documentation of program-specific genotype formats |

## 4. Related directories

- [`metadata/`](../metadata/) contains sample identifiers and sampling-site assignments.
- [`bin/`](../bin/) contains scripts, notebooks and instructions for data preparation and analysis.
- [`results/`](../results/) is the local destination for generated tables, figures, logs and intermediate outputs.

Raw reads, reference genome assemblies and large intermediate files are excluded from version control.
