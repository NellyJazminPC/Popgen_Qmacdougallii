# Population genomics of *Quercus macdougallii*

This repository supports the reproducibility of the analyses reported in
**Low genomic diversity and weak population structure in an endangered microendemic oak, *Quercus macdougallii***.
The study used genotyping-by-sequencing (GBS) data from 79 individuals sampled at nine sites in the Sierra Juárez of Oaxaca, Mexico.

Start with the [two VCF files on Zenodo](https://doi.org/10.5281/zenodo.25084660).
The tables below connect each analysis to its input data, filters and expected variant counts.

> **Reproducibility status.** The public repository contains earlier versions of several analyses. The dataset descriptions below follow the submitted manuscript and Supplementary Table S2A. The scripts for generating the final structure and outlier panels are currently available in the authors’ working copy and have yet to be released on this branch. The directory guide identifies historical files that differ from the submitted analyses.

## Data availability

**Zenodo, version 3** · [10.5281/zenodo.25084660](https://doi.org/10.5281/zenodo.25084660)

Both Variant Call Format (VCF) files contain complete genotypes for the same 79 individuals. The SNP-only panel comes from trimming treatment T01 and the *Quercus robur* PM1N reference assembly.

| VCF in Zenodo | Contents | Use in the study |
|---|---|---|
| **SNP-only** | 5,385 strictly biallelic SNPs before allele-frequency or linkage-disequilibrium filtering | Heterozygosity, inbreeding, genetic differentiation, private allelic richness, the folded site-frequency spectrum and candidate allele frequencies. Source of both derived panels below. |
| **All-sites** | 190,060 callable positions, including the same 5,385 SNPs and 184,675 invariant positions | Nucleotide diversity, Watterson’s θ and Tajima’s D with pixy. The callable length also sets the demographic scaling parameter L. |

For demographic inference, the folded site-frequency spectrum uses all 158 sampled chromosomes and the 5,385 SNPs. Stairway Plot uses **L = 190,060 bp**.

## How the analysis-specific VCFs are generated

Both analyses start independently from the **SNP-only VCF**. Each retains all 79 individuals.

| Derived panel | Filtering applied to the 5,385 SNPs | Expected output | Analyses |
|---|---|---:|---|
| Population structure | Retain a minor allele count (MAC) ≥ 3, yielding 3,112 SNPs. Prune for linkage disequilibrium (LD) in 500 kb windows at an r² threshold of 0.2. | **2,056 SNPs** | PCA, DAPC, ADMIXTURE and fastStructure |
| Outlier screening | Retain a minor allele frequency (MAF) ≥ 0.05, equivalent to MAC ≥ 8 in 158 chromosomes. | **1,867 SNPs** | pcadapt, BayeScan and OutFLANK |

### Scripts in the authors’ working copy

The following filenames identify the derivation steps pending public release.

1. **Population structure.** In `bin/1.3.assembly_variant_calling_ipyrad/`, `1.3.9_prepare_plink2_frequency_qc.sh` creates PLINK 2 files and allele-frequency estimates from the SNP-only VCF. Then `1.3.19_build_structure_dataset_plink2.sh` applies the MAC and LD filters, exports a VCF and checks the retained variant count.
2. **Outlier screening.** `bin/2.4.snp_outlier_detection/inputs/prepare_inputs.py` reads the SNP-only VCF, the PM1N reference FASTA and sample metadata keyed by `VCF_ID`. It writes the primary panel to `main_maf05/variants.vcf` under the selected output directory, together with genotype and allele-count tables. The LD treatments used by individual methods are separate from this initial MAF filter.

### Checks before analysis

- Match sample identifiers in both VCF headers to the sample metadata before assigning sampling sites. Preserve genotype order when sorting figures geographically.
- Confirm that the variable sites in the all-sites VCF match the SNP-only VCF by chromosome, position, REF, ALT and genotype.
- Check each derived panel against the SNP-only VCF. The structure and outlier panels are separate subsets.
- Use the order CZ, MT, CY, MB, MC, LS, IT, CR, PZ for geographic comparisons. The nine site sample sizes are 10, 10, 10, 10, 10, 4, 3, 10 and 12, respectively.

## Reading the results

The nine sampling sites were defined before analysis. North and south describe geographic sectors. The main model-selection criteria supported K = 1. The K = 2 profiles describe a secondary ancestry pattern.

The outlier screen identified 19 distinct candidate SNPs in 17 loci. pcadapt detected 18 SNPs and BayeScan detected two, with one shared detection. OutFLANK detected none. These candidates warrant further study. Their statistical detection alone does not establish local adaptation.

## Repository guide

[Analysis code](bin/) · [Data and supporting files](data/) · [Sample metadata](metadata/) · [Local results](results/)

### Analysis code and software

Paths in this table are relative to [`bin/`](bin/).

| Script or subdirectory | Contents in the public repository |
|---|---|
| [`1.0.quality_analysis.sh`](bin/1.0.quality_analysis.sh) | Initial FastQC assessment of single-end GBS reads. |
| [`1.1.filter_trimmomatic.sh`](bin/1.1.filter_trimmomatic.sh) | Three Trimmomatic treatments. In the public script at this revision, the parameter settings show that `trim01` corresponds to T01, `trim03` to T02 and `trim02` to T03 in the manuscript. |
| [`1.2.post-filter_quality_analysis.sh`](bin/1.2.post-filter_quality_analysis.sh) | FastQC assessment after trimming. Check the compression of the `trim03` files before running this script. |
| [`1.3.assembly_variant_calling_ipyrad/`](bin/1.3.assembly_variant_calling_ipyrad/) | Nine ipyrad notebooks covering de novo assembly and reference-based assembly against *Q. lobata* and *Q. robur* for the three treatments. The manuscript uses ipyrad 0.9.84 with PM1N and bcftools 1.20 filtering. |
| [`2.1.genetic_diversity/`](bin/2.1.genetic_diversity/) | Earlier R scripts for heterozygosity, F-statistics and SNP-based diversity. The submitted analysis also uses ADZE and pixy with the appropriate inputs above. |
| [`2.2.population_structure/`](bin/2.2.population_structure/) | PCA, DAPC, PLINK conversion, ADMIXTURE, fastStructure and plotting scripts. The public PCA and DAPC use an earlier panel. The submitted DAPC retains 12 principal components. The minimum spanning network is exploratory. |
| [`2.3.demographic_history/`](bin/2.3.demographic_history/) | Documentation and Python code for plotting earlier Stairway Plot scenarios. |
| [`2.3.demographic_history/blueprints/`](bin/2.3.demographic_history/blueprints/) | Six historical parameter files with L = 5,426. The manuscript uses L = 190,060, a 50-year generation time, seed 6, three mutation rates and a separate singleton sensitivity analysis. |
| [`2.4.snp_outlier_detection/`](bin/2.4.snp_outlier_detection/) | Earlier BayeScan, pcadapt and empirical FST analyses. The submitted workflow uses pcadapt, BayeScan and OutFLANK. |
| [`2.5.sequence_annotation/`](bin/2.5.sequence_annotation/) | Candidate sequence preparation, BLAST searches and result compilation. The manuscript also uses AGAT, SnpEff and OakMine PM1N annotations. |
| [`2.6.outlier_allele_frequencies/`](bin/2.6.outlier_allele_frequencies/) | Earlier R scripts for individual SNP plots. Manuscript Figure 5 shows site-level ALT frequencies for all 19 candidates. |
| [`software/`](bin/software/) | Software descriptions and version notes for the earlier preprocessing workflow. |

### Data and supporting files

Paths in this table are relative to [`data/`](data/). GitHub hosts selected small files and documentation. Raw reads, reference genomes and full assemblies are stored separately.

| Subdirectory | Contents in the public repository |
|---|---|
| [`raw/`](data/raw/) | Raw read naming conventions and input documentation. |
| [`1.0.quality_analysis/`](data/1.0.quality_analysis/) | Initial quality-control report documentation. |
| [`1.1.filter/`](data/1.1.filter/) | Trimmed read sets and file naming conventions. |
| [`1.2.post-filter_quality_analysis/`](data/1.2.post-filter_quality_analysis/) | Documentation of post-trimming quality reports. |
| [`1.3.assembly_variant_calling/`](data/1.3.assembly_variant_calling/) | Assembly diagram and historical TASSEL filtering summaries. Use Supplementary Table S2 for final counts. |
| [`1.4.population_structure/`](data/1.4.population_structure/) | Earlier ancestry analyses. [`admixture_output/`](data/1.4.population_structure/admixture_output/) contains cross-validation errors and Q matrices. [`faststructure_output/`](data/1.4.population_structure/faststructure_output/) contains model-selection summaries and ancestry matrices for the simple and logistic priors. |
| [`1.5.demography/`](data/1.5.demography/) | Historical [`easy_sfs_one_pop/`](data/1.5.demography/easy_sfs_one_pop/) outputs, including [`dadi/`](data/1.5.demography/easy_sfs_one_pop/dadi/) spectra and [`fastsimcoal2/`](data/1.5.demography/easy_sfs_one_pop/fastsimcoal2/) observation files. The documented projection is 156 chromosomes. |
| [`1.6.snp_outlier_detection/`](data/1.6.snp_outlier_detection/) | Historical nine-site BayeScan [inputs](data/1.6.snp_outlier_detection/bayescan_input/) and [outputs](data/1.6.snp_outlier_detection/bayescan_output/). The [run directory](data/1.6.snp_outlier_detection/bayescan_output/bayescan_qmacd_ref_gen_qrob_9pop/) contains diagnostics and locus statistics. |
| [`1.7.sequence_annotation/`](data/1.7.sequence_annotation/) | Representative sequences and BLAST queries for an earlier set of 94 loci. The submitted analysis covers 17 loci. |
| [`1.8.outlier_allele_frequencies/`](data/1.8.outlier_allele_frequencies/) | Historical plotting table of 11 SNPs. Supplementary Tables S5 and S6 identify the 19 candidates in the manuscript. |
| [`reference_genomes/`](data/reference_genomes/) | Reference genome documentation for *Q. robur* and *Q. lobata*. |
| [`structure_formats/`](data/structure_formats/) | Population maps and notes on genotype formats generated locally. |

### Sample metadata and results

- [`metadata/`](metadata/) contains [sample metadata](metadata/Qmacdougalli_79ind_.csv) for the 79 individuals. The public table uses `ID` for sample identifiers. The working metadata used by the outlier preparation script also include `VCF_ID`.
- [`results/`](results/) describes where scripts write tables, figures, logs and intermediate files locally. Generated results are generally excluded from version control.

## License

The repository code is distributed under the [MIT License](LICENSE).
