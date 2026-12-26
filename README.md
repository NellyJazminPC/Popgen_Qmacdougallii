# Population genomics of *Quercus macdougallii*

This repository provides scripts, notebooks and sample metadata to support the reproducibility of the population genomic analyses described in *Low genomic diversity and weak population structure in an endangered microendemic oak, Quercus macdougallii*.

The study used genotyping-by-sequencing (GBS) data from 79 individuals sampled at nine sites in the Sierra Juárez of Oaxaca, Mexico.

## Data availability

The two Variant Call Format (VCF) files are available from [Zenodo, version 3 (DOI: 10.5281/zenodo.25084660)](https://doi.org/10.5281/zenodo.25084660). Both contain complete genotypes for the same 79 individuals.

| Dataset | Contents | Main applications |
|---|---|---|
| SNP-only VCF | 5,385 strictly biallelic SNPs | Genetic diversity and differentiation, folded site-frequency spectrum, candidate allele frequencies and derivation of the panels below |
| All-sites VCF | 190,060 callable positions, including the 5,385 SNPs and 184,675 invariant positions | Nucleotide diversity, Watterson’s θ and Tajima’s D |

For demographic inference, we used the folded site-frequency spectrum from the SNP-only VCF and a callable sequence length of 190,060 bp from the all-sites VCF.

## Analysis-specific SNP panels

We derived both panels independently from the SNP-only VCF.

| Analysis | Filtering | SNPs retained |
|---|---|---:|
| Population structure | Minor allele count ≥ 3 (3,112 SNPs), followed by linkage disequilibrium pruning in 500 kb windows at an r² threshold of 0.2 | 2,056 |
| Outlier detection | Minor allele frequency ≥ 0.05, equivalent to a minor allele count ≥ 8 | 1,867 |

For geographic comparisons, we used **CZ, MT, CY, MB, MC, LS, IT, CR, PZ** as the approximate north-to-south order of sampling sites.

See the manuscript and Supplementary Table S2 for details on dataset construction and filtering sensitivity.

## Repository structure

| Directory | Contents |
|---|---|
| [`bin/`](bin/) | Analysis scripts, Jupyter notebooks, parameter files and software documentation |
| [`data/`](data/) | Input data descriptions, supporting files and selected intermediate outputs |
| [`metadata/`](metadata/) | Sample identifiers, sampling sites and geographic sectors. Individual coordinates are excluded. |
| [`results/`](results/) | Directory for tables, figures, logs and intermediate files generated when running the analyses |

## License

The code is distributed under the [MIT License](LICENSE).
