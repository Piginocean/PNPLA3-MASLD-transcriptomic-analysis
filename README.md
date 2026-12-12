# PNPLA3-MASLD Transcriptomic Analysis

This repository contains the computational workflows, gene count matrices, sample metadata, and differential expression analysis results associated with our study of PNPLA3 rs738409 (I148M) and metabolic dysfunction-associated steatotic liver disease (MASLD).

## Datasets

Two publicly available liver RNA-seq datasets were analyzed:

| Dataset | NCBI BioProject | Sample size |
|---|---|---:|
| Dataset 1 | [PRJNA512027](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA512027) | 191 |
| Dataset 2 | [PRJNA558102](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA558102) | 216 |

## Repository Contents

- `scripts/`: RNA-seq processing, PNPLA3 genotype inference, and analysis scripts.
- `config/`: Configuration files for RNA-seq processing.
- `count_matrices/`: Unnormalized gene-level count matrices.
- `differential_expression/`: DESeq2 analysis scripts and results.
- `results/example/`: Example outputs.
- `environment.yml`: Computational environment and software dependencies.

## Analysis Overview

1. RNA-seq data processing and alignment to GRCh38.
2. PNPLA3 rs738409 genotype inference from allele-supporting reads.
3. Differential expression analysis using DESeq2.
4. Surrogate variable analysis (SVA) for Dataset 1.
5. Sensitivity analysis with additional adjustment for sex, age, and BMI in Dataset 1.

The analysis scripts and corresponding input files are provided to facilitate reproducibility. Detailed analytical methods are described in the associated manuscript and its Supplementary Materials.

## Data Availability

The original RNA-seq data are publicly available through the NCBI Sequence Read Archive (SRA).

Sample-level metadata, including disease-stage classifications and RNA-seq-inferred PNPLA3 genotypes, are provided to support analytical reproducibility. Public access may be restricted or withdrawn should ethical or participant privacy concerns arise.

Additional clinical covariates are not included in this repository. Please refer to the original publications and their associated data resources.

The genotype assignments were computationally inferred from RNA-seq data and were not independently validated by DNA-based genotyping.

## Citation

Citation information will be updated upon publication of the associated manuscript.

## License

This repository is licensed under the MIT License. See [LICENSE](LICENSE) for details.
