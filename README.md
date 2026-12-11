# PNPLA3 rs738409 genotype calling from RNA-seq

Code to infer the **PNPLA3 rs738409 (I148M)** genotype (chr22:43928847, GRCh38, forward strand; **C** = reference, **G** = risk allele) directly from aligned RNA-seq reads, and to reproduce **Supplementary Figure S1** of the associated manuscript.

Datasets (NCBI BioProject): **Dataset 1 = PRJNA512027**, **Dataset 2 = PRJNA558102** (two MASLD cohorts).

> Citation: in preparation

## Supplementary Figure S1

Allelic distribution and sequencing coverage of PNPLA3 rs738409 genotype classification in two MASLD cohorts.

- **(A, B)** Read depth at rs738409 by genotype (CC, CG, GG) in Dataset 1 (A) and Dataset 2 (B). Bars: mean; error bars: SEM.
- **(C, D)** Distribution of G-allele percentage by genotype in Dataset 1 (C) and Dataset 2 (D). Violin width: estimated density; embedded boxplot: median and IQR.

## Workflow

| Step | Script | Tool |
|---|---|---|
| 0. Download | `scripts/01_download.sh` | `fastq-dump --gzip --split-3` (SRA Toolkit) |
| 1. QC | `scripts/02_qc.sh` | FastQC |
| 2. Trimming | `scripts/03_trim.sh` | Trimmomatic 0.38 (`ILLUMINACLIP:adapter.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36`) |
| 3. Alignment | `scripts/04_align.sh` | STAR (GRCh38, sorted BAM) |
| 4. Allele counts | `scripts/05_count_alleles.sh` (+ `submit_all_slurm.sh`) | bcftools 1.9 `mpileup -a FORMAT/AD` |
| 5. Genotype assignment | `scripts/06_call_genotypes.R` | R |
| 6. Figure | `scripts/07_plot_supp_fig1.R` | R (ggplot2, patchwork) |

### Quick start

```bash
conda env create -f environment.yml && conda activate pnpla3-genotyping
cp config/config.example.sh config/config.sh   # edit paths
source config/config.sh

sample=SRR0000000 bash scripts/01_download.sh $sample
sample=SRR0000000 bash scripts/03_trim.sh
sample=SRR0000000 bash scripts/04_align.sh
sample=SRR0000000 bash scripts/05_count_alleles.sh      # or: bash scripts/submit_all_slurm.sh

Rscript scripts/06_call_genotypes.R $PROJECT_ROOT PRJNA512027 results/ds1.genotypes.tsv
Rscript scripts/06_call_genotypes.R $PROJECT_ROOT PRJNA558102 results/ds2.genotypes.tsv
Rscript scripts/07_plot_supp_fig1.R results/ds1.genotypes.tsv results/ds2.genotypes.tsv results/Supp_Fig_S1
```

(Run steps 0-4 per sample; the two datasets should be processed in separate project roots.)

## Method: genotype calling

PNPLA3 rs738409 genotypes were inferred directly from publicly available RNA-seq data. No additional DNA sequencing or independent genotyping experiments were performed.

Allele-supporting reads at rs738409 were extracted from sorted STAR BAM files using `bcftools mpileup -d 50000 -a FORMAT/AD`. Reference-only sites were retained without applying a variant-only filter.

The `05_count_alleles.sh` script outputs `C_reads`, `G_reads`, and `T_reads` for each sample.

- `WT_reads = C + T`: T-supporting reads are counted as wild-type because the T allele at this locus does not alter the encoded amino acid.
- `depth = C + G + T`
- `G_pct = 100 × G / depth`

Genotypes were assigned according to the relative proportions of allele-supporting reads:

- **CC**: G-allele fraction ≤ 10%.
- **CG**: G-allele fraction strictly between 10% and 90%.
- **GG**: G-allele fraction ≥ 90%.

No additional fixed minimum read depth or minimum allele-specific read count was imposed during genotype assignment. Samples without usable allele-supporting reads were left unassigned.

Low read depth and potential allelic imbalance inherent to RNA-seq data may introduce uncertainty in genotype inference.

One sample in Dataset 1 was excluded due to unavailable data, whereas no samples were excluded from Dataset 2.

The distributions of sequencing depth and G-allele percentages are presented in Supplementary Figure 1. Additional genotype-stratified read-depth statistics are provided in Supplementary Table 9.

## Data availability

The original RNA-seq data are publicly available through the NCBI Sequence Read Archive (SRA):

- Dataset 1: PRJNA512027
- Dataset 2: PRJNA558102

This repository provides the computational workflow and genotype assignment criteria for inferring PNPLA3 rs738409 genotypes from the original RNA-seq data.

To minimize potential privacy concerns associated with the redistribution of individual-level genetic information, sample-level inferred genotypes are not included in this public repository.

Aggregate genotype distributions and sequencing coverage statistics are provided in the associated manuscript and its Supplementary Materials.


## Notes

- `05_count_alleles.sh` has cluster-specific `#SBATCH` and `module load` lines; adjust for your system.
- `submit_all_slurm.sh` replaces an earlier PBS/`qsub` submitter that did not match the SLURM directives.
- If your reference names contigs without `chr`, set `REGION="22:43928847-43928847"`.

## License

MIT (see `LICENSE`). Replace the copyright holder before publishing.
