#!/usr/bin/env Rscript
# RNA-seq-based inference of PNPLA3 rs738409 genotypes
# (CC / CG / GG) from per-sample allele counts.
#
# Usage:
#   Rscript scripts/06_call_genotypes.R <project_root> <dataset_label> <out.tsv>
#
# Reads <project_root>/output/<sample>/MutCalling/call_var_all.txt
# for every sample.
#
# Rules (see README):
#   WT_reads = C + T
#   depth    = C + G + T
#   G_pct    = 100 * G / depth
#   CC : G-allele fraction <= 10%
#   GG : G-allele fraction >= 90%
#   CG : G-allele fraction strictly between 10% and 90%
#   NA : missing or zero read depth
#
# allele-specific read count was imposed during genotype assignment.

suppressPackageStartupMessages(library(tidyverse))

a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 3)

root <- a[1]
dataset <- a[2]
out <- a[3]

files <- Sys.glob(file.path(root, "output", "*",
                           "MutCalling", "call_var_all.txt"))
stopifnot(length(files) > 0)

df <- map_dfr(files, function(f) {
  sample <- basename(dirname(dirname(f)))
  
  read_tsv(f, col_types = cols(.default = "c"),
           show_col_types = FALSE) |>
    mutate(sample = sample)
}) |>
  filter(
    CHROM %in% c("chr22", "22"),
    POS == "43928847"
  ) |>
  mutate(across(c(C_reads, G_reads, T_reads), as.numeric)) |>
  mutate(
    WT_reads = C_reads + T_reads,
    depth    = C_reads + G_reads + T_reads,
    G_pct    = if_else(depth > 0,
                       100 * G_reads / depth,
                       NA_real_),
    
    genotype = case_when(
      is.na(depth) | depth <= 0 ~ NA_character_,
      10 * G_reads <= depth ~ "CC",
      10 * G_reads >= 9 * depth ~ "GG",
      10 * G_reads > depth & 
        10 * G_reads < 9 * depth ~ "CG",
      TRUE ~ NA_character_
    ),
    
    dataset = dataset
  ) |>
  select(dataset, sample, CHROM, POS,
         C_reads, G_reads, T_reads,
         WT_reads, depth, G_pct, genotype)

write_tsv(df, out)

message("Samples: ", nrow(df),
        " | unassigned: ", sum(is.na(df$genotype)))

print(table(df$genotype, useNA = "ifany"))