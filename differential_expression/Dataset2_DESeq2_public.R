# Dataset 2 (PRJNA558102 / GSE135251): differential expression analysis
library(DESeq2)

# 1. Load unnormalized gene-level counts and sample metadata.
# Metadata is not included in the public deposit due to potential privacy concerns.

count <- as.matrix(read.delim("Dataset2_PRJNA558102_gene_counts.tsv.gz",
                              row.names = 1, check.names = FALSE))
cli <- read.delim("Dataset2_sample_metadata.tsv", row.names = 1,
                  check.names = FALSE)
stopifnot(setequal(colnames(count), rownames(cli)),
          !anyDuplicated(colnames(count)))
cli <- cli[colnames(count), , drop = FALSE]

# Harmonize disease-stage labels.
stage_map <- c("control" = "Control", "Control" = "Control",
               "NAFL" = "MASL", "NASH_F0-F1" = "MASH_early",
               "NASH_F2" = "MASH_early", "NASH_F3" = "MASH_late",
               "NASH_F4" = "MASH_late")
original_group <- sub("^group in paper: ", "", cli$group_in_paper)
cli$group <- factor(unname(stage_map[original_group]),
                    levels = c("Control", "MASL", "MASH_early", "MASH_late"))
stopifnot(!anyNA(cli$group), all(cli$genotype %in% c("CC", "CG", "GG")))
cli$compare <- relevel(factor(paste(cli$genotype, cli$group, sep = "_")),
                       ref = "CC_Control")

# 2. Fit DESeq2 using the original design (no additional prefilter or SVA).
dds <- DESeqDataSetFromMatrix(countData = count, colData = cli,
                              design = ~ compare)
ddsCompare <- DESeq(dds)

# 3. Disease vs. CC control and direct within-stage genotype contrasts.
contrast_list <- list(
  CC_MASL_CC_ctl = c("compare", "CC_MASL",       "CC_Control"),
  CC_ely_CC_ctl  = c("compare", "CC_MASH_early", "CC_Control"),
  CC_lat_CC_ctl  = c("compare", "CC_MASH_late",  "CC_Control"),
  CG_MASL_CC_ctl = c("compare", "CG_MASL",       "CC_Control"),
  CG_ely_CC_ctl  = c("compare", "CG_MASH_early", "CC_Control"),
  CG_lat_CC_ctl  = c("compare", "CG_MASH_late",  "CC_Control"),
  GG_MASL_CC_ctl = c("compare", "GG_MASL",       "CC_Control"),
  GG_ely_CC_ctl  = c("compare", "GG_MASH_early", "CC_Control"),
  GG_lat_CC_ctl  = c("compare", "GG_MASH_late",  "CC_Control"),
  GG_MASL_CC_MASL = c("compare", "GG_MASL",       "CC_MASL"),
  GG_MASL_CG_MASL = c("compare", "GG_MASL",       "CG_MASL"),
  GG_ely_CC_ely   = c("compare", "GG_MASH_early", "CC_MASH_early"),
  GG_ely_CG_ely   = c("compare", "GG_MASH_early", "CG_MASH_early"),
  GG_lat_CC_lat   = c("compare", "GG_MASH_late",  "CC_MASH_late"),
  GG_lat_CG_lat   = c("compare", "GG_MASH_late",  "CG_MASH_late")
)

# Extract full DESeq2 results and significant DEGs for each contrast.
extract_results <- function(fit, contrast_list) {
  required_levels <- unique(unlist(lapply(contrast_list, function(x) x[2:3])))
  stopifnot(all(required_levels %in% levels(fit$compare)))

  res_results <- lapply(contrast_list, function(x) {
    results(fit, contrast = x, alpha = 0.05)
  })
  deg_results <- lapply(res_results, function(res) {
    keep <- !is.na(res$padj) & !is.na(res$log2FoldChange) &
      res$padj < 0.05 & abs(res$log2FoldChange) > 1
    rownames(res)[keep]
  })
  deg_summary <- do.call(rbind, lapply(names(res_results), function(nm) {
    fc <- res_results[[nm]][deg_results[[nm]], "log2FoldChange"]
    data.frame(Contrast = nm, DEGs = length(fc),
               Up = sum(fc > 0), Down = sum(fc < 0))
  }))
  list(results = res_results, DEGs = deg_results, summary = deg_summary)
}

primary <- extract_results(ddsCompare, contrast_list)
print(primary$summary)

# Record the software versions used for this run.
sessionInfo()
