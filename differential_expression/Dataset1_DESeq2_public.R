# Dataset 1 (PRJNA512027): differential expression analysis
library(DESeq2)
library(sva)

# 1. Load unnormalized gene-level counts and sample metadata.
# Metadata is not included in the public deposit due to potential privacy concerns.

count <- as.matrix(read.delim("Dataset1_PRJNA512027_gene_counts.tsv.gz",
                              row.names = 1, check.names = FALSE))
p <- read.delim("Dataset1_sample_metadata.tsv", row.names = 1,
                check.names = FALSE)
stopifnot(setequal(colnames(count), rownames(p)),
          !anyDuplicated(colnames(count)))
p <- p[colnames(count), , drop = FALSE]
stopifnot(all(p$genotype %in% c("CC", "CG", "GG")),
          all(p$group %in% c("NORMAL", "STEATOSIS", "Lob", "Fibrosis")))
p$compare <- factor(paste(p$genotype, p$group, sep = "_"))

dds <- DESeqDataSetFromMatrix(countData = count, colData = p,
                              design = ~ compare)

# 2. Estimate surrogate variables.
mat <- assay(varianceStabilizingTransformation(dds, blind = FALSE))
mod <- model.matrix(~0+group+genotype, colData(dds))
mod0 <- model.matrix(~ 1, colData(dds))

n_sv <- num.sv(mat, mod,seed = 1234, method = "be")
sv_names <- if (n_sv > 0) paste0("SV", seq_len(n_sv)) else character(0)
ddssva <- dds
if (n_sv > 0) {
  sva_fit <- sva(mat, mod = mod, mod0 = mod0, n.sv = n_sv)
  for (i in seq_len(n_sv)) {
    ddssva[[sv_names[i]]] <- sva_fit$sv[, i]
  }
}

# 3. Fit the primary DESeq2 model.
design(ddssva) <- reformulate(c(sv_names, "compare"))
ddsCompare <- DESeq(ddssva)

# 4. Disease vs. CC normal and direct within-stage genotype contrasts.
contrast_list <- list(
  CC_st_CC_Nml  = c("compare", "CC_STEATOSIS", "CC_NORMAL"),
  CG_st_CC_Nml  = c("compare", "CG_STEATOSIS", "CC_NORMAL"),
  GG_st_CC_Nml  = c("compare", "GG_STEATOSIS", "CC_NORMAL"),
  CC_Lob_CC_Nml = c("compare", "CC_Lob", "CC_NORMAL"),
  CG_Lob_CC_Nml = c("compare", "CG_Lob", "CC_NORMAL"),
  GG_Lob_CC_Nml = c("compare", "GG_Lob", "CC_NORMAL"),
  CC_Fb_CC_Nml  = c("compare", "CC_Fibrosis", "CC_NORMAL"),
  CG_Fb_CC_Nml  = c("compare", "CG_Fibrosis", "CC_NORMAL"),
  GG_Fb_CC_Nml  = c("compare", "GG_Fibrosis", "CC_NORMAL"),
  GG_st_CC_st   = c("compare", "GG_STEATOSIS", "CC_STEATOSIS"),
  GG_st_CG_st   = c("compare", "GG_STEATOSIS", "CG_STEATOSIS"),
  GG_Lob_CC_Lob = c("compare", "GG_Lob", "CC_Lob"),
  GG_Lob_CG_Lob = c("compare", "GG_Lob", "CG_Lob"),
  GG_Fb_CC_Fb   = c("compare", "GG_Fibrosis", "CC_Fibrosis"),
  GG_Fb_CG_Fb   = c("compare", "GG_Fibrosis", "CG_Fibrosis")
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

# 5. Sensitivity analysis with additional adjustment for sex, age and BMI.
# Set TRUE when the authorized metadata also contains sex, age and bmi_surg.
run_covariate_adjustment <- FALSE
if (run_covariate_adjustment) {
  stopifnot(all(c("sex", "age", "bmi_surg") %in% names(colData(ddssva))),
            !anyNA(ddssva$sex), !anyNA(ddssva$age), !anyNA(ddssva$bmi_surg))
  ddssva$sex <- factor(ddssva$sex)
  stopifnot(is.numeric(ddssva$age), is.numeric(ddssva$bmi_surg))
  design(ddssva) <- reformulate(c(sv_names, "sex+age+bmi_surg+compare"))
  ddsCompare_adjusted <- DESeq(ddssva)
  adjusted <- extract_results(ddsCompare_adjusted, contrast_list)
  print(adjusted$summary)
}

# Record the software versions used for this run.
sessionInfo()
