#!/usr/bin/env Rscript

library(data.table)
library(preprocessCore)

sorghum_file <- "/path/to/formatted_sorghum_tpm_count.csv"
setaria_file <- "/path/to/formatted_setaria_tpm_count.csv"
scqtl_genes  <- NULL   # file with one gene ID per line; NULL keeps all genes
out_dir      <- "."

meta_cols <- c("genotype", "treatment", "replication")

# Quantile-normalize within species and treatment, then median per genotype
prep_expression <- function(file, species, drop_genotypes = character(0),
                            min_tpm = 1, min_frac = 0.05) {
  df <- unique(fread(file, data.table = FALSE))
  df <- df[!df$genotype %in% drop_genotypes, ]

  for (trt in sort(unique(df$treatment))) {
    d <- df[df$treatment == trt, ]
    x <- as.matrix(d[, setdiff(names(d), meta_cols)])
    x <- x[, colSums(x > min_tpm) >= ceiling(min_frac * nrow(x)), drop = FALSE]

    qn <- t(normalize.quantiles(t(x)))
    dimnames(qn) <- dimnames(x)

    if (!is.null(scqtl_genes))
      qn <- qn[, intersect(colnames(qn), readLines(scqtl_genes)), drop = FALSE]

    med <- as.data.table(qn)[, lapply(.SD, median), by = .(genotype = d$genotype)]
    fwrite(med, file.path(out_dir, paste0(species, "_trt", trt, "_qn_genotype_median.csv")))
  }
}

prep_expression(sorghum_file, "sorghum")
prep_expression(setaria_file, "setaria")
