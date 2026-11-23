#!/usr/bin/env Rscript
# Step 01c -- export each cohort's expression matrix exactly as stored.
#
# Writes data/native/<cohort>_expr.tsv.gz: one row per assay row, in the
# MultiAssayExperiment's own order, duplicate gene symbols retained, with the
# symbol in the first column. Rows without a symbol are dropped.
#
# R/01_harmonize.R collapses duplicate symbols and sorts rows alphabetically,
# which is what the corrected pipeline wants. The as-published reconstruction
# needs the uncollapsed matrix instead, because the original ssGSEA broke ties
# among genes at the detection floor by row position, and row position was a
# by-product of how duplicates were collapsed.
#
# Usage:  Rscript R/01c_export_native_matrix.R

suppressPackageStartupMessages({
  library(MultiAssayExperiment)
  library(SummarizedExperiment)
  library(data.table)
})

raw <- file.path("data", "raw")
out <- file.path("data", "native")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

for (f in sort(list.files(raw, pattern = "\\.rds$", full.names = TRUE))) {
  cohort <- sub("^ICB_", "", sub("\\.rds$", "", basename(f)))
  mae <- suppressWarnings(readRDS(f))
  exps <- names(experiments(mae))
  w <- c("expr_gene_tpm", "expr", "expr_gene_counts")
  w <- w[w %in% exps]
  if (!length(w)) next
  se <- experiments(mae)[[w[1]]]
  a <- assay(se)
  if (!is.matrix(a)) a <- as.matrix(a)
  mode(a) <- "numeric"
  rd <- rowData(se)
  sym <- if ("gene_name" %in% colnames(rd)) as.character(rd$gene_name) else rownames(a)
  keep <- !is.na(sym) & nzchar(sym)
  dt <- as.data.table(a[keep, , drop = FALSE])
  dt <- cbind(data.table(gene = sym[keep]), dt)
  fwrite(dt, file.path(out, paste0(cohort, "_expr.tsv.gz")), sep = "\t")
  message(sprintf("%-14s %d rows x %d samples (%d duplicate-symbol rows)",
                  cohort, nrow(dt), ncol(dt) - 1L, sum(duplicated(sym[keep]))))
}
